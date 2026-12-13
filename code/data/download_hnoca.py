"""
Zenodo HNOCA 图谱与 Ensembl 参考注释下载工具 (`download_hnoca.py`)
=================================================================

主要功能：
1. 调用 Zenodo REST API (`https://zenodo.org/api/records/11203684`) 获取数据集文件清单、大小与 MD5；
2. 支持大文件（GB 级 `.h5ad`）的 HTTP `Range` 断点续传、指数退避重试、实时进度条与 MD5 完整性校验；
3. 自动从 Ensembl FTP 下载 `Homo_sapiens.GRCh38.104.gtf.gz` 注释文件。

设计要点：
- 先写入 `.part` 临时文件，下载并校验完成后显式关闭文件句柄再原子替换，避免中断损坏或文件句柄残留。
"""

from __future__ import annotations

import hashlib
import logging
import re
import shutil
import subprocess
import time
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

import requests
from tqdm import tqdm

from code.utils.io_utils import save_json

DEFAULT_HEADERS = {
    "User-Agent": "HNOCA-Course-Reproducibility/1.0 (https://github.com/)"
}


def fetch_zenodo_manifest(
    record_id: str = "11203684",
    api_url: str | None = None,
    timeout: int = 30,
) -> dict[str, Any]:
    """
    从 Zenodo REST API 拉取指定 Record 的完整文件清单与元信息。

    Parameters
    ----------
    record_id : str
        Zenodo 记录编号（HNOCA 为 `11203684`）。
    api_url : str | None
        可选自定义 API 地址；默认拼接 `https://zenodo.org/api/records/{record_id}`。
    timeout : int
        单次 HTTP 请求超时秒数。

    Returns
    -------
    dict[str, Any]
        整理后的清单字典，包含 `record_id`, `doi`, `title`, `files` 等字段。
    """
    url = api_url or f"https://zenodo.org/api/records/{record_id}"
    try:
        resp = requests.get(url, headers=DEFAULT_HEADERS, timeout=timeout)
        resp.raise_for_status()
        payload = resp.json()
    except requests.RequestException as exc:
        raise RuntimeError(
            f"无法连接 Zenodo API ({url}): {exc}\n"
            f"提示：如果在国内网络环境下访问超时，请在 WSL / Ubuntu 终端检查代理环境变量 "
            f"`http_proxy` / `https_proxy` / `HTTP_PROXY` / `HTTPS_PROXY`，或通过浏览器访问 "
            f"https://zenodo.org/records/{record_id} 手动下载后放入 `data/raw/`。"
        ) from exc

    metadata = payload.get("metadata", {})
    raw_files = payload.get("files", [])
    files_info: list[dict[str, Any]] = []

    for item in raw_files:
        filename = item.get("key") or item.get("filename") or "unknown"
        size_bytes = int(item.get("size", 0))
        checksum = str(item.get("checksum", ""))
        md5 = ""
        if ":" in checksum:
            algo, digest = checksum.split(":", 1)
            if algo.strip().lower() == "md5":
                md5 = digest.strip()
        download_url = (
            item.get("links", {}).get("self")
            or f"https://zenodo.org/records/{record_id}/files/{filename}?download=1"
        )
        files_info.append(
            {
                "filename": filename,
                "size_bytes": size_bytes,
                "size_mb": round(size_bytes / (1024**2), 2),
                "size_gb": round(size_bytes / (1024**3), 4),
                "checksum": checksum,
                "md5": md5,
                "download_url": download_url,
            }
        )

    files_info.sort(key=lambda x: x["filename"])
    return {
        "record_id": str(payload.get("id", record_id)),
        "doi": payload.get("doi", f"10.5281/zenodo.{record_id}"),
        "title": metadata.get("title", ""),
        "publication_date": metadata.get("publication_date", ""),
        "n_files": len(files_info),
        "total_size_gb": round(sum(f["size_bytes"] for f in files_info) / (1024**3), 4),
        "files": files_info,
    }


def format_zenodo_manifest_table(manifest: dict[str, Any]) -> str:
    """将 Zenodo 文件清单格式化为可读的 Markdown/终端表格字符串。"""
    lines = [
        f"Zenodo Record: {manifest.get('record_id')} | DOI: {manifest.get('doi')}",
        f"Title: {manifest.get('title')}",
        f"Total files: {manifest.get('n_files')} | Total size: {manifest.get('total_size_gb')} GB",
        "",
        "| # | Filename | Size (GB) | Size (MB) | MD5 |",
        "|---:|---|---:|---:|---|",
    ]
    for idx, f in enumerate(manifest.get("files", []), start=1):
        lines.append(
            f"| {idx} | {f['filename']} | {f['size_gb']:.3f} | {f['size_mb']:.1f} | {f['md5'] or '-'} |"
        )
    return "\n".join(lines)


def compute_md5(file_path: Path | str, chunk_size: int = 8 * 1024 * 1024) -> str:
    """流式计算本地文件 MD5 摘要，适用于数 GB 的 `.h5ad` 大文件。"""
    path = Path(file_path)
    hasher = hashlib.md5()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(chunk_size)
            if not chunk:
                break
            hasher.update(chunk)
    return hasher.hexdigest()


def _parse_total_from_content_range(content_range: str | None) -> int | None:
    """从 HTTP `Content-Range: bytes start-end/total` 头解析文件总字节数。"""
    if not content_range:
        return None
    match = re.search(r"/(\d+)$", content_range.strip())
    return int(match.group(1)) if match else None


def _download_with_aria2(
    url: str,
    part_path: Path,
    connections: int = 8,
    logger: logging.Logger | None = None,
) -> bool:
    """
    若系统已安装 `aria2c`，优先使用多线程断点续传下载至 `part_path`。
    自动继承 WSL/Linux 环境中的 `http_proxy` / `https_proxy` / `all_proxy`。
    """
    aria2_bin = shutil.which("aria2c")
    if not aria2_bin:
        return False

    cmd = [
        aria2_bin,
        "--continue=true",
        "--allow-overwrite=true",
        "--auto-file-renaming=false",
        f"--max-connection-per-server={connections}",
        f"--split={connections}",
        "--min-split-size=8M",
        "--file-allocation=none",
        "--max-tries=5",
        "--retry-wait=3",
        "--connect-timeout=30",
        "--timeout=180",
        "--summary-interval=10",
        f"--header=User-Agent: {DEFAULT_HEADERS['User-Agent']}",
        f"--dir={part_path.parent}",
        f"--out={part_path.name}",
        url,
    ]
    if logger:
        logger.info("检测到 `aria2c`，启动 %d 线程加速下载 %s ...", connections, part_path.name)

    try:
        proc = subprocess.run(cmd, check=False)
        if proc.returncode == 0 and part_path.exists():
            return True
        if logger:
            logger.warning("aria2c 退出码 %d，将自动回退至 Python requests 断点续传。", proc.returncode)
        return False
    except OSError as exc:
        if logger:
            logger.warning("调用 aria2c 失败 (%s)，将回退至 Python requests 断点续传。", exc)
        return False


def _verify_and_promote_part(
    part_path: Path,
    dest: Path,
    expected_md5: str | None = None,
    expected_size: int | None = None,
    logger: logging.Logger | None = None,
) -> Path:
    """校验 `.part` 临时文件完整性并原子替换至最终路径。"""
    if expected_md5:
        if logger:
            logger.info("下载完成，正在校验 MD5: %s", dest.name)
        actual_md5 = compute_md5(part_path)
        if actual_md5.lower() != expected_md5.lower():
            part_path.unlink(missing_ok=True)
            raise IOError(f"MD5 校验失败: 实际 {actual_md5} != 预期 {expected_md5}")
    elif expected_size is not None and part_path.stat().st_size != expected_size:
        actual_size = part_path.stat().st_size
        part_path.unlink(missing_ok=True)
        raise IOError(f"文件字节数不一致: 实际 {actual_size} != 预期 {expected_size}")

    part_path.replace(dest)
    if logger:
        logger.info("文件已就绪: %s (%.2f MB)", dest, dest.stat().st_size / (1024**2))
    return dest


def download_file_resumable(
    url: str,
    dest_path: Path | str,
    expected_md5: str | None = None,
    expected_size: int | None = None,
    chunk_size: int = 256 * 1024,
    max_retries: int = 5,
    timeout: int | tuple[int, int] = (30, 180),
    prefer_aria2: bool = True,
    aria2_connections: int = 8,
    logger: logging.Logger | None = None,
) -> Path:
    """
    支持 HTTP Range 断点续传与 MD5 校验的文件下载器（若安装 `aria2c` 则优先多线程加速）。

    Parameters
    ----------
    url : str
        文件下载链接。
    dest_path : Path | str
        本地最终保存路径。
    expected_md5 : str | None
        预期 MD5 值（若提供，则跳过已完整文件或校验新下载文件）。
    expected_size : int | None
        预期字节数。
    chunk_size : int
        requests 流式读取分块大小（默认 256 KB，避免弱网下 tqdm 长时间卡顿）。
    max_retries : int
        最大重试次数。
    timeout : int | tuple[int, int]
        网络连接与读取超时秒数，默认 `(30, 180)`。
    prefer_aria2 : bool
        若系统存在 `aria2c` 是否优先调用多线程下载。
    aria2_connections : int
        `aria2c` 并发连接数（默认 8）。
    logger : logging.Logger | None
        日志记录器。

    Returns
    -------
    Path
        完成校验后的本地文件路径。
    """
    dest = Path(dest_path)
    dest.parent.mkdir(parents=True, exist_ok=True)

    # 1. 若目标文件已存在，检查是否已经完整可用
    if dest.exists():
        if expected_md5:
            if logger:
                logger.info("检测到已存在文件 %s，正在验证 MD5...", dest.name)
            actual_md5 = compute_md5(dest)
            if actual_md5.lower() == expected_md5.lower():
                if logger:
                    logger.info("MD5 校验通过，跳过下载: %s", dest)
                return dest
            if logger:
                logger.warning(
                    "已存在文件 %s MD5 不匹配 (实际 %s != 预期 %s)，将重新下载。",
                    dest.name,
                    actual_md5,
                    expected_md5,
                )
            dest.unlink()
        elif expected_size is not None and dest.stat().st_size == expected_size:
            if logger:
                logger.info("文件大小一致 (%d bytes)，跳过下载: %s", expected_size, dest)
            return dest
        elif expected_md5 is None and expected_size is None and dest.stat().st_size > 0:
            if logger:
                logger.info("检测到本地已存在非空文件，跳过重复下载: %s", dest)
            return dest

    part_path = dest.with_name(dest.name + ".part")

    # 2. 优先尝试 aria2c 多线程断点续传（对 Zenodo 大文件极有帮助）
    if prefer_aria2 and _download_with_aria2(url, part_path, connections=aria2_connections, logger=logger):
        try:
            return _verify_and_promote_part(
                part_path=part_path,
                dest=dest,
                expected_md5=expected_md5,
                expected_size=expected_size,
                logger=logger,
            )
        except OSError as exc:
            if logger:
                logger.warning("aria2c 下载结果校验失败 (%s)，回退至 Python requests 重试。", exc)

    # 3. 回退至 Python requests 分块断点续传循环
    last_error: Exception | None = None

    for attempt in range(1, max_retries + 1):
        try:
            existing_bytes = part_path.stat().st_size if part_path.exists() else 0
            headers = dict(DEFAULT_HEADERS)
            if existing_bytes > 0:
                headers["Range"] = f"bytes={existing_bytes}-"
                if logger:
                    logger.info(
                        "尝试断点续传 %s (第 %d/%d 次，已下载 %.2f MB)...",
                        dest.name,
                        attempt,
                        max_retries,
                        existing_bytes / (1024**2),
                    )
            else:
                if logger:
                    logger.info("开始下载 %s (第 %d/%d 次)...", dest.name, attempt, max_retries)

            with requests.get(url, headers=headers, stream=True, timeout=timeout) as resp:
                # 416 通常意味着 .part 文件已达到服务端完整文件大小
                if resp.status_code == 416 and expected_size is not None and existing_bytes == expected_size:
                    return _verify_and_promote_part(
                        part_path=part_path,
                        dest=dest,
                        expected_md5=expected_md5,
                        expected_size=expected_size,
                        logger=logger,
                    )

                resp.raise_for_status()

                if resp.status_code == 206:
                    mode = "ab"
                    initial = existing_bytes
                    total_bytes = _parse_total_from_content_range(resp.headers.get("Content-Range"))
                    if total_bytes is None:
                        content_len = resp.headers.get("Content-Length")
                        total_bytes = existing_bytes + int(content_len) if content_len else expected_size
                else:
                    # 服务器不支持 Range（返回 200），从头重写 .part
                    mode = "wb"
                    initial = 0
                    content_len = resp.headers.get("Content-Length")
                    total_bytes = int(content_len) if content_len else expected_size

                with part_path.open(mode) as fh, tqdm(
                    total=total_bytes,
                    initial=initial,
                    unit="B",
                    unit_scale=True,
                    unit_divisor=1024,
                    desc=dest.name,
                ) as pbar:
                    for chunk in resp.iter_content(chunk_size=chunk_size):
                        if chunk:
                            fh.write(chunk)
                            pbar.update(len(chunk))

            # 注意：上述 with 块已结束，写文件句柄已完全刷盘并释放
            return _verify_and_promote_part(
                part_path=part_path,
                dest=dest,
                expected_md5=expected_md5,
                expected_size=expected_size,
                logger=logger,
            )

        except (requests.RequestException, OSError) as exc:
            last_error = exc
            wait_sec = min(2**attempt, 30)
            if logger:
                logger.warning(
                    "下载 %s 第 %d 次尝试失败: %s。将在 %d 秒后重试...",
                    dest.name,
                    attempt,
                    exc,
                    wait_sec,
                )
            time.sleep(wait_sec)

    raise RuntimeError(
        f"连续 {max_retries} 次尝试下载 {dest.name} 失败: {last_error}\n"
        f"临时文件保留在 {part_path}，修复网络或代理后重新运行可继续断点续传。"
    )


def download_zenodo_files(
    record_id: str,
    out_dir: Path | str,
    target_files: list[str] | None = None,
    api_url: str | None = None,
    list_only: bool = False,
    logger: logging.Logger | None = None,
) -> dict[str, Any]:
    """
    拉取 Zenodo 清单并按需下载指定的 HNOCA 数据文件。

    Parameters
    ----------
    record_id : str
        Zenodo 记录 ID（如 `11203684`）。
    out_dir : Path | str
        本地存储目录（通常为 `data/raw`）。
    target_files : list[str] | None
        要下载的文件名或关键字列表；若包含 `"ALL"` 则下载全部文件。
    api_url : str | None
        Zenodo API URL。
    list_only : bool
        若为 True，仅获取并打印清单而不执行实际下载。
    logger : logging.Logger | None
        日志记录器。

    Returns
    -------
    dict[str, Any]
        包含清单、清单保存路径与已下载文件路径列表的结果字典。
    """
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    manifest = fetch_zenodo_manifest(record_id=record_id, api_url=api_url)
    manifest_file = out_path / f"zenodo_{record_id}_manifest.json"
    save_json(manifest, manifest_file)

    table_str = format_zenodo_manifest_table(manifest)
    if logger:
        logger.info("已获取并保存 Zenodo 清单至 %s\n%s", manifest_file, table_str)
    else:
        print(table_str)

    if list_only:
        return {
            "manifest": manifest,
            "manifest_path": manifest_file,
            "downloaded_files": [],
        }

    available_files = manifest.get("files", [])
    requested = target_files or []
    selected: list[dict[str, Any]] = []

    if any(str(x).strip().upper() == "ALL" for x in requested):
        selected = list(available_files)
    else:
        seen_names: set[str] = set()
        for pattern in requested:
            pat_clean = str(pattern).strip()
            exact_matches = [f for f in available_files if f["filename"] == pat_clean]
            matches = exact_matches or [
                f for f in available_files if pat_clean.lower() in f["filename"].lower()
            ]
            if not matches:
                avail_names = ", ".join(f["filename"] for f in available_files)
                if logger:
                    logger.warning(
                        "在 Zenodo 记录 %s 中未匹配到文件 `%s`。可用文件包括: %s",
                        record_id,
                        pat_clean,
                        avail_names,
                    )
                continue
            for m in matches:
                if m["filename"] not in seen_names:
                    seen_names.add(m["filename"])
                    selected.append(m)

    downloaded: list[Path] = []
    for f_info in selected:
        dest = out_path / f_info["filename"]
        saved_path = download_file_resumable(
            url=f_info["download_url"],
            dest_path=dest,
            expected_md5=f_info.get("md5") or None,
            expected_size=f_info.get("size_bytes") or None,
            logger=logger,
        )
        downloaded.append(saved_path)

    return {
        "manifest": manifest,
        "manifest_path": manifest_file,
        "downloaded_files": downloaded,
    }


def download_ensembl_gtf(
    gtf_url: str,
    out_dir: Path | str,
    logger: logging.Logger | None = None,
) -> Path:
    """
    下载 Ensembl Release 104 人类基因注释 GTF 压缩包。

    对应 Methods Section 1:
    "using any genes of the biotype 'protein_coding' or 'lncRNA' from ensembl release 104"
    """
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    parsed_name = Path(urlparse(gtf_url).path).name or "Homo_sapiens.GRCh38.104.gtf.gz"
    dest = out_path / parsed_name
    return download_file_resumable(url=gtf_url, dest_path=dest, logger=logger)
