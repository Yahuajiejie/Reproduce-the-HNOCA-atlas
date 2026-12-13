"""
文件 I/O、路径解析与日志工具 (`io_utils.py`)
===========================================

设计原则：
1. 全程使用 `pathlib.Path` 自动处理 POSIX (`/`) 及跨平台路径分隔符。
2. 所有文本读写显式指定 `encoding="utf-8"`，确保 WSL / Ubuntu 与跨平台环境中文日志及报告无乱码。
3. 以本文件位置自动反推项目根目录（`GenomeAnalysis/`），不依赖外部硬编码绝对路径。
"""

from __future__ import annotations

import json
import logging
import sys
from pathlib import Path
from typing import Any

import numpy as np
import yaml


def get_project_root() -> Path:
    """
    获取项目根目录（即 `code/` 目录的上一级目录）。

    Returns
    -------
    Path
        项目根目录的绝对路径。
    """
    return Path(__file__).resolve().parents[2]


def load_yaml_config(config_path: Path | str) -> dict[str, Any]:
    """
    读取 UTF-8 编码的 YAML 配置文件。

    Parameters
    ----------
    config_path : Path | str
        YAML 文件路径（若为相对路径，则优先相对当前工作目录；若不存在则尝试相对项目根目录）。

    Returns
    -------
    dict[str, Any]
        解析后的配置字典。
    """
    path = Path(config_path)
    if not path.is_absolute() and not path.exists():
        candidate = get_project_root() / path
        if candidate.exists():
            path = candidate
    if not path.exists():
        raise FileNotFoundError(f"找不到配置文件: {path}")

    with path.open("r", encoding="utf-8") as fh:
        data = yaml.safe_load(fh)
    if not isinstance(data, dict):
        raise ValueError(f"配置文件根节点必须为字典 (mapping): {path}")
    return data


def resolve_project_paths(
    config: dict[str, Any],
    project_root: Path | None = None,
    create_dirs: bool = True,
) -> dict[str, Path]:
    """
    根据配置字典解析各数据、结果、图表和日志目录，并按需自动创建目录。

    Parameters
    ----------
    config : dict[str, Any]
        已加载的 YAML 配置字典（包含 `paths` 键）。
    project_root : Path | None
        项目根目录；若为 None 则自动推断。
    create_dirs : bool
        是否在磁盘上自动创建尚不存在的目录。

    Returns
    -------
    dict[str, Path]
        包含 `project_root` 及配置中所有命名目录的绝对路径映射。
    """
    root = Path(project_root).resolve() if project_root is not None else get_project_root()
    raw_paths = config.get("paths", {})
    resolved: dict[str, Path] = {"project_root": root}

    for key, rel_or_abs in raw_paths.items():
        p = Path(rel_or_abs)
        target = p if p.is_absolute() else (root / p)
        target = target.resolve()
        if create_dirs:
            # 区分目录项与文件路径项（如 input_h5ad / hvg_output_h5ad）：
            # 仅对目录执行 mkdir，文件路径则只创建其父目录，避免 FileExistsError。
            is_dir_key = str(key).endswith("_dir")
            has_file_suffix = bool(target.suffix)
            if is_dir_key or (not has_file_suffix and not target.is_file()):
                target.mkdir(parents=True, exist_ok=True)
            else:
                target.parent.mkdir(parents=True, exist_ok=True)
        resolved[key] = target

    return resolved


def setup_logger(
    name: str = "hnoca_step01",
    log_file: Path | None = None,
    level: int = logging.INFO,
) -> logging.Logger:
    """
    配置标准输出 + 文件双通道 UTF-8 日志记录器。

    Parameters
    ----------
    name : str
        Logger 名称。
    log_file : Path | None
        日志文件路径；若提供则同步写入该文件。
    level : int
        日志级别（默认 `logging.INFO`）。

    Returns
    -------
    logging.Logger
        配置完毕的 Logger 实例。
    """
    logger = logging.getLogger(name)
    logger.setLevel(level)
    logger.propagate = False

    # 清理旧 handler，避免同一进程多次调用时重复打印日志
    if logger.handlers:
        for handler in list(logger.handlers):
            handler.close()
            logger.removeHandler(handler)

    formatter = logging.Formatter(
        fmt="%(asctime)s | %(levelname)-7s | %(name)s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )

    # 确保 stdout 使用 UTF-8 编码输出日志
    if hasattr(sys.stdout, "reconfigure"):
        try:
            sys.stdout.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass

    console_handler = logging.StreamHandler(sys.stdout)
    console_handler.setLevel(level)
    console_handler.setFormatter(formatter)
    logger.addHandler(console_handler)

    if log_file is not None:
        log_path = Path(log_file)
        log_path.parent.mkdir(parents=True, exist_ok=True)
        file_handler = logging.FileHandler(log_path, mode="a", encoding="utf-8")
        file_handler.setLevel(level)
        file_handler.setFormatter(formatter)
        logger.addHandler(file_handler)

    return logger


def _json_default_serializer(obj: Any) -> Any:
    """将 Path 与 NumPy 标量/数组转换为标准 JSON 可序列化类型。"""
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        val = float(obj)
        return None if (np.isnan(val) or np.isinf(val)) else val
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    raise TypeError(f"无法序列化对象类型 {type(obj).__name__}: {obj!r}")


def save_json(data: Any, path: Path | str) -> Path:
    """以 UTF-8 编码格式化保存 JSON 文件。"""
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8") as fh:
        json.dump(
            data,
            fh,
            ensure_ascii=False,
            indent=2,
            default=_json_default_serializer,
        )
    return out_path


def save_markdown(text: str, path: Path | str) -> Path:
    """以 UTF-8 编码保存 Markdown 报告文件。"""
    out_path = Path(path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8") as fh:
        fh.write(text)
    return out_path
