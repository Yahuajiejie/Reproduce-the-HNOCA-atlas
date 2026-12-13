"""
Step 1 主执行入口脚本 (`run_step01.py`)
======================================

对应论文 He et al. (Nature, 2024) Methods 第一小节：
"Metadata curation and harmonization of human neural organoid scRNA-seq datasets"

支持的运行模式 (`--mode`):
- `list_zenodo`   : 仅查询 Zenodo (DOI: 10.5281/zenodo.11203684) 文件列表并保存清单 JSON，不下载大文件；
- `download`      : 断点续传下载 HNOCA `.h5ad`（默认 `hnoca_cleanedmeta.h5ad`）与 Ensembl release 104 GTF；
- `audit_h5ad`    : 对已下载的 `.h5ad` 执行低内存结构探测、元数据标准化、Ensembl 104 特征交叉核验、
                    6 类非适用子集检查、流式基因检出率扫描，以及 Fig. 1b 复现作图；
- `harmonize_raw` : 读取原始分研究清单 CSV，从头复现元数据标准化、子集过滤与 Ensembl 104 稀疏零填充拼接；
- `all`           : 顺序执行 `download` -> `audit_h5ad`；
- `self_test`     : 使用本地合成微型数据集离线验证整套 Step 1 逻辑（过滤、对齐、拼接、流式审计与出图）。
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any

# 确保无论从项目根目录还是脚本所在目录调用，都能稳定定位到项目根包 `code`
PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from code.data.curation import (
    audit_and_harmonize_zenodo_h5ad,
    harmonize_raw_datasets,
)
from code.data.download_hnoca import (
    download_ensembl_gtf,
    download_zenodo_files,
)
from code.data.ensembl_reference import (
    build_synthetic_ensembl_table,
    parse_ensembl_gtf_genes,
)
from code.utils.io_utils import (
    load_yaml_config,
    resolve_project_paths,
    setup_logger,
)


def _resolve_input_h5ad(
    user_h5ad: str | None,
    config: dict[str, Any],
    paths: dict[str, Path],
) -> Path:
    """确定要审计的本地 `.h5ad` 文件路径。"""
    if user_h5ad:
        p = Path(user_h5ad)
        return p if p.is_absolute() else (paths["project_root"] / p).resolve()

    raw_dir = paths["raw_dir"]
    default_files = config.get("zenodo", {}).get("default_files", ["hnoca_cleanedmeta.h5ad"])
    for fname in default_files:
        cand = raw_dir / fname
        if cand.exists():
            return cand

    # 若默认文件名未命中，则尝试自动发现 data/raw 下的任意 .h5ad 文件
    found = sorted(raw_dir.glob("*.h5ad"))
    if found:
        return found[0]

    return raw_dir / default_files[0]


def _load_or_build_ensembl_ref(
    config: dict[str, Any],
    paths: dict[str, Path],
    skip_ensembl: bool,
    force_rebuild: bool,
    logger: Any,
) -> pd.DataFrame | None:
    """加载缓存的 Ensembl 104 特征空间表；若缓存不存在且本地有 GTF 则自动解析构建。"""
    if skip_ensembl:
        logger.info("已指定 `--skip-ensembl`，跳过 Ensembl 104 参考特征核验。")
        return None

    ens_cfg = config.get("ensembl", {})
    cache_name = ens_cfg.get("cache_filename", "ensembl_r104_protein_coding_lncrna.tsv")
    cache_path = paths["interim_dir"] / cache_name
    allowed_biotypes = ens_cfg.get("allowed_biotypes", ["protein_coding", "lncRNA"])

    if cache_path.exists() and not force_rebuild:
        return parse_ensembl_gtf_genes(
            gtf_gz_path=cache_path,  # 仅当需重建时才会访问此路径
            allowed_biotypes=allowed_biotypes,
            cache_tsv_path=cache_path,
            force_rebuild=False,
            logger=logger,
        )

    gtf_url = ens_cfg.get("gtf_url", "")
    gtf_filename = Path(gtf_url.split("?")[0]).name or "Homo_sapiens.GRCh38.104.gtf.gz"
    gtf_path = paths["raw_dir"] / gtf_filename
    if not gtf_path.exists():
        logger.warning(
            "未找到本地 Ensembl GTF 文件 (%s) 与缓存表 (%s)。"
            "请先运行 `--mode download` 下载 GTF，或使用 `--skip-ensembl` 跳过特征交集核验。",
            gtf_path,
            cache_path,
        )
        return None

    return parse_ensembl_gtf_genes(
        gtf_gz_path=gtf_path,
        allowed_biotypes=allowed_biotypes,
        cache_tsv_path=cache_path,
        force_rebuild=force_rebuild,
        logger=logger,
    )


def run_self_test(config: dict[str, Any], paths: dict[str, Path], logger: Any) -> None:
    """
    构建合成数据集执行端到端离线自测，验证：
    1. 6 类非适用子集过滤规则是否精准剔除全部污染细胞；
    2. 稀疏矩阵零填充对齐至统一 Ensembl 特征空间；
    3. 多研究 AnnData 拼接与 `.h5ad` 持久化；
    4. 流式扫描基因覆盖率、审计报告生成与 Fig. 1b 出图。
    """
    logger.info("========== 开始 Step 1 离线合成自测 (`--mode self_test`) ==========")
    test_raw_dir = paths["interim_dir"] / "_self_test_raw"
    test_interim_dir = paths["interim_dir"] / "_self_test"
    test_results_dir = paths["results_dir"] / "_self_test"
    test_figures_dir = test_results_dir / "figures"
    for d in [test_raw_dir, test_interim_dir, test_results_dir, test_figures_dir]:
        d.mkdir(parents=True, exist_ok=True)

    test_paths = {
        **paths,
        "raw_dir": test_raw_dir,
        "interim_dir": test_interim_dir,
        "results_dir": test_results_dir,
        "figures_dir": test_figures_dir,
    }

    # 1. 合成 60 个目标基因 (40 protein_coding + 20 lncRNA)
    ref_df = build_synthetic_ensembl_table(n_protein_coding=40, n_lncrna=20)
    rng = np.random.default_rng(42)

    # 2. 合成研究 1: 含 18 个合格细胞 + 6 个分属 6 类排除规则的待剔除细胞；仅报告前 30 个基因 (50%)
    genes_s1 = ref_df["ensembl_id"].iloc[:30].tolist()
    # 为前 5 个基因加上版本号 .1，测试版本号自动剥离逻辑
    genes_s1_var_idx = [f"{g}.1" if i < 5 else g for i, g in enumerate(genes_s1)]
    x_s1 = sp.csr_matrix(rng.poisson(lam=2.0, size=(24, 30)).astype(np.float32))
    obs_s1 = pd.DataFrame(
        {
            "id": ["StudyA_2022"] * 24,
            "bio_sample": (
                ["S1_d30"] * 9
                + ["S1_d90"] * 9
                + [
                    "S1_mut",
                    "S1_fused",
                    "S1_fetal",
                    "S1_dht",
                    "pre-induction iPSC",
                    "S1_share",
                ]
            ),
            "tech_sample": ["T1"] * 24,
            "organoid_age_days": [30] * 9 + [90] * 9 + [60, 60, 60, 60, 0, 60],
            "assay_sc": ["10x 3' v3"] * 23 + ["SHARE-seq"],
            "differentiation_protocol": (
                ["Guided Dorsal Forebrain"] * 19
                + ["Fused forebrain assembloid"]
                + ["Guided Dorsal Forebrain"]
                + ["DHT hormone treated protocol"]
                + ["Guided Dorsal Forebrain"] * 2
            ),
            "protocol_type": ["Guided"] * 24,
            "disease": ["normal"] * 18 + ["autism"] + ["normal"] * 5,
            "tissue": ["organoid"] * 20 + ["primary fetal cortex"] + ["organoid"] * 3,
        },
        index=pd.Index([f"S1_cell_{i}" for i in range(24)]),
    )
    var_s1 = pd.DataFrame(
        {"gene_symbol": ref_df["gene_name"].iloc[:30].tolist()},
        index=pd.Index(genes_s1_var_idx),
    )
    ad_s1 = ad.AnnData(X=x_s1, obs=obs_s1, var=var_s1)
    s1_path = test_raw_dir / "study_a.h5ad"
    ad_s1.write_h5ad(s1_path)

    # 3. 合成研究 2: 15 个纯健康 unguided 细胞；报告第 15..44 号共 30 个基因 (50%)
    genes_s2 = ref_df["ensembl_id"].iloc[15:45].tolist()
    x_s2 = sp.csr_matrix(rng.poisson(lam=1.8, size=(15, 30)).astype(np.float32))
    obs_s2 = pd.DataFrame(
        {
            "id": ["StudyB_2023"] * 15,
            "bio_sample": ["S2_d60"] * 7 + ["S2_d120"] * 8,
            "tech_sample": ["T2"] * 15,
            "organoid_age_days": [60] * 7 + [120] * 8,
            "assay_sc": ["Smart-seq2"] * 15,
            "differentiation_protocol": ["Unguided Cerebral"] * 15,
            "protocol_type": ["Unguided"] * 15,
            "disease": ["normal"] * 15,
            "tissue": ["organoid"] * 15,
        },
        index=pd.Index([f"S2_cell_{i}" for i in range(15)]),
    )
    var_s2 = pd.DataFrame(
        {"gene_symbol": ref_df["gene_name"].iloc[15:45].tolist()},
        index=pd.Index(genes_s2),
    )
    ad_s2 = ad.AnnData(X=x_s2, obs=obs_s2, var=var_s2)
    s2_path = test_raw_dir / "study_b.h5ad"
    ad_s2.write_h5ad(s2_path)

    # 4. 写清单 CSV 并测试原始数据整合流程
    manifest_csv = test_raw_dir / "raw_manifest.csv"
    pd.DataFrame(
        [
            {"dataset_id": "StudyA_2022", "file_path": s1_path.name},
            {"dataset_id": "StudyB_2023", "file_path": s2_path.name},
        ]
    ).to_csv(manifest_csv, index=False, encoding="utf-8")

    harmonized_h5ad = test_interim_dir / "hnoca_self_test_harmonized.h5ad"
    harm_summary = harmonize_raw_datasets(
        manifest_csv=manifest_csv,
        ref_genes_df=ref_df,
        config=config,
        paths=test_paths,
        output_h5ad=harmonized_h5ad,
        logger=logger,
    )

    assert harm_summary["n_datasets"] == 2, f"预期 2 个数据集，实际 {harm_summary['n_datasets']}"
    assert harm_summary["total_cells"] == 33, f"预期剔除 6 个干扰细胞后剩余 33 细胞，实际 {harm_summary['total_cells']}"
    assert harm_summary["total_genes"] == 60, f"预期对齐后为 60 基因，实际 {harm_summary['total_genes']}"
    assert abs(harm_summary["mean_gene_coverage"] - 0.50) < 1e-6, "预期平均基因覆盖率为 50%"

    # 5. 对生成的拼接 .h5ad 运行完整流式审计与绘图流程
    audit_report = audit_and_harmonize_zenodo_h5ad(
        h5ad_path=harmonized_h5ad,
        ref_genes_df=ref_df,
        config=config,
        paths=test_paths,
        skip_matrix_scan=False,
        chunk_size_override=10,
        logger=logger,
    )

    assert audit_report["atlas_summary"]["n_cells"] == 33
    assert audit_report["atlas_summary"]["n_vars"] == 60
    assert audit_report["atlas_summary"]["n_datasets"] == 2
    for row in audit_report["exclusion_audit"]:
        assert row["matched_cells"] == 0, f"过滤后仍有残留规则命中: {row}"

    fig1b_png = test_figures_dir / "fig1b_metadata_overview.png"
    diag_png = test_figures_dir / "step01_curation_diagnostics.png"
    assert fig1b_png.exists() and fig1b_png.stat().st_size > 0, "未生成 Fig. 1b 图像"
    assert diag_png.exists() and diag_png.stat().st_size > 0, "未生成诊断图像"

    logger.info("==============================================================")
    logger.info("SELF-TEST PASSED: 6 类子集过滤、稀疏零填充、流式扫描与出图全部通过!")
    logger.info("自测结果目录: %s", test_results_dir)
    logger.info("==============================================================")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="HNOCA Step 1: 元数据整理、子集过滤、Ensembl 104 特征核验与 Fig. 1b 复现",
    )
    parser.add_argument(
        "--config",
        type=str,
        default="code/config/step01_curation.yaml",
        help="YAML 配置文件路径（默认: code/config/step01_curation.yaml）",
    )
    parser.add_argument(
        "--mode",
        type=str,
        choices=["list_zenodo", "download", "audit_h5ad", "harmonize_raw", "self_test", "all"],
        default="audit_h5ad",
        help="执行模式",
    )
    parser.add_argument(
        "--zenodo-files",
        nargs="+",
        default=None,
        help="指定要下载的 Zenodo 文件名或关键字列表；传 `ALL` 下载全部文件",
    )
    parser.add_argument(
        "--h5ad-path",
        type=str,
        default=None,
        help="手动指定本地 .h5ad 路径（默认自动在 data/raw/ 下查找）",
    )
    parser.add_argument(
        "--raw-manifest",
        type=str,
        default=None,
        help="原始分研究数据集清单 CSV 路径（仅 --mode harmonize_raw 时需要）",
    )
    parser.add_argument(
        "--skip-ensembl",
        action="store_true",
        help="跳过 Ensembl 104 GTF 下载与特征交叉核验",
    )
    parser.add_argument(
        "--skip-matrix-scan",
        action="store_true",
        help="跳过大矩阵流式扫描（仅核验 obs/var 元数据并作图，加快速度）",
    )
    parser.add_argument(
        "--matrix-key",
        type=str,
        default=None,
        help="指定要流式扫描的表达矩阵节点，例如 `X`, `layers/counts`, `raw/X`",
    )
    parser.add_argument(
        "--chunk-size",
        type=int,
        default=None,
        help="流式读取矩阵时每次处理的细胞行数（默认读取配置中的 50000）",
    )
    parser.add_argument(
        "--force-rebuild-ensembl",
        action="store_true",
        help="强制重新解析 Ensembl 104 GTF 并覆盖 TSV 缓存",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    config = load_yaml_config(args.config)
    paths = resolve_project_paths(config, project_root=PROJECT_ROOT, create_dirs=True)
    logger = setup_logger(
        name="step01_curation",
        log_file=paths["logs_dir"] / f"step01_{args.mode}.log",
    )

    logger.info("项目根目录: %s", paths["project_root"])
    logger.info("运行模式: %s | 配置文件: %s", args.mode, args.config)

    if args.mode == "self_test":
        run_self_test(config, paths, logger)
        return

    zen_cfg = config.get("zenodo", {})
    record_id = str(zen_cfg.get("record_id", "11203684"))
    api_url = zen_cfg.get("api_url")

    if args.mode == "list_zenodo":
        download_zenodo_files(
            record_id=record_id,
            out_dir=paths["raw_dir"],
            api_url=api_url,
            list_only=True,
            logger=logger,
        )
        return

    if args.mode in {"download", "all"}:
        target_files = args.zenodo_files or zen_cfg.get("default_files", ["hnoca_cleanedmeta.h5ad"])
        download_zenodo_files(
            record_id=record_id,
            out_dir=paths["raw_dir"],
            target_files=target_files,
            api_url=api_url,
            list_only=False,
            logger=logger,
        )
        if not args.skip_ensembl:
            gtf_url = config.get("ensembl", {}).get("gtf_url")
            if gtf_url:
                download_ensembl_gtf(gtf_url=gtf_url, out_dir=paths["raw_dir"], logger=logger)
        if args.mode == "download":
            return

    ref_df = _load_or_build_ensembl_ref(
        config=config,
        paths=paths,
        skip_ensembl=args.skip_ensembl,
        force_rebuild=args.force_rebuild_ensembl,
        logger=logger,
    )

    if args.mode in {"audit_h5ad", "all"}:
        h5ad_path = _resolve_input_h5ad(args.h5ad_path, config, paths)
        audit_and_harmonize_zenodo_h5ad(
            h5ad_path=h5ad_path,
            ref_genes_df=ref_df,
            config=config,
            paths=paths,
            skip_matrix_scan=args.skip_matrix_scan,
            matrix_key=args.matrix_key,
            chunk_size_override=args.chunk_size,
            logger=logger,
        )
        return

    if args.mode == "harmonize_raw":
        if not args.raw_manifest:
            raise ValueError("使用 `--mode harmonize_raw` 时必须提供 `--raw-manifest <manifest.csv>`。")
        if ref_df is None or ref_df.empty:
            raise ValueError("执行原始数据集特征对齐需要 Ensembl 104 参考表（请勿使用 `--skip-ensembl`）。")
        harmonize_raw_datasets(
            manifest_csv=args.raw_manifest,
            ref_genes_df=ref_df,
            config=config,
            paths=paths,
            logger=logger,
        )


if __name__ == "__main__":
    main()
