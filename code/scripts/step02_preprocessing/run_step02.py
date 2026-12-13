"""
Step 2 主执行入口脚本 (`run_step02.py`)
======================================

对应论文 He et al. (Nature, 2024) Methods 第二小节：
"Preprocessing of the HNOCA scRNA-seq data"

支持的运行模式 (`--mode`):
- `qc_and_hvg`      : Pass 1 流式 QC 审计/过滤 + Pass 2 双遍 Seurat v3 (3,000 HVG)
                      + Pass 3 构建紧凑 3,000-HVG `.h5ad`（写入全基因 CPM-log1p 与 counts_lengthnorm）；
- `embed_and_cluster`: 加载紧凑 3,000-HVG 矩阵 -> 50 维稀疏 PCA -> 释放表达矩阵 ->
                       30-NN (cosine) -> UMAP -> Leiden 聚类 (res=1 与 res=80) -> Extended Data Fig. 1a；
- `all`             : 顺序执行 `qc_and_hvg` -> `embed_and_cluster` -> 生成完整报告与三组图件；
- `self_test`       : 构造含 `10x 3' v3` 双峰、低基因/高线粒体异常值与 `Smart-seq2` 的合成数据集，
                      与 Scanpy 原生内存实现逐一对照检验，离线验证全部 Step 2 逻辑。
"""

from __future__ import annotations

import argparse
import copy
import sys
from pathlib import Path
from typing import Any

# 确保定位到项目根包 `code`
PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

from code.data.preprocessing import (
    finalize_step02_report_and_plots,
    normalize_smartseq2_gene_length,
    run_pca_knn_umap_leiden,
    run_step02_qc_and_hvg,
)
from code.utils.io_utils import (
    load_yaml_config,
    resolve_project_paths,
    setup_logger,
)


def _resolve_input_path(user_path: str | None, config_path: str, project_root: Path) -> Path:
    raw = user_path or config_path
    p = Path(raw)
    return p if p.is_absolute() else (project_root / p).resolve()


def run_self_test(config: dict[str, Any], paths: dict[str, Path], logger: Any) -> None:
    """
    构建离线合成数据集对照 Scanpy 原生实现检验 Step 2 全套算法：
    1. Smart-seq2 基因长度归一化；
    2. 流式 Pass 1 QC 指标 vs `sc.pp.calculate_qc_metrics`；
    3. min_genes=200、|z|>1.96、10x 3' v3 双峰谷底剔除；
    4. 流式双遍 `Seurat v3` HVG vs `sc.pp.highly_variable_genes(flavor='seurat_v3', batch_key='bio_sample')`；
    5. 流式全基因总量 `CPM + log1p` vs `sc.pp.normalize_total(1e6) + sc.pp.log1p`；
    6. 50-PC 稀疏 PCA -> cosine 30-NN -> UMAP -> Leiden (res=1, res=80) -> 全部可视化。
    """
    logger.info("========== 开始 Step 2 离线合成自测 (`--mode self_test`) ==========")
    test_interim = paths["interim_dir"] / "_self_test"
    test_results = paths["results_dir"] / "_self_test"
    test_figs = test_results / "figures"
    for d in [test_interim, test_results, test_figs]:
        d.mkdir(parents=True, exist_ok=True)

    test_hvg_h5ad = test_interim / "self_test_hvg.h5ad"
    test_paths = {
        **paths,
        "interim_dir": test_interim,
        "results_dir": test_results,
        "figures_dir": test_figs,
        "hvg_output_h5ad": test_hvg_h5ad,
    }

    rng = np.random.default_rng(42)
    n_genes = 600
    n_mt = 10
    gene_names = [f"MT-{i}" for i in range(n_mt)] + [f"GENE-{i}" for i in range(n_genes - n_mt)]
    gene_lengths = rng.integers(800, 5000, size=n_genes).astype(np.float32)

    # 构造 3 个数据集/批次:
    # - 450 个正常 10x v3 细胞 (~460 基因) + 160 个双峰低基因谷底细胞 (~290 基因，保留在全局 z=±1.96 内以专门检验双峰谷底剔除)
    #   + 5 个 <200 基因细胞 + 5 个高线粒体异常细胞 (pct_mt > 50%)
    # - 120 个 10x v2 细胞 (~380 基因)
    # - 100 个 Smart-seq2 细胞 (~380 基因；先构造未长度归一化读数，再验证 normalize_smartseq2_gene_length)
    n_v3_hi, n_v3_lo, n_low_g, n_hi_mt, n_v2, n_ss2 = 450, 160, 5, 5, 120, 100
    n_total = n_v3_hi + n_v3_lo + n_low_g + n_hi_mt + n_v2 + n_ss2
    mat = np.zeros((n_total, n_genes), dtype=np.float32)

    def _fill_cells(start: int, count: int, n_expr_mean: int, n_expr_sd: float, lam: float, mt_scale: float = 1.0) -> None:
        for i in range(count):
            k = int(np.clip(rng.normal(n_expr_mean, n_expr_sd), 40, n_genes - n_mt))
            chosen_nuc = rng.choice(np.arange(n_mt, n_genes), size=k, replace=False)
            mat[start + i, chosen_nuc] = rng.poisson(lam=lam, size=k) + 1
            chosen_mt = rng.choice(np.arange(0, n_mt), size=min(4, n_mt), replace=False)
            mat[start + i, chosen_mt] = (rng.poisson(lam=lam * 2.0, size=len(chosen_mt)) + 1) * mt_scale

    c = 0
    _fill_cells(c, n_v3_hi, 460, 25, 3.0, 1.0); c += n_v3_hi
    _fill_cells(c, n_v3_lo, 290, 18, 2.2, 1.0); c += n_v3_lo
    _fill_cells(c, n_low_g, 90, 15, 2.0, 1.0); c += n_low_g
    _fill_cells(c, n_hi_mt, 380, 20, 2.0, 90.0); c += n_hi_mt
    _fill_cells(c, n_v2, 380, 25, 3.5, 1.0); c += n_v2
    _fill_cells(c, n_ss2, 380, 25, 4.0, 1.0); c += n_ss2

    # 制造部分强高变基因方差，提高多批次差异表达信号
    hvg_true_idx = np.arange(50, 120)
    mat[:n_v3_hi, hvg_true_idx] *= rng.uniform(1.0, 4.5, size=(n_v3_hi, len(hvg_true_idx))).astype(np.float32)
    mat[n_v3_hi + n_v3_lo + n_low_g + n_hi_mt :, hvg_true_idx] *= rng.uniform(0.5, 3.5, size=(n_v2 + n_ss2, len(hvg_true_idx))).astype(np.float32)

    raw_csr = sp.csr_matrix(mat)
    ss2_mask = np.zeros(n_total, dtype=bool)
    ss2_mask[-n_ss2:] = True

    # 1. 验证 Smart-seq2 基因长度归一化公式精确一致
    normed_csr = normalize_smartseq2_gene_length(raw_csr, gene_lengths, ss2_mask)
    med_len = float(np.median(gene_lengths))
    expected_ss2 = raw_csr[-n_ss2:].toarray() * (med_len / gene_lengths[None, :])
    assert np.allclose(normed_csr[-n_ss2:].toarray(), expected_ss2, rtol=1e-4, atol=1e-4), "Smart-seq2 长度归一化检验失败"
    assert np.allclose(normed_csr[:-n_ss2].toarray(), raw_csr[:-n_ss2].toarray(), atol=1e-6), "非 Smart-seq2 行不应被改变"

    obs = pd.DataFrame(
        {
            "id": (["DS_v3"] * (n_v3_hi + n_v3_lo + n_low_g + n_hi_mt)) + (["DS_v2"] * n_v2) + (["DS_ss2"] * n_ss2),
            "publication": (["PubA"] * (n_v3_hi + n_v3_lo + n_low_g + n_hi_mt)) + (["PubB"] * n_v2) + (["PubC"] * n_ss2),
            "bio_sample": (["B1"] * (n_v3_hi + n_v3_lo + n_low_g + n_hi_mt)) + (["B2"] * n_v2) + (["B3"] * n_ss2),
            "batch": (["B1"] * (n_v3_hi + n_v3_lo + n_low_g + n_hi_mt)) + (["B2"] * n_v2) + (["B3"] * n_ss2),
            "assay_sc": (["10x 3' v3"] * (n_v3_hi + n_v3_lo + n_low_g + n_hi_mt)) + (["10x 3' v2"] * n_v2) + (["Smart-seq2"] * n_ss2),
            "assay_differentiation": ["Guided Cortex"] * n_total,
            "assay_type_differentiation": ["guided"] * n_total,
            "organoid_age_days": [60] * n_total,
            "annot_level_2": np.where(np.arange(n_total) % 2 == 0, "Dorsal Telencephalic Neuron", "Dorsal Telencephalic NPC"),
        },
        index=pd.Index([f"cell_{i}" for i in range(n_total)]),
    )
    var = pd.DataFrame(
        {
            "ensembl": [f"ENSG{i+1:011d}" for i in range(n_genes)],
            "gene_symbol": gene_names,
            "gene_length": gene_lengths,
            "mt": [i < n_mt for i in range(n_genes)],
        },
        index=pd.Index(gene_names),
    )

    # 预先用 Scanpy 计算参考 log1p(CPM) 存入 /X，同时保存原始长度归一化矩阵至 layers/counts_lengthnorm
    ad_ref = ad.AnnData(X=normed_csr.copy(), obs=obs.copy(), var=var.copy())
    ad_ref.layers["counts_lengthnorm"] = normed_csr.copy()
    sc.pp.calculate_qc_metrics(ad_ref, qc_vars=["mt"], layer="counts_lengthnorm", inplace=True)
    sc.pp.normalize_total(ad_ref, target_sum=1_000_000.0)
    sc.pp.log1p(ad_ref)

    raw_test_h5ad = test_interim / "self_test_input.h5ad"
    ad_ref.write_h5ad(raw_test_h5ad)

    # 拷贝配置并在自测中启用主动硬过滤 + 150 HVGs + chunk=120
    test_cfg = copy.deepcopy(config)
    test_cfg["qc"]["apply_secondary_qc_filter"] = True
    test_cfg["hvg"]["n_top_genes"] = 150
    test_cfg["streaming"]["chunk_size"] = 120

    # 2. 运行 Step 2 前半段 (QC + HVG + 紧凑 .h5ad)
    stage1_meta = run_step02_qc_and_hvg(
        h5ad_path=raw_test_h5ad,
        config=test_cfg,
        paths=test_paths,
        apply_qc_filter=True,
        chunk_size_override=120,
        logger=logger,
    )

    assert stage1_meta["qc_stats"]["n_v3_datasets_bimodal"] == 1, "预期检测到 1 个 10x 3' v3 双峰数据集"
    n_kept = stage1_meta["extraction_summary"]["n_cells"]
    assert 500 <= n_kept < n_total - 100, f"预期剔除低基因/高MT/双峰谷底左侧细胞，实际剩余 {n_kept}"
    assert stage1_meta["extraction_summary"]["lognorm_verification"]["max_abs_diff"] < 1e-4, "CPM-log1p 抽样核验误差过大"

    # 3. 与 Scanpy 原生 seurat_v3 HVG 逐基因对比
    ad_out = ad.read_h5ad(test_hvg_h5ad)
    kept_idx = ad_ref.obs_names.isin(ad_out.obs_names)
    ad_ref_filt = ad_ref[kept_idx].copy()
    sc.pp.highly_variable_genes(
        ad_ref_filt,
        layer="counts_lengthnorm",
        n_top_genes=150,
        flavor="seurat_v3",
        batch_key="bio_sample",
    )
    ref_hvg_set = set(ad_ref_filt.var_names[ad_ref_filt.var["highly_variable"]])
    our_hvg_set = set(ad_out.var_names)
    overlap_ratio = len(ref_hvg_set & our_hvg_set) / 150.0
    logger.info("自测对照 Scanpy 原生 seurat_v3 HVG 重合率: %.2f%% (%d/150)", overlap_ratio * 100.0, len(ref_hvg_set & our_hvg_set))
    assert overlap_ratio >= 0.96, f"流式 seurat_v3 与 Scanpy 原生结果偏差过大: {overlap_ratio:.2%}"

    # 验证输出 .h5ad 中的 log1p(CPM) /X 与 Scanpy 原生结果一致
    assert np.allclose(ad_out.X.toarray(), ad_ref_filt[:, ad_out.var_names].X.toarray(), atol=1e-4), "输出 HVG X 与 Scanpy log1p(CPM) 不一致"

    # 4. 运行 Step 2 后半段 (50-PC 稀疏 PCA -> 30-NN -> UMAP -> Leiden res=1/80)
    emb_summary = run_pca_knn_umap_leiden(
        hvg_h5ad_path=test_hvg_h5ad,
        config=test_cfg,
        paths=test_paths,
        backend="cpu",
        skip_leiden80=False,
        logger=logger,
    )
    finalize_step02_report_and_plots(
        stage1_meta=stage1_meta,
        embedding_summary=emb_summary,
        config=test_cfg,
        paths=test_paths,
        logger=logger,
    )

    ad_final = ad.read_h5ad(test_hvg_h5ad)
    assert ad_final.obsm["X_pca"].shape == (n_kept, 50)
    assert ad_final.obsm["X_umap_unintegrated"].shape == (n_kept, 2)
    assert "leiden_unintegrated_res1" in ad_final.obs.columns
    assert "leiden_unintegrated_res80" in ad_final.obs.columns
    for fig_name in ["step02_qc_diagnostics.png", "step02_hvg_and_pca.png", "unintegrated_umap_extfig1a.png"]:
        p = test_figs / fig_name
        assert p.exists() and p.stat().st_size > 0, f"自测未生成图件: {p}"

    logger.info("==============================================================")
    logger.info("SELF-TEST PASSED: Smart-seq2 长度归一化、QC、双遍 Seurat v3 HVG、")
    logger.info("                  log1p(CPM)、稀疏 PCA、UMAP 与 Leiden 全部通过!")
    logger.info("自测结果目录: %s", test_results)
    logger.info("==============================================================")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="HNOCA Step 2: 质量控制、CPM-log1p 归一化、Seurat v3 HVG、稀疏 PCA、30-NN、UMAP 与 Leiden 聚类",
    )
    parser.add_argument(
        "--config",
        type=str,
        default="code/config/step02_preprocessing.yaml",
        help="YAML 配置文件路径（默认: code/config/step02_preprocessing.yaml）",
    )
    parser.add_argument(
        "--mode",
        type=str,
        choices=["self_test", "qc_and_hvg", "embed_and_cluster", "all"],
        default="all",
        help="执行模式",
    )
    parser.add_argument(
        "--h5ad-path",
        type=str,
        default=None,
        help="输入 .h5ad 路径（默认读取 YAML 中 paths.input_h5ad）",
    )
    parser.add_argument(
        "--apply-qc-filter",
        action="store_true",
        help="启用主动硬剔除低质量细胞（默认仅在未清洗原始数据上开启；对 Zenodo 已清洗图谱默认仅做审计）",
    )
    parser.add_argument(
        "--backend",
        type=str,
        choices=["auto", "cpu", "rapids"],
        default="auto",
        help="邻接图/UMAP/Leiden 计算后端（默认 auto: 有 rapids_singlecell+CUDA 时自动加速，否则 CPU Scanpy）",
    )
    parser.add_argument(
        "--skip-leiden80",
        action="store_true",
        help="跳过细粒度 Leiden resolution=80 聚类",
    )
    parser.add_argument(
        "--chunk-size",
        type=int,
        default=None,
        help="流式扫描矩阵分块大小（默认 25000）",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    config = load_yaml_config(args.config)
    paths = resolve_project_paths(config, project_root=PROJECT_ROOT, create_dirs=True)
    # 解析单文件型路径配置项
    path_cfg = config.get("paths", {})
    if "hvg_output_h5ad" in path_cfg:
        hvg_out = Path(path_cfg["hvg_output_h5ad"])
        paths["hvg_output_h5ad"] = hvg_out if hvg_out.is_absolute() else (PROJECT_ROOT / hvg_out).resolve()

    logger = setup_logger(
        name="step02_preprocessing",
        log_file=paths["logs_dir"] / f"step02_{args.mode}.log",
    )
    logger.info("项目根目录: %s", paths["project_root"])
    logger.info("运行模式: %s | 配置文件: %s", args.mode, args.config)

    if args.mode == "self_test":
        run_self_test(config, paths, logger)
        return

    input_h5ad = _resolve_input_path(args.h5ad_path, path_cfg.get("input_h5ad", "data/raw/hnoca_cleanedmeta.h5ad"), PROJECT_ROOT)
    hvg_h5ad = paths.get("hvg_output_h5ad", paths["interim_dir"] / "hnoca_step02_hvg3000.h5ad")

    stage1_meta: dict[str, Any] | None = None
    if args.mode in {"qc_and_hvg", "all"}:
        stage1_meta = run_step02_qc_and_hvg(
            h5ad_path=input_h5ad,
            config=config,
            paths=paths,
            apply_qc_filter=True if args.apply_qc_filter else None,
            chunk_size_override=args.chunk_size,
            logger=logger,
        )
        if args.mode == "qc_and_hvg":
            logger.info("Step 2 前半段 (`qc_and_hvg`) 完成！请继续运行 `--mode embed_and_cluster` 完成 PCA/UMAP/Leiden。")
            return

    if args.mode in {"embed_and_cluster", "all"}:
        if stage1_meta is None:
            meta_json = paths["interim_dir"] / "step02_qc_hvg_metadata.json"
            if meta_json.exists():
                import json

                with meta_json.open("r", encoding="utf-8") as fh:
                    stage1_meta = json.load(fh)
            else:
                stage1_meta = {
                    "methods_section": config.get("project", {}).get("methods_section"),
                    "input_h5ad": str(input_h5ad),
                    "counts_layer": config.get("qc", {}).get("counts_layer"),
                    "qc_stats": {},
                    "hvg_stats": {},
                    "extraction_summary": {"hvg_h5ad_path": str(hvg_h5ad)},
                }

        emb_summary = run_pca_knn_umap_leiden(
            hvg_h5ad_path=hvg_h5ad,
            config=config,
            paths=paths,
            backend=args.backend,
            skip_leiden80=args.skip_leiden80,
            logger=logger,
        )
        finalize_step02_report_and_plots(
            stage1_meta=stage1_meta,
            embedding_summary=emb_summary,
            config=config,
            paths=paths,
            logger=logger,
        )


if __name__ == "__main__":
    main()
