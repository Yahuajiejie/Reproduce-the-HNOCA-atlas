"""
Step 2 单细胞转录组预处理模块 (`preprocessing.py`)
===================================================

严格对应论文 He et al. (Nature, 2024) Methods Section 2:
"Preprocessing of the HNOCA scRNA-seq data"

面向本地 WSL / Ubuntu (40 GB RAM, RTX 5090) 设计的全流式低内存管线：
1. **质量控制与异常细胞核验/过滤**：
   - `n_genes_by_counts >= 200`；
   - `n_genes_by_counts` 与 `pct_counts_mt` 的全局 z-score 位于 `[-1.96, 1.96]`；
   - 对 10x Genomics 3' v3 (>500 细胞) 数据集拟合双峰高斯混合模型，检测并剔除低表达谷底左侧细胞；
   - 实现 Smart-seq2 细胞按基因最大长度归一化再乘以全基因中位长度的稀疏矩阵方法 (`normalize_smartseq2_gene_length`)。
2. **归一化与对数化验证**：
   - 基于全 36,842 基因总计数执行 CPM (`target_sum = 1,000,000`) + 自然对数 `ln(x + 1)`，并与图谱已存 `/X` 抽样核验一致性。
3. **双遍流式批次感知高变基因筛选 (`Seurat v3`)**：
   - 严格等价于 `scanpy.pp.highly_variable_genes(..., flavor='seurat_v3', batch_key='bio_sample', n_top_genes=3000)`；
   - Pass 1 统计每批次基因均值/方差 -> 逐批次运行 `skmisc.loess` (degree=2, span=0.3) -> Pass 2 截断求和计算标准化方差并筛选 Top 3,000 HVGs。
4. **流式构建紧凑 3,000-HVG `.h5ad` 并完成非整合嵌入与双分辨率聚类**：
   - 使用 `h5py` 可扩展数据集将 `/X` (`log1p(CPM)`) 与 `/layers/counts_lengthnorm` 分块写入磁盘，峰值内存 < 2 GB；
   - 稀疏 PCA (50 PCs, `arpack`) -> 释放表达矩阵 -> 30-NN (`cosine`) -> UMAP -> Leiden 聚类（粗粒度 `resolution=1` 与细粒度 `resolution=80`）。
"""

from __future__ import annotations

import gc
import logging
from pathlib import Path
from typing import Any

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from sklearn.mixture import GaussianMixture
from skmisc.loess import loess
from tqdm import tqdm

from code.data.curation import _read_h5ad_obs_var, inspect_h5ad_structure
from code.utils.io_utils import save_json, save_markdown
from code.utils.plotting_step02 import (
    plot_step02_hvg_and_pca,
    plot_step02_qc_diagnostics,
    plot_step02_unintegrated_umap,
)

try:
    from anndata.io import read_elem, write_elem
except ImportError:
    from anndata.experimental import read_elem, write_elem


# ==============================================================================
# 1. 10x 3' v3 双峰分布检验 & Smart-seq2 基因长度归一化
# ==============================================================================


def detect_bimodal_valley_10x_v3(
    n_genes_arr: np.ndarray,
    random_state: int = 42,
) -> dict[str, Any]:
    """
    针对 10x Genomics 3' v3 数据集检测每细胞表达基因数直方图是否存在双峰，
    若存在双峰则返回两峰值之间的谷底阈值（Methods Section 2）。
    """
    arr = np.asarray(n_genes_arr, dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    if arr.size < 20 or float(np.std(arr)) < 1e-6:
        return {
            "is_bimodal": False,
            "valley_threshold": None,
            "peak_low": None,
            "peak_high": None,
            "bic_1": None,
            "bic_2": None,
            "delta_bic": 0.0,
            "n_cells_below_valley": 0,
        }

    x = arr.reshape(-1, 1)
    gmm1 = GaussianMixture(n_components=1, random_state=random_state).fit(x)
    gmm2 = GaussianMixture(n_components=2, random_state=random_state).fit(x)
    bic_1 = float(gmm1.bic(x))
    bic_2 = float(gmm2.bic(x))
    delta_bic = bic_1 - bic_2

    means = gmm2.means_.ravel()
    stds = np.sqrt(gmm2.covariances_.ravel())
    weights = gmm2.weights_.ravel()
    order = np.argsort(means)
    mu1, mu2 = float(means[order[0]]), float(means[order[1]])
    sd1, sd2 = float(stds[order[0]]), float(stds[order[1]])
    w1, w2 = float(weights[order[0]]), float(weights[order[1]])

    x_grid = np.linspace(float(arr.min()), float(arr.max()), 512)
    pdf = np.exp(gmm2.score_samples(x_grid.reshape(-1, 1)))
    local_max = np.where((pdf[1:-1] > pdf[:-2]) & (pdf[1:-1] >= pdf[2:]))[0] + 1

    is_bimodal = False
    valley: float | None = None
    peak_low: float | None = None
    peak_high: float | None = None

    if len(local_max) >= 2:
        if len(local_max) == 2:
            i_lo, i_hi = int(local_max[0]), int(local_max[1])
        else:
            i_lo = int(local_max[np.argmin(np.abs(x_grid[local_max] - mu1))])
            i_hi = int(local_max[np.argmin(np.abs(x_grid[local_max] - mu2))])

        if i_lo < i_hi:
            valley_rel = int(np.argmin(pdf[i_lo : i_hi + 1]))
            if 0 < valley_rel < (i_hi - i_lo):
                cand_valley = float(x_grid[i_lo + valley_rel])
                peak_low = float(x_grid[i_lo])
                peak_high = float(x_grid[i_hi])
                if (
                    delta_bic > 20.0
                    and min(w1, w2) >= 0.05
                    and (mu2 - mu1) > 0.5 * (sd1 + sd2)
                ):
                    is_bimodal = True
                    valley = cand_valley

    n_below = int(np.sum(arr < valley)) if (is_bimodal and valley is not None) else 0
    return {
        "is_bimodal": is_bimodal,
        "valley_threshold": valley,
        "peak_low": peak_low,
        "peak_high": peak_high,
        "bic_1": bic_1,
        "bic_2": bic_2,
        "delta_bic": float(delta_bic),
        "n_cells_below_valley": n_below,
    }


def normalize_smartseq2_gene_length(
    counts_csr: sp.csr_matrix,
    gene_lengths: np.ndarray,
    smartseq2_mask: np.ndarray,
) -> sp.csr_matrix:
    """
    对应 Methods Section 2 的 Smart-seq2 基因长度归一化算法：
    1) 将 Smart-seq2 细胞的原始 read counts 除以对应基因最大长度；
    2) 再乘以全基因中位基因长度，使其与 UMI counts 处于同一量纲。

    注：全程在 CSR 稀疏数据结构上原地按行缩放，不发生稠密转换。
    """
    valid_len = np.asarray(gene_lengths, dtype=np.float64)
    pos_len = valid_len > 0
    if not np.any(pos_len):
        raise ValueError("gene_length 中没有有效正值，无法执行 Smart-seq2 长度归一化。")

    med_len = float(np.median(valid_len[pos_len]))
    scale_vec = np.where(pos_len, med_len / np.where(pos_len, valid_len, 1.0), 0.0).astype(np.float32)

    out = counts_csr.tocsr(copy=True)
    out.data = out.data.astype(np.float32, copy=True)
    ss2_rows = np.flatnonzero(np.asarray(smartseq2_mask, dtype=bool))
    for r in ss2_rows:
        s, e = int(out.indptr[r]), int(out.indptr[r + 1])
        if e > s:
            out.data[s:e] *= scale_vec[out.indices[s:e]]
    out.eliminate_zeros()
    return out


# ==============================================================================
# 2. 流式 Pass 1: 计算单细胞 QC 指标并累积每批次原始计数一/二阶矩
# ==============================================================================


def compute_qc_and_batch_moments_streaming(
    h5ad_path: Path | str,
    counts_key: str,
    mt_mask: np.ndarray,
    batch_codes: np.ndarray,
    n_batches: int,
    row_active_mask: np.ndarray | None = None,
    chunk_size: int = 25000,
    logger: logging.Logger | None = None,
) -> dict[str, Any]:
    """
    单遍流式扫描 `counts_key`（如 `layers/counts_lengthnorm`），同时完成两项计算：
    1) 全细胞 QC 指标：`n_genes_by_counts`, `total_counts`, `total_counts_mt`, `pct_counts_mt`；
    2) 每个生物样本批次 (`bio_sample`) × 每个基因的 `sum` 与 `sum(x^2)`（用于 Seurat v3 HVG）。
    """
    path = Path(h5ad_path)
    mt_mask_arr = np.asarray(mt_mask, dtype=bool)
    b_codes_arr = np.asarray(batch_codes, dtype=np.int32)
    active_all = (
        np.ones(len(b_codes_arr), dtype=bool)
        if row_active_mask is None
        else np.asarray(row_active_mask, dtype=bool)
    )

    with h5py.File(path, "r") as h5f:
        node = h5f[counts_key]
        shape = node.attrs["shape"]
        n_cells, n_genes = int(shape[0]), int(shape[1])
        if n_cells != len(b_codes_arr):
            raise ValueError(f"{counts_key} 行数 ({n_cells}) 与细胞数 ({len(b_codes_arr)}) 不一致。")
        if n_genes != len(mt_mask_arr):
            raise ValueError(f"{counts_key} 基因数 ({n_genes}) 与 mt_mask 长度 ({len(mt_mask_arr)}) 不一致。")

        n_genes_by_counts = np.zeros(n_cells, dtype=np.int32)
        total_counts = np.zeros(n_cells, dtype=np.float64)
        total_counts_mt = np.zeros(n_cells, dtype=np.float64)

        batch_sum = np.zeros((n_batches, n_genes), dtype=np.float64)
        batch_sum2 = np.zeros((n_batches, n_genes), dtype=np.float64)
        batch_n_cells = np.zeros(n_batches, dtype=np.int64)

        indptr = node["indptr"][:]
        indices_ds = node["indices"]
        data_ds = node["data"]

        if logger:
            logger.info("Pass 1 流式扫描 `%s` 计算 QC 指标与批次矩 (%d × %d, chunk=%d)...", counts_key, n_cells, n_genes, chunk_size)

        for start in tqdm(range(0, n_cells, chunk_size), desc="Pass 1 (QC & moments)", unit="chunk"):
            end = min(start + chunk_size, n_cells)
            n_chunk = end - start
            ptr_s, ptr_e = int(indptr[start]), int(indptr[end])
            c_indptr = indptr[start : end + 1] - ptr_s
            c_indices = np.asarray(indices_ds[ptr_s:ptr_e], dtype=np.int32)
            c_data = np.asarray(data_ds[ptr_s:ptr_e], dtype=np.float64)

            row_lens = np.diff(c_indptr)
            row_ids_nz = np.repeat(np.arange(n_chunk, dtype=np.int32), row_lens)
            pos = c_data > 0

            if pos.any():
                pos_rows = row_ids_nz[pos]
                pos_data = c_data[pos]
                pos_cols = c_indices[pos]
                n_genes_by_counts[start:end] = np.bincount(pos_rows, minlength=n_chunk)
                total_counts[start:end] = np.bincount(pos_rows, weights=pos_data, minlength=n_chunk)
                mt_hits = mt_mask_arr[pos_cols]
                if mt_hits.any():
                    total_counts_mt[start:end] = np.bincount(
                        pos_rows[mt_hits],
                        weights=pos_data[mt_hits],
                        minlength=n_chunk,
                    )

            # 使用单次稀疏 SpMM (B @ chunk_csr) 并行累加本分块内所有活跃批次的均值/方差矩
            chunk_active = active_all[start:end] & (b_codes_arr[start:end] >= 0)
            if chunk_active.any():
                act_rows = np.flatnonzero(chunk_active)
                act_batches = b_codes_arr[start:end][act_rows]
                u_batches, local_b_idx, counts_per_b = np.unique(
                    act_batches, return_inverse=True, return_counts=True
                )
                batch_n_cells[u_batches] += counts_per_b

                chunk_csr = sp.csr_matrix((c_data, c_indices, c_indptr), shape=(n_chunk, n_genes), copy=False)
                chunk_csr_sq = sp.csr_matrix((c_data * c_data, c_indices, c_indptr), shape=(n_chunk, n_genes), copy=False)
                b_mat = sp.csr_matrix(
                    (np.ones(len(act_rows), dtype=np.float64), (local_b_idx, act_rows)),
                    shape=(len(u_batches), n_chunk),
                )
                batch_sum[u_batches] += (b_mat @ chunk_csr).toarray()
                batch_sum2[u_batches] += (b_mat @ chunk_csr_sq).toarray()
                del chunk_csr, chunk_csr_sq, b_mat, act_rows, act_batches, u_batches, local_b_idx

            del c_indptr, c_indices, c_data, row_lens, row_ids_nz, pos

    pct_counts_mt = np.where(
        total_counts > 0,
        100.0 * total_counts_mt / np.where(total_counts > 0, total_counts, 1.0),
        0.0,
    )
    qc_df = pd.DataFrame(
        {
            "n_genes_by_counts": n_genes_by_counts,
            "total_counts": total_counts,
            "total_counts_mt": total_counts_mt,
            "pct_counts_mt": pct_counts_mt,
        }
    )
    return {
        "qc_df": qc_df,
        "batch_sum": batch_sum,
        "batch_sum2": batch_sum2,
        "batch_n_cells": batch_n_cells,
        "n_cells": n_cells,
        "n_genes": n_genes,
    }


def evaluate_qc_filtering_rules(
    obs: pd.DataFrame,
    qc_df: pd.DataFrame,
    config: dict[str, Any],
    logger: logging.Logger | None = None,
) -> tuple[np.ndarray, pd.DataFrame, pd.DataFrame, dict[str, Any], dict[str, np.ndarray]]:
    """
    评估并执行 Methods Section 2 全部 3 条质量控制规则：
    1) `n_genes_by_counts >= 200`；
    2) `|z(n_genes_by_counts)| <= 1.96` 且 `|z(pct_counts_mt)| <= 1.96`；
    3) 对过滤后细胞数 > 500 的 `10x 3' v3` 数据集拟合双峰模型并剔除谷底左侧细胞。
    """
    cols = config.get("columns", {})
    qc_cfg = config.get("qc", {})
    min_genes = int(qc_cfg.get("min_genes", 200))
    z_thresh = float(qc_cfg.get("zscore_threshold", 1.96))
    v3_assay = str(qc_cfg.get("v3_assay_value", "10x 3' v3"))
    v3_min_cells = int(qc_cfg.get("v3_min_cells", 500))
    seed = int(config.get("embedding", {}).get("random_seed", 42))

    ng = qc_df["n_genes_by_counts"].to_numpy(dtype=np.float64)
    mt = qc_df["pct_counts_mt"].to_numpy(dtype=np.float64)
    n_cells = len(ng)

    ng_mean, ng_std = float(np.mean(ng)), float(np.std(ng, ddof=0))
    mt_mean, mt_std = float(np.mean(mt)), float(np.std(mt, ddof=0))
    z_ng = (ng - ng_mean) / ng_std if ng_std > 0 else np.zeros_like(ng)
    z_mt = (mt - mt_mean) / mt_std if mt_std > 0 else np.zeros_like(mt)

    pass_min_genes = ng >= min_genes
    pass_z_ng = np.abs(z_ng) <= z_thresh
    pass_z_mt = np.abs(z_mt) <= z_thresh
    pass_base = pass_min_genes & pass_z_ng & pass_z_mt

    # 10x 3' v3 数据集双峰检验
    ds_col = cols.get("dataset_id", "id")
    assay_col = cols.get("assay", "assay_sc")
    pass_v3_bimodal = np.ones(n_cells, dtype=bool)
    v3_rows: list[dict[str, Any]] = []
    sample_v3_arrays: dict[str, np.ndarray] = {}

    if ds_col in obs.columns and assay_col in obs.columns:
        ds_series = obs[ds_col].astype("string").fillna("Unknown")
        assay_series = obs[assay_col].astype("string").fillna("")
        is_v3_cell = (assay_series == v3_assay).to_numpy()
        v3_datasets = ds_series[is_v3_cell].unique().tolist()

        for ds_id in v3_datasets:
            mask_ds = (ds_series == ds_id).to_numpy() & is_v3_cell & pass_base
            n_ds = int(mask_ds.sum())
            if n_ds <= v3_min_cells:
                continue
            ng_sub = ng[mask_ds]
            res = detect_bimodal_valley_10x_v3(ng_sub, random_state=seed)
            v3_rows.append({"dataset_id": str(ds_id), "n_cells_checked": n_ds, **res})
            if res["is_bimodal"] and res["valley_threshold"] is not None:
                below_mask = mask_ds & (ng < float(res["valley_threshold"]))
                pass_v3_bimodal[below_mask] = False
                sample_v3_arrays[str(ds_id)] = ng_sub
            elif len(sample_v3_arrays) < 3:
                sample_v3_arrays[str(ds_id)] = ng_sub

    v3_bimodal_df = pd.DataFrame(v3_rows)
    if not v3_bimodal_df.empty:
        # 优先保留代表性的双峰数据集和最大数据集数组用于绘图
        top_ids = (
            v3_bimodal_df.sort_values(["is_bimodal", "delta_bic", "n_cells_checked"], ascending=False)
            .head(4)["dataset_id"]
            .tolist()
        )
        sample_v3_arrays = {k: v for k, v in sample_v3_arrays.items() if k in set(top_ids)}

    keep_mask = pass_base & pass_v3_bimodal
    rule_summary_df = pd.DataFrame(
        [
            {
                "rule": f"n_genes_by_counts >= {min_genes}",
                "failed_cells": int((~pass_min_genes).sum()),
                "failed_pct": round(100.0 * (~pass_min_genes).mean(), 4),
            },
            {
                "rule": f"|z(n_genes_by_counts)| <= {z_thresh}",
                "failed_cells": int((~pass_z_ng).sum()),
                "failed_pct": round(100.0 * (~pass_z_ng).mean(), 4),
            },
            {
                "rule": f"|z(pct_counts_mt)| <= {z_thresh}",
                "failed_cells": int((~pass_z_mt).sum()),
                "failed_pct": round(100.0 * (~pass_z_mt).mean(), 4),
            },
            {
                "rule": f"10x 3' v3 bimodal valley (>{v3_min_cells} cells)",
                "failed_cells": int((~pass_v3_bimodal).sum()),
                "failed_pct": round(100.0 * (~pass_v3_bimodal).mean(), 4),
            },
            {
                "rule": "Combined QC rules (pass all)",
                "failed_cells": int((~keep_mask).sum()),
                "failed_pct": round(100.0 * (~keep_mask).mean(), 4),
            },
        ]
    )

    qc_stats = {
        "n_cells_total": int(n_cells),
        "n_cells_pass_all": int(keep_mask.sum()),
        "n_cells_fail_any": int((~keep_mask).sum()),
        "min_genes_threshold": min_genes,
        "zscore_threshold": z_thresh,
        "n_genes_mean": ng_mean,
        "n_genes_std": ng_std,
        "n_genes_z_low": ng_mean - z_thresh * ng_std,
        "n_genes_z_high": ng_mean + z_thresh * ng_std,
        "pct_mt_mean": mt_mean,
        "pct_mt_std": mt_std,
        "pct_mt_z_low": mt_mean - z_thresh * mt_std,
        "pct_mt_z_high": mt_mean + z_thresh * mt_std,
        "n_v3_datasets_checked": int(len(v3_bimodal_df)),
        "n_v3_datasets_bimodal": int(v3_bimodal_df["is_bimodal"].sum()) if not v3_bimodal_df.empty else 0,
        "apply_secondary_qc_filter": bool(qc_cfg.get("apply_secondary_qc_filter", False)),
    }
    if logger:
        logger.info(
            "QC 审计完成: 总细胞=%d, 全部规则达标=%d (未达标=%d, 其中 10x v3 双峰谷底左侧=%d)",
            qc_stats["n_cells_total"],
            qc_stats["n_cells_pass_all"],
            qc_stats["n_cells_fail_any"],
            int((~pass_v3_bimodal).sum()),
        )
    return keep_mask, rule_summary_df, v3_bimodal_df, qc_stats, sample_v3_arrays


# ==============================================================================
# 3. 流式 Pass 2: Seurat v3 批次感知 3,000 高变基因筛选
# ==============================================================================


def compute_hvg_seurat_v3_streaming(
    h5ad_path: Path | str,
    counts_key: str,
    var: pd.DataFrame,
    batch_codes: np.ndarray,
    batch_names: list[str],
    batch_sum: np.ndarray,
    batch_sum2: np.ndarray,
    batch_n_cells: np.ndarray,
    row_active_mask: np.ndarray | None = None,
    n_top_genes: int = 3000,
    flavor: str = "seurat_v3",
    span: float = 0.3,
    chunk_size: int = 25000,
    logger: logging.Logger | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """
    双遍流式实现 Scanpy `highly_variable_genes(..., flavor='seurat_v3', batch_key='bio_sample')`：
    1) 利用 Pass 1 的 `batch_sum` 与 `batch_sum2` 逐批次拟合 LOESS 方差-均值趋势，得到截断阈值 `clip_val`；
    2) Pass 2 流式扫描 `counts_key` 对每个非零元素执行截断并累加 `clip_sum` 与 `clip_sum2`；
    3) 汇总跨批次的 `highly_variable_nbatches`、`highly_variable_rank` 与 `variances_norm`，输出排序及 Top 3,000 HVG。
    """
    path = Path(h5ad_path)
    n_batches, n_genes = batch_sum.shape
    b_codes_arr = np.asarray(batch_codes, dtype=np.int32)
    active_all = (
        np.ones(len(b_codes_arr), dtype=bool)
        if row_active_mask is None
        else np.asarray(row_active_mask, dtype=bool)
    )

    batch_means = np.zeros((n_batches, n_genes), dtype=np.float64)
    reg_std = np.zeros((n_batches, n_genes), dtype=np.float64)
    clip_val = np.zeros((n_batches, n_genes), dtype=np.float64)
    valid_batch = np.zeros(n_batches, dtype=bool)
    loess_fallbacks = 0

    for b in range(n_batches):
        n_b = int(batch_n_cells[b])
        if n_b < 2:
            continue
        mean_b = batch_sum[b] / float(n_b)
        var_b = np.maximum(0.0, (batch_sum2[b] - float(n_b) * (mean_b**2)) / float(n_b - 1))
        not_const = (var_b > 0) & (mean_b > 0)
        if int(not_const.sum()) < 10:
            continue

        valid_batch[b] = True
        batch_means[b] = mean_b
        x_log = np.log10(mean_b[not_const])
        y_log = np.log10(var_b[not_const])
        est_var_log = np.zeros(int(not_const.sum()), dtype=np.float64)
        try:
            model = loess(x_log, y_log, span=span, degree=2)
            model.fit()
            est_var_log = np.asarray(model.outputs.fitted_values, dtype=np.float64)
            if not np.all(np.isfinite(est_var_log)):
                raise FloatingPointError("LOESS returned non-finite fitted values")
        except Exception:
            loess_fallbacks += 1
            est_var_log = y_log

        reg_std_b = np.zeros(n_genes, dtype=np.float64)
        reg_std_b[not_const] = np.sqrt(np.power(10.0, est_var_log))
        reg_std[b] = reg_std_b
        clip_val[b] = reg_std_b * np.sqrt(float(n_b)) + mean_b

    n_valid_batches = int(valid_batch.sum())
    if n_valid_batches == 0:
        raise RuntimeError("没有足够细胞与基因表达的有效批次用于拟合 Seurat v3 HVG。")
    if logger:
        logger.info(
            "LOESS 拟合完成: %d/%d 个有效批次 (fallback=%d)，开始 Pass 2 流式截断方差累计...",
            n_valid_batches,
            n_batches,
            loess_fallbacks,
        )

    clip_sum = np.zeros((n_batches, n_genes), dtype=np.float64)
    clip_sum2 = np.zeros((n_batches, n_genes), dtype=np.float64)

    with h5py.File(path, "r") as h5f:
        node = h5f[counts_key]
        indptr = node["indptr"][:]
        indices_ds = node["indices"]
        data_ds = node["data"]
        n_cells = len(b_codes_arr)

        for start in tqdm(range(0, n_cells, chunk_size), desc="Pass 2 (Seurat v3 HVG)", unit="chunk"):
            end = min(start + chunk_size, n_cells)
            n_chunk = end - start
            chunk_b = b_codes_arr[start:end]
            valid_row_mask = active_all[start:end] & (chunk_b >= 0)
            if not valid_row_mask.any():
                continue
            valid_row_mask[valid_row_mask] &= valid_batch[chunk_b[valid_row_mask]]
            if not valid_row_mask.any():
                continue

            ptr_s, ptr_e = int(indptr[start]), int(indptr[end])
            c_indptr = indptr[start : end + 1] - ptr_s
            c_indices = np.asarray(indices_ds[ptr_s:ptr_e], dtype=np.int32)
            c_data = np.asarray(data_ds[ptr_s:ptr_e], dtype=np.float64)
            chunk_csr = sp.csr_matrix((c_data, c_indices, c_indptr), shape=(n_chunk, n_genes), copy=False)

            act_rows = np.flatnonzero(valid_row_mask)
            sub_csr = chunk_csr[act_rows]
            sub_batches = chunk_b[act_rows]
            sub_lens = np.diff(sub_csr.indptr)
            b_per_nz = np.repeat(sub_batches, sub_lens)

            c_clip = np.minimum(sub_csr.data, clip_val[b_per_nz, sub_csr.indices])
            sub_clip = sp.csr_matrix((c_clip, sub_csr.indices, sub_csr.indptr), shape=sub_csr.shape, copy=False)
            sub_clip_sq = sp.csr_matrix((c_clip * c_clip, sub_csr.indices, sub_csr.indptr), shape=sub_csr.shape, copy=False)

            u_batches, local_b_idx = np.unique(sub_batches, return_inverse=True)
            b_mat = sp.csr_matrix(
                (np.ones(len(act_rows), dtype=np.float64), (local_b_idx, np.arange(len(act_rows)))),
                shape=(len(u_batches), len(act_rows)),
            )
            clip_sum[u_batches] += (b_mat @ sub_clip).toarray()
            clip_sum2[u_batches] += (b_mat @ sub_clip_sq).toarray()

            del c_indptr, c_indices, c_data, chunk_csr, sub_csr, sub_clip, sub_clip_sq, b_mat, b_per_nz, c_clip

    # 计算逐批次标准化方差与跨批次秩汇聚（严格等价于 Scanpy seurat_v3 多批次汇总规则）
    valid_b_indices = np.flatnonzero(valid_batch)
    norm_vars = np.zeros((len(valid_b_indices), n_genes), dtype=np.float64)
    ranks_top = np.full((len(valid_b_indices), n_genes), np.nan, dtype=np.float64)

    for k, b in enumerate(valid_b_indices):
        n_b = float(batch_n_cells[b])
        mean_b = batch_means[b]
        rstd_b = reg_std[b]
        denom = (n_b - 1.0) * (rstd_b**2)
        pos_denom = denom > 0
        nv = np.zeros(n_genes, dtype=np.float64)
        numer = clip_sum2[b] - 2.0 * mean_b * clip_sum[b] + n_b * (mean_b**2)
        nv[pos_denom] = numer[pos_denom] / denom[pos_denom]
        norm_vars[k] = nv

        # 降序排名 (0 为最大方差基因)，仅保留排入 Top n_top_genes 的秩
        rank_b = np.argsort(np.argsort(-nv, kind="mergesort"), kind="mergesort").astype(np.float64)
        rank_b[rank_b >= n_top_genes] = np.nan
        ranks_top[k] = rank_b

    total_valid_cells = float(batch_n_cells[valid_b_indices].sum())
    global_means = batch_sum[valid_b_indices].sum(axis=0) / max(total_valid_cells, 1.0)
    global_var = np.maximum(
        0.0,
        (batch_sum2[valid_b_indices].sum(axis=0) - total_valid_cells * (global_means**2))
        / max(total_valid_cells - 1.0, 1.0),
    )
    variances_norm = np.mean(norm_vars, axis=0)
    nbatches_hvg = np.sum(~np.isnan(ranks_top), axis=0).astype(int)
    # 避免对全 NaN 列调用 np.nanmedian 时产生 RuntimeWarning
    median_ranks = np.full(n_genes, np.nan, dtype=np.float64)
    has_any_top = nbatches_hvg > 0
    if has_any_top.any():
        median_ranks[has_any_top] = np.nanmedian(ranks_top[:, has_any_top], axis=0)

    hvg_df = pd.DataFrame(
        {
            "gene_index": np.arange(n_genes, dtype=np.int32),
            "feature_id": var.index.astype(str).to_numpy(),
            "means": global_means,
            "variances": global_var,
            "variances_norm": variances_norm,
            "highly_variable_nbatches": nbatches_hvg,
            "highly_variable_rank": median_ranks,
        },
        index=var.index,
    )
    if "ensembl" in var.columns:
        hvg_df["ensembl"] = var["ensembl"].astype(str).to_numpy()
    if "gene_symbol" in var.columns:
        hvg_df["gene_symbol"] = var["gene_symbol"].astype(str).to_numpy()

    # 排序准则严格区分 Scanpy 两种 flavor（PR #2792）：
    # - seurat_v3 (Scanpy v1.9.3 原文所用): 先按跨批次中位秩 highly_variable_rank 升序，再用 highly_variable_nbatches 降序打破并列；
    # - seurat_v3_paper: 先按检出批次数 highly_variable_nbatches 降序，再用 highly_variable_rank 升序。
    if flavor == "seurat_v3":
        sort_cols = ["highly_variable_rank", "highly_variable_nbatches", "variances_norm"]
        sort_asc = [True, False, False]
    elif flavor == "seurat_v3_paper":
        sort_cols = ["highly_variable_nbatches", "highly_variable_rank", "variances_norm"]
        sort_asc = [False, True, False]
    else:
        raise ValueError(f"不支持的 Seurat v3 HVG flavor: '{flavor}'（仅支持 'seurat_v3' 或 'seurat_v3_paper'）")

    sorted_df = hvg_df.sort_values(
        by=sort_cols,
        ascending=sort_asc,
        na_position="last",
    )
    top_gene_indices = sorted_df.head(n_top_genes)["gene_index"].to_numpy()
    hvg_df["highly_variable"] = False
    hvg_df.iloc[top_gene_indices, hvg_df.columns.get_loc("highly_variable")] = True

    hvg_stats: dict[str, Any] = {
        "flavor": flavor,
        "n_top_genes_requested": int(n_top_genes),
        "n_hvg_selected": int(hvg_df["highly_variable"].sum()),
        "n_valid_batches": n_valid_batches,
        "loess_fallbacks": int(loess_fallbacks),
    }
    if "highly_variable" in var.columns:
        stored_hvg = var["highly_variable"].astype(bool).to_numpy()
        recomp_hvg = hvg_df["highly_variable"].to_numpy(dtype=bool)
        n_overlap = int(np.sum(stored_hvg & recomp_hvg))
        n_stored = int(np.sum(stored_hvg))
        hvg_stats.update(
            {
                "n_stored_hvg": n_stored,
                "overlap_with_stored_count": n_overlap,
                "overlap_with_stored_pct": round(100.0 * n_overlap / max(len(top_gene_indices), 1), 2),
                "jaccard_with_stored": round(n_overlap / max(int(np.sum(stored_hvg | recomp_hvg)), 1), 4),
            }
        )
        if logger:
            logger.info(
                "HVG 筛选完成: 选中 %d 个基因；与图谱原存储 HVG 重合 %d/%d (%.2f%%, Jaccard=%.4f)",
                len(top_gene_indices),
                n_overlap,
                n_stored,
                hvg_stats["overlap_with_stored_pct"],
                hvg_stats["jaccard_with_stored"],
            )
    return hvg_df, hvg_stats


# ==============================================================================
# 4. 流式构造紧凑 3,000-HVG .h5ad（写入 CPM-log1p 与 counts_lengthnorm）并核验 /X
# ==============================================================================


def _append_csr_chunk_to_h5(
    grp: h5py.Group,
    indptr_buf: list[np.ndarray],
    row_offset: int,
    nnz_offset: int,
    chunk_indices: np.ndarray,
    chunk_data: np.ndarray,
    chunk_indptr: np.ndarray,
) -> tuple[int, int]:
    """将单个 CSR 分块追加写入 HDF5 可扩展 dataset，几乎零额外内存占用。"""
    n_rows_chunk = len(chunk_indptr) - 1
    local_indptr = chunk_indptr[1:].astype(np.int64) + nnz_offset
    indptr_buf[0][row_offset + 1 : row_offset + 1 + n_rows_chunk] = local_indptr

    n_new = len(chunk_data)
    if n_new > 0:
        idx_ds = grp["indices"]
        dat_ds = grp["data"]
        new_total = nnz_offset + n_new
        idx_ds.resize((new_total,))
        dat_ds.resize((new_total,))
        idx_ds[nnz_offset:new_total] = chunk_indices
        dat_ds[nnz_offset:new_total] = chunk_data

    return row_offset + n_rows_chunk, nnz_offset + n_new


def extract_hvg_and_lognorm_streaming(
    h5ad_path: Path | str,
    counts_key: str,
    lognorm_key: str | None,
    obs: pd.DataFrame,
    var: pd.DataFrame,
    hvg_indices: np.ndarray,
    total_counts_all_genes: np.ndarray,
    keep_mask: np.ndarray | None,
    dataset_labels: np.ndarray,
    output_h5ad_path: Path | str,
    target_sum: float = 1_000_000.0,
    chunk_size: int = 25000,
    verify_sample_cells: int = 5000,
    logger: logging.Logger | None = None,
) -> dict[str, Any]:
    """
    流式将原始矩阵裁剪至 3,000 个高变基因，同时完成：
    1) 计算全基因总量归一化的 `log1p(CPM)` 存入 `/X`；
    2) 保留 3,000-HVG 计数存入 `/layers/counts_lengthnorm`；
    3) 分块直写标准 `.h5ad` 至磁盘（峰值内存 < 2 GB）；
    4) 统计各数据集在 3,000 HVGs 中的检出比例（对照论文 72% 均值基准）并抽样核对 `/X`。
    """
    src_path = Path(h5ad_path)
    out_path = Path(output_h5ad_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    sorted_hvg_idx = np.sort(np.asarray(hvg_indices, dtype=np.int32))
    n_hvg = len(sorted_hvg_idx)
    n_total_cells = len(obs)
    active_all = (
        np.ones(n_total_cells, dtype=bool)
        if keep_mask is None
        else np.asarray(keep_mask, dtype=bool)
    )
    n_out_cells = int(active_all.sum())

    obs_out = obs.loc[active_all].copy()
    if obs_out.index.name in obs_out.columns:
        obs_out.index.name = None
    var_out = var.iloc[sorted_hvg_idx].copy()
    if var_out.index.name in var_out.columns:
        var_out.index.name = None

    # 数据集 HVG 检出统计初始化
    ds_series = pd.Series(dataset_labels, dtype="string").fillna("Unknown").astype(str)
    ds_active = ds_series.iloc[np.flatnonzero(active_all)]
    ds_cat = pd.Categorical(ds_active)
    ds_names = [str(x) for x in ds_cat.categories]
    ds_codes_out = np.asarray(ds_cat.codes, dtype=np.int32)
    detected_hvg = np.zeros((len(ds_names), n_hvg), dtype=bool)

    with h5py.File(src_path, "r") as src_f, h5py.File(out_path, "w") as dst_f:
        dst_f.attrs["encoding-type"] = "anndata"
        dst_f.attrs["encoding-version"] = "0.1.0"

        write_elem(dst_f, "obs", obs_out)
        write_elem(dst_f, "var", var_out)
        write_elem(
            dst_f,
            "uns",
            {
                "log1p": {},
                "hvg": {"flavor": "seurat_v3", "n_top_genes": n_hvg},
            },
        )

        # 建立 /X 与 /layers/counts_lengthnorm 可扩展 CSR 组
        x_grp = dst_f.create_group("X")
        layers_grp = dst_f.create_group("layers")
        layers_grp.attrs["encoding-type"] = "dict"
        layers_grp.attrs["encoding-version"] = "0.1.0"
        c_grp = layers_grp.create_group("counts_lengthnorm")
        for g in (x_grp, c_grp):
            g.attrs["encoding-type"] = "csr_matrix"
            g.attrs["encoding-version"] = "0.1.0"
            g.attrs["shape"] = np.array([n_out_cells, n_hvg], dtype=np.int64)
            g.create_dataset("indices", shape=(0,), maxshape=(None,), dtype=np.int32, chunks=(1_048_576,), compression="lzf")
            g.create_dataset("data", shape=(0,), maxshape=(None,), dtype=np.float32, chunks=(1_048_576,), compression="lzf")

        x_indptr_full = [np.zeros(n_out_cells + 1, dtype=np.int64)]
        c_indptr_full = [np.zeros(n_out_cells + 1, dtype=np.int64)]

        src_node = src_f[counts_key]
        src_indptr = src_node["indptr"][:]
        src_indices_ds = src_node["indices"]
        src_data_ds = src_node["data"]
        n_genes_total = int(src_node.attrs["shape"][1])

        row_offset_x = 0
        nnz_offset_x = 0
        row_offset_c = 0
        nnz_offset_c = 0
        out_cursor = 0

        if logger:
            logger.info("正在流式构造 3,000-HVG 紧凑 .h5ad (%d × %d) -> %s", n_out_cells, n_hvg, out_path)

        for start in tqdm(range(0, n_total_cells, chunk_size), desc="Writing HVG3000 .h5ad", unit="chunk"):
            end = min(start + chunk_size, n_total_cells)
            act_chunk = active_all[start:end]
            if not act_chunk.any():
                continue

            ptr_s, ptr_e = int(src_indptr[start]), int(src_indptr[end])
            n_chunk = end - start
            c_indptr = src_indptr[start : end + 1] - ptr_s
            c_indices = np.asarray(src_indices_ds[ptr_s:ptr_e], dtype=np.int32)
            c_data = np.asarray(src_data_ds[ptr_s:ptr_e], dtype=np.float32)

            chunk_csr = sp.csr_matrix((c_data, c_indices, c_indptr), shape=(n_chunk, n_genes_total), copy=False)
            act_rows = np.flatnonzero(act_chunk)
            sub_hvg = chunk_csr[act_rows][:, sorted_hvg_idx].tocsr()
            sub_hvg.eliminate_zeros()
            sub_hvg.sort_indices()

            n_sub = sub_hvg.shape[0]
            sub_tot = np.asarray(total_counts_all_genes[start:end][act_rows], dtype=np.float64)
            scale_vec = np.where(sub_tot > 0, target_sum / np.where(sub_tot > 0, sub_tot, 1.0), 0.0)
            row_lens_hvg = np.diff(sub_hvg.indptr)
            scale_nz = np.repeat(scale_vec, row_lens_hvg)
            lognorm_data = np.log1p(sub_hvg.data.astype(np.float64) * scale_nz).astype(np.float32)
            counts_data = sub_hvg.data.astype(np.float32, copy=False)
            hvg_ind_i32 = sub_hvg.indices.astype(np.int32, copy=False)

            # 更新每数据集 HVG 检出覆盖率
            pos_hvg = counts_data > 0
            if pos_hvg.any():
                ds_sub = ds_codes_out[out_cursor : out_cursor + n_sub]
                ds_nz = np.repeat(ds_sub, row_lens_hvg)
                detected_hvg[ds_nz[pos_hvg], hvg_ind_i32[pos_hvg]] = True
                del ds_nz
            out_cursor += n_sub

            row_offset_x, nnz_offset_x = _append_csr_chunk_to_h5(
                x_grp, x_indptr_full, row_offset_x, nnz_offset_x, hvg_ind_i32, lognorm_data, sub_hvg.indptr
            )
            row_offset_c, nnz_offset_c = _append_csr_chunk_to_h5(
                c_grp, c_indptr_full, row_offset_c, nnz_offset_c, hvg_ind_i32, counts_data, sub_hvg.indptr
            )

            del c_indptr, c_indices, c_data, chunk_csr, sub_hvg, lognorm_data, counts_data, scale_nz

        # 统一 CSR indptr 与 indices 的整数位宽：当 nnz 与形状维度均在 int32 范围内时写入 int32，
        # 避免后续 sklearn Cython 例程 (如 csr_mean_variance_axis0) 因 indptr(int64) 与 indices(int32)
        # 类型不一致触发 ValueError: Buffer dtype mismatch，同时可为 177 万细胞矩阵节省一半 indptr 内存。
        i32_max = int(np.iinfo(np.int32).max)
        x_indptr_dtype = np.int32 if (nnz_offset_x < i32_max and max(n_out_cells, n_hvg) < i32_max) else np.int64
        c_indptr_dtype = np.int32 if (nnz_offset_c < i32_max and max(n_out_cells, n_hvg) < i32_max) else np.int64
        x_grp.create_dataset("indptr", data=x_indptr_full[0].astype(x_indptr_dtype, copy=False), dtype=x_indptr_dtype)
        c_grp.create_dataset("indptr", data=c_indptr_full[0].astype(c_indptr_dtype, copy=False), dtype=c_indptr_dtype)

        # 抽样核验重新计算的 log1p(CPM) 与原始存储 /X 是否精确一致
        lognorm_check: dict[str, Any] = {"verified": False}
        if lognorm_key and lognorm_key != counts_key and lognorm_key in src_f and n_total_cells > 0:
            x_src = src_f[lognorm_key]
            if isinstance(x_src, h5py.Group) and "indptr" in x_src:
                sample_n = min(verify_sample_cells, n_total_cells)
                sample_rows = np.linspace(0, n_total_cells - 1, sample_n, dtype=np.int64)
                x_src_indptr = x_src["indptr"]
                x_src_indices = x_src["indices"]
                x_src_data = x_src["data"]
                c_src_indptr = src_node["indptr"]

                col_lookup = np.full(n_genes_total, -1, dtype=np.int32)
                col_lookup[sorted_hvg_idx] = np.arange(n_hvg, dtype=np.int32)

                max_diff = 0.0
                abs_diffs: list[float] = []
                for r in sample_rows:
                    cs, ce = int(c_src_indptr[r]), int(c_src_indptr[r + 1])
                    xs, xe = int(x_src_indptr[r]), int(x_src_indptr[r + 1])
                    c_cols = np.asarray(src_indices_ds[cs:ce], dtype=np.int32)
                    c_vals = np.asarray(src_data_ds[cs:ce], dtype=np.float64)
                    x_cols = np.asarray(x_src_indices[xs:xe], dtype=np.int32)
                    x_vals = np.asarray(x_src_data[xs:xe], dtype=np.float64)

                    vec_recomp = np.zeros(n_hvg, dtype=np.float64)
                    tot_r = float(total_counts_all_genes[r])
                    if tot_r > 0:
                        mapped_c = col_lookup[c_cols]
                        keep_c = mapped_c >= 0
                        if keep_c.any():
                            vec_recomp[mapped_c[keep_c]] = np.log1p(c_vals[keep_c] / tot_r * target_sum)

                    vec_stored = np.zeros(n_hvg, dtype=np.float64)
                    mapped_x = col_lookup[x_cols]
                    keep_x = mapped_x >= 0
                    if keep_x.any():
                        vec_stored[mapped_x[keep_x]] = x_vals[keep_x]

                    d = np.abs(vec_recomp - vec_stored)
                    max_diff = max(max_diff, float(np.max(d)))
                    abs_diffs.append(float(np.mean(d)))

                lognorm_check = {
                    "verified": True,
                    "sample_cells": int(sample_n),
                    "max_abs_diff": max_diff,
                    "mean_abs_diff": float(np.mean(abs_diffs)),
                }

    ds_hvg_counts = detected_hvg.sum(axis=1)
    ds_hvg_cov_df = pd.DataFrame(
        {
            "dataset_id": ds_names,
            "n_hvg_reported": ds_hvg_counts.astype(int),
            "n_hvg_total": int(n_hvg),
            "reported_hvg_fraction": ds_hvg_counts.astype(float) / max(int(n_hvg), 1),
        }
    )

    return {
        "hvg_h5ad_path": str(out_path),
        "n_cells": n_out_cells,
        "n_hvgs": n_hvg,
        "nnz_hvg": int(nnz_offset_x),
        "mean_hvg_coverage_per_dataset": float(ds_hvg_cov_df["reported_hvg_fraction"].mean()),
        "dataset_hvg_cov_df": ds_hvg_cov_df,
        "lognorm_verification": lognorm_check,
    }


# ==============================================================================
# 5. 非整合 PCA (50D) -> Cosine 30-NN -> UMAP -> Leiden (res=1 & res=80)
# ==============================================================================


def _update_h5ad_embeddings_and_clusters(
    hvg_h5ad_path: Path,
    X_pca: np.ndarray,
    pca_var_ratio: np.ndarray,
    umap_coords: np.ndarray,
    obs_updates: pd.DataFrame,
) -> None:
    """将 PCA、UMAP 与非整合 Leiden 聚类结果原地写回紧凑 `.h5ad`（不重读或重写表达矩阵）。"""
    with h5py.File(hvg_h5ad_path, "r+") as h5f:
        obs_cur = read_elem(h5f["obs"])
        for col in obs_updates.columns:
            obs_cur[col] = pd.Categorical(obs_updates[col].astype(str).to_numpy())
        if obs_cur.index.name in obs_cur.columns:
            obs_cur.index.name = None
        del h5f["obs"]
        write_elem(h5f, "obs", obs_cur)

        if "obsm" in h5f:
            obsm_grp = h5f["obsm"]
        else:
            obsm_grp = h5f.create_group("obsm")
            obsm_grp.attrs["encoding-type"] = "dict"
            obsm_grp.attrs["encoding-version"] = "0.1.0"
        for key, arr in [("X_pca", X_pca), ("X_umap_unintegrated", umap_coords)]:
            if key in obsm_grp:
                del obsm_grp[key]
            write_elem(obsm_grp, key, arr.astype(np.float32))

        uns_cur = read_elem(h5f["uns"]) if "uns" in h5f else {}
        uns_cur["pca"] = {"variance_ratio": pca_var_ratio.astype(np.float64)}
        if "uns" in h5f:
            del h5f["uns"]
        write_elem(h5f, "uns", uns_cur)


def run_pca_knn_umap_leiden(
    hvg_h5ad_path: Path | str,
    config: dict[str, Any],
    paths: dict[str, Path],
    backend: str = "auto",
    skip_leiden80: bool = False,
    logger: logging.Logger | None = None,
) -> dict[str, Any]:
    """
    对应 Methods Section 2 下半部分：
    - 基于 3,000 HVGs 计算 50 维稀疏 PCA；
    - 释放表达矩阵后，在 50 维 PCA 空间构建 30-NN 图 (`metric='cosine'`)；
    - 计算非整合 UMAP，以及粗粒度 (`resolution=1`) 与细粒度 (`resolution=80`) Leiden 聚类。
    """
    h5_path = Path(hvg_h5ad_path)
    if not h5_path.exists():
        raise FileNotFoundError(f"找不到 Step 2 中间 HVG 文件: {h5_path}，请先运行 `--mode qc_and_hvg`。")

    emb_cfg = config.get("embedding", {})
    cols = config.get("columns", {})
    n_pcs = int(emb_cfg.get("n_pcs", 50))
    pca_solver = str(emb_cfg.get("pca_svd_solver", "arpack"))
    n_neighbors = int(emb_cfg.get("n_neighbors", 30))
    metric = str(emb_cfg.get("neighbors_metric", "cosine"))
    res_coarse = float(emb_cfg.get("leiden_coarse_resolution", 1.0))
    res_fine = float(emb_cfg.get("leiden_fine_resolution", 80.0))
    leiden_flavor = str(emb_cfg.get("leiden_flavor", "igraph"))
    leiden_iters = int(emb_cfg.get("leiden_n_iterations", 2))
    seed = int(emb_cfg.get("random_seed", 42))

    # 1) 仅读取 /X, /obs, /var（绕开 /layers/counts_lengthnorm 节省内存）
    if logger:
        logger.info("正在加载紧凑 3,000-HVG 归一化矩阵用于稀疏 PCA: %s", h5_path)
    with h5py.File(h5_path, "r") as h5f:
        X_csr = read_elem(h5f["X"])
        obs = read_elem(h5f["obs"])
        var = read_elem(h5f["var"])

    # 防御性校验：确保读入的 CSR 矩阵 indices 与 indptr 具有一致的整数 dtype（如同为 int32 或同为 int64），
    # 防止旧版 h5ad 文件或跨版本 scipy 索引位宽不一致导致 sc.tl.pca -> sklearn csr_mean_variance_axis0 报错。
    if sp.issparse(X_csr):
        X_csr = X_csr.tocsr()
        i32_max = int(np.iinfo(np.int32).max)
        target_idx_dtype = np.int32 if (X_csr.nnz < i32_max and max(X_csr.shape) < i32_max) else np.int64
        if X_csr.indices.dtype != target_idx_dtype:
            X_csr.indices = X_csr.indices.astype(target_idx_dtype, copy=False)
        if X_csr.indptr.dtype != target_idx_dtype:
            X_csr.indptr = X_csr.indptr.astype(target_idx_dtype, copy=False)

    n_obs = len(obs)
    adata_pca = ad.AnnData(
        X=X_csr,
        obs=pd.DataFrame(index=obs.index),
        var=pd.DataFrame(index=var.index),
    )
    n_pcs_eff = min(n_pcs, adata_pca.n_obs - 1, adata_pca.n_vars - 1)
    if logger:
        logger.info("正在计算 %d 维稀疏 PCA (svd_solver=%s)...", n_pcs_eff, pca_solver)
    sc.tl.pca(adata_pca, n_comps=n_pcs_eff, svd_solver=pca_solver, zero_center=True, random_state=seed)
    X_pca = np.ascontiguousarray(adata_pca.obsm["X_pca"], dtype=np.float32)
    pca_var_ratio = np.asarray(adata_pca.uns["pca"]["variance_ratio"], dtype=np.float64)

    pca_df = pd.DataFrame(
        {
            "PC": np.arange(1, len(pca_var_ratio) + 1),
            "variance_ratio": pca_var_ratio,
            "cumulative_variance_ratio": np.cumsum(pca_var_ratio),
        }
    )
    pca_df.to_csv(paths["results_dir"] / "pca_variance_ratio.csv", index=False, encoding="utf-8")
    np.save(paths["interim_dir"] / "X_pca_unintegrated.npy", X_pca)

    # 立即释放表达矩阵，后续邻接图、UMAP、Leiden 仅需 ~350 MB 的 X_pca
    del adata_pca, X_csr
    gc.collect()

    # 2) 构建极轻量化图计算 AnnData
    dummy_x = sp.csr_matrix((n_obs, 1), dtype=np.float32)
    adata_emb = ad.AnnData(X=dummy_x, obs=pd.DataFrame(index=obs.index))
    adata_emb.obsm["X_pca"] = X_pca

    used_backend = "cpu_scanpy"
    if backend in {"auto", "rapids"}:
        try:
            import cupy as cp
            import rapids_singlecell as rsc

            if cp.cuda.runtime.getDeviceCount() > 0:
                if logger:
                    logger.info("检测到可用 CUDA GPU 与 `rapids_singlecell`，尝试使用 GPU 加速 kNN / UMAP / Leiden...")
                rsc.pp.neighbors(adata_emb, n_neighbors=n_neighbors, metric=metric, use_rep="X_pca", random_state=seed)
                rsc.tl.umap(adata_emb, random_state=seed)
                rsc.tl.leiden(adata_emb, resolution=res_coarse, key_added="leiden_unintegrated_res1", random_state=seed)
                if not skip_leiden80:
                    rsc.tl.leiden(adata_emb, resolution=res_fine, key_added="leiden_unintegrated_res80", random_state=seed)
                used_backend = "rapids_gpu"
        except Exception as exc:
            if backend == "rapids":
                raise RuntimeError(f"强制指定 `--backend rapids` 但初始化/执行失败: {exc}") from exc
            if logger:
                logger.info("未启用 RAPIDS GPU 加速 (%s)，自动使用 CPU Scanpy (PyNNDescent + igraph)。", exc)

    if used_backend == "cpu_scanpy":
        if logger:
            logger.info("Step 2.5: 计算 %d-NN 图 (metric=%s, use_rep='X_pca')...", n_neighbors, metric)
        sc.pp.neighbors(
            adata_emb,
            n_neighbors=n_neighbors,
            n_pcs=n_pcs_eff,
            use_rep="X_pca",
            metric=metric,
            random_state=seed,
        )
        if logger:
            logger.info("Step 2.6: 计算非整合 UMAP 嵌入...")
        sc.tl.umap(adata_emb, random_state=seed)

        if logger:
            logger.info("Step 2.7: 运行粗粒度 Leiden 聚类 (resolution=%.1f, flavor=%s)...", res_coarse, leiden_flavor)
        leiden_kwargs: dict[str, Any] = {"random_state": seed}
        if leiden_flavor == "igraph":
            leiden_kwargs.update({"flavor": "igraph", "n_iterations": leiden_iters, "directed": False})
        sc.tl.leiden(
            adata_emb,
            resolution=res_coarse,
            key_added="leiden_unintegrated_res1",
            **leiden_kwargs,
        )

        if not skip_leiden80:
            if logger:
                logger.info("Step 2.8: 运行细粒度 Leiden 聚类 (resolution=%.1f, flavor=%s)...", res_fine, leiden_flavor)
            sc.tl.leiden(
                adata_emb,
                resolution=res_fine,
                key_added="leiden_unintegrated_res80",
                **leiden_kwargs,
            )

    umap_coords = np.ascontiguousarray(adata_emb.obsm["X_umap"], dtype=np.float32)
    obs_updates = pd.DataFrame(
        {"leiden_unintegrated_res1": adata_emb.obs["leiden_unintegrated_res1"].astype(str).to_numpy()},
        index=obs.index,
    )
    if "leiden_unintegrated_res80" in adata_emb.obs.columns:
        obs_updates["leiden_unintegrated_res80"] = adata_emb.obs["leiden_unintegrated_res80"].astype(str).to_numpy()

    # 保存独立的嵌入与聚类 Parquet 文件（供 Step 3 / Step 4 快速读取）
    emb_out = pd.DataFrame(
        {
            "cell_barcode": obs.index.astype(str),
            "UMAP1": umap_coords[:, 0],
            "UMAP2": umap_coords[:, 1],
            "leiden_unintegrated_res1": obs_updates["leiden_unintegrated_res1"].to_numpy(),
        }
    )
    if "leiden_unintegrated_res80" in obs_updates.columns:
        emb_out["leiden_unintegrated_res80"] = obs_updates["leiden_unintegrated_res80"].to_numpy()
    emb_out.to_parquet(paths["interim_dir"] / "step02_unintegrated_embeddings.parquet", index=False)

    # 同步写回 hnoca_step02_hvg3000.h5ad
    _update_h5ad_embeddings_and_clusters(
        hvg_h5ad_path=h5_path,
        X_pca=X_pca,
        pca_var_ratio=pca_var_ratio,
        umap_coords=umap_coords,
        obs_updates=obs_updates,
    )

    # 绘制 Extended Data Fig. 1a（非整合基线 UMAP 四联图）
    obs_for_plot = obs.copy()
    obs_for_plot["leiden_unintegrated_res1"] = obs_updates["leiden_unintegrated_res1"].to_numpy()
    panel_specs = [
        (cols.get("annot_level_2", "annot_level_2"), "Cell Type (annot_level_2)"),
        (cols.get("publication", "publication"), "Publication (Batch Effect)"),
        (cols.get("assay", "assay_sc"), "scRNA-seq Method"),
        ("leiden_unintegrated_res1", f"Leiden Clusters (res = {res_coarse:g})"),
    ]
    umap_figs = plot_step02_unintegrated_umap(
        umap_coords=umap_coords,
        obs_plot=obs_for_plot,
        panel_specs=panel_specs,
        out_prefix=paths["figures_dir"] / "unintegrated_umap_extfig1a",
        random_seed=seed,
        logger=logger,
    )

    n_res1 = int(obs_updates["leiden_unintegrated_res1"].nunique())
    n_res80 = (
        int(obs_updates["leiden_unintegrated_res80"].nunique())
        if "leiden_unintegrated_res80" in obs_updates.columns
        else None
    )

    return {
        "backend": used_backend,
        "n_obs": int(n_obs),
        "n_pcs": int(n_pcs_eff),
        "pca_cumulative_variance_ratio": float(np.sum(pca_var_ratio)),
        "pca_var_ratio": pca_var_ratio.tolist(),
        "n_neighbors": int(n_neighbors),
        "metric": metric,
        "n_clusters_res1": n_res1,
        "n_clusters_res80": n_res80,
        "figures": [str(p) for p in umap_figs],
    }


# ==============================================================================
# 6. Step 2 端到端主控函数与报告生成
# ==============================================================================


def _format_step02_markdown(report: dict[str, Any]) -> str:
    """生成 Step 2 预处理、高变基因与非整合基线报告 Markdown。"""
    qc_s = report.get("qc_stats", {})
    hvg_s = report.get("hvg_stats", {})
    ext_s = report.get("extraction_summary", {})
    emb_s = report.get("embedding_summary", {})
    log_v = ext_s.get("lognorm_verification", {})

    lines = [
        "# Step 2 复现报告：HNOCA 单细胞转录组预处理与非整合基线",
        "",
        f"> **对应论文小节**: {report.get('methods_section', 'Preprocessing of the HNOCA scRNA-seq data')}",
        f"> **输入数据文件**: `{report.get('input_h5ad')}`",
        "",
        "---",
        "",
        "## 1. 复现参数与论文 Methods Section 2 逐项核对",
        "",
        "| 处理步骤 | 论文原文要求 | 本地实测 / 输出结果 |",
        "| :--- | :--- | :--- |",
        f"| **质量控制模式** | min_genes≥200, |z|≤1.96, 10x v3 双峰谷底 | {'主动硬过滤' if qc_s.get('apply_secondary_qc_filter') else '审计模式（保留公开已清洗 1,770,578 细胞）'} |",
        f"| **Smart-seq2 长度归一化** | 除以最大基因长度 × 全基因中位长度 | 输入层 `{report.get('counts_layer')}` 已长度归一化，且模块内保留独立实现并通过自测 |",
        f"| **CPM + log1p 归一化** | 缩放至 1,000,000 后取 `ln(x + 1)` | 抽样核验 max_abs_diff = `{log_v.get('max_abs_diff', 'N/A')}` |",
        f"| **批次感知 HVG (`seurat_v3`)** | `batch_key='bio_sample'`, Top 3,000 | 选中 **{hvg_s.get('n_hvg_selected', 'N/A')}** 基因；与图谱存储 HVG 重合 **{hvg_s.get('overlap_with_stored_pct', 'N/A')}%** |",
        f"| **单数据集平均 HVG 检出率** | 原文基准 **72%** | 实测均值 **{ext_s.get('mean_hvg_coverage_per_dataset', 0) * 100:.2f}%** |",
        f"| **稀疏 PCA & kNN 图** | 50 PCs, k=30 (`metric='cosine'`) | 计算后端 `{emb_s.get('backend', 'N/A')}`, PC1–{emb_s.get('n_pcs', 50)} 累计解释方差 **{emb_s.get('pca_cumulative_variance_ratio', 0) * 100:.2f}%** |",
        f"| **非整合 Leiden 聚类** | 粗粒度 `res=1` 与 细粒度 `res=80` | `res=1`: **{emb_s.get('n_clusters_res1', 'N/A')}** 个簇；`res=80`: **{emb_s.get('n_clusters_res80', 'Skipped')}** 个簇 |",
        "",
        "---",
        "",
        "## 2. 质控规则逐条审计统计",
        "",
        "| 规则 | 超过阈值/未达标细胞数 | 占比 (%) |",
        "| :--- |---:|---:|",
    ]
    for row in report.get("qc_rules_table", []):
        lines.append(f"| `{row['rule']}` | {row['failed_cells']:,} | {row['failed_pct']:.4f}% |")

    lines.extend(
        [
            "",
            "---",
            "",
            "## 3. 本步骤核心输出文件清单",
            "",
            f"- 紧凑 3,000-HVG 预处理数据集: `{ext_s.get('hvg_h5ad_path', 'N/A')}`",
            "- 全细胞非整合 PCA / UMAP / Leiden 聚类表: `data/interim/step02_preprocessing/step02_unintegrated_embeddings.parquet`",
            "- 3,000 高变基因统计与排序表: `results/step02_preprocessing/hvg_seurat_v3.csv`",
            "- 10x 3' v3 双峰检测明细表: `results/step02_preprocessing/v3_bimodal_diagnostics.csv`",
            "- 图件：`results/step02_preprocessing/figures/` 下的 `step02_qc_diagnostics.{png,pdf}`、`step02_hvg_and_pca.{png,pdf}`、`unintegrated_umap_extfig1a.{png,pdf}`",
            "",
        ]
    )
    return "\n".join(lines)


def run_step02_qc_and_hvg(
    h5ad_path: Path | str,
    config: dict[str, Any],
    paths: dict[str, Path],
    apply_qc_filter: bool | None = None,
    chunk_size_override: int | None = None,
    logger: logging.Logger | None = None,
) -> dict[str, Any]:
    """
    执行 Step 2 前半部分（流式 QC 审计/过滤 + 双遍 Seurat v3 HVG + 紧凑 3,000-HVG .h5ad 构建）。
    """
    src_path = Path(h5ad_path)
    if not src_path.exists():
        raise FileNotFoundError(f"找不到输入 .h5ad 文件: {src_path}")

    cols = config.get("columns", {})
    qc_cfg = config.get("qc", {})
    hvg_cfg = config.get("hvg", {})
    norm_cfg = config.get("normalization", {})
    chunk_size = int(chunk_size_override or config.get("streaming", {}).get("chunk_size", 25000))

    if apply_qc_filter is not None:
        qc_cfg = {**qc_cfg, "apply_secondary_qc_filter": bool(apply_qc_filter)}
        config = {**config, "qc": qc_cfg}

    structure = inspect_h5ad_structure(src_path)
    counts_key = str(qc_cfg.get("counts_layer", "layers/counts_lengthnorm"))
    if counts_key not in structure.get("matrices", {}):
        counts_key = "X"
    lognorm_key = str(qc_cfg.get("lognorm_matrix", "X"))

    obs, var = _read_h5ad_obs_var(src_path)

    # 构建线粒体基因布尔掩码
    mt_col = cols.get("var_mt", "mt")
    if mt_col in var.columns:
        mt_mask = var[mt_col].astype(bool).to_numpy()
    elif "gene_symbol" in var.columns:
        mt_mask = var["gene_symbol"].astype(str).str.upper().str.startswith("MT-").to_numpy()
    else:
        mt_mask = var.index.astype(str).str.upper().str.startswith("MT-").to_numpy()

    # 构建生物样本批次编码 (`bio_sample`)
    batch_col = hvg_cfg.get("batch_key", "bio_sample")
    if batch_col not in obs.columns:
        batch_col = cols.get("batch", "batch")
    batch_series = obs[batch_col].astype("string").fillna("unknown")
    batch_cat = pd.Categorical(batch_series)
    batch_names = [str(x) for x in batch_cat.categories]
    batch_codes = np.asarray(batch_cat.codes, dtype=np.int32)

    # Pass 1: 统计全细胞 QC 指标并累积每批次基因矩
    pass1 = compute_qc_and_batch_moments_streaming(
        h5ad_path=src_path,
        counts_key=counts_key,
        mt_mask=mt_mask,
        batch_codes=batch_codes,
        n_batches=len(batch_names),
        row_active_mask=None,
        chunk_size=chunk_size,
        logger=logger,
    )
    qc_df = pass1["qc_df"]

    keep_mask, rule_summary_df, v3_bimodal_df, qc_stats, sample_v3_arrays = evaluate_qc_filtering_rules(
        obs=obs,
        qc_df=qc_df,
        config=config,
        logger=logger,
    )
    rule_summary_df.to_csv(paths["results_dir"] / "qc_rules_audit.csv", index=False, encoding="utf-8")
    v3_bimodal_df.to_csv(paths["results_dir"] / "v3_bimodal_diagnostics.csv", index=False, encoding="utf-8")

    # 保存 QC 诊断图
    plot_step02_qc_diagnostics(
        qc_df=qc_df,
        v3_bimodal_df=v3_bimodal_df,
        sample_v3_arrays=sample_v3_arrays,
        qc_stats=qc_stats,
        out_prefix=paths["figures_dir"] / "step02_qc_diagnostics",
        logger=logger,
    )

    apply_filter = bool(qc_cfg.get("apply_secondary_qc_filter", False))
    active_mask = keep_mask if apply_filter else np.ones(len(obs), dtype=bool)

    # 若启用了主动硬剔除且确实剔除了细胞，则用 active_mask 重新积累纯净批次矩；否则直接复用 Pass 1 矩（省去一次全盘扫描）
    if apply_filter and not active_mask.all():
        if logger:
            logger.info("已启用主动 QC 过滤（保留 %d/%d 细胞），使用过滤后子集重新计算批次矩...", int(active_mask.sum()), len(obs))
        pass1_filt = compute_qc_and_batch_moments_streaming(
            h5ad_path=src_path,
            counts_key=counts_key,
            mt_mask=mt_mask,
            batch_codes=batch_codes,
            n_batches=len(batch_names),
            row_active_mask=active_mask,
            chunk_size=chunk_size,
            logger=logger,
        )
        batch_sum = pass1_filt["batch_sum"]
        batch_sum2 = pass1_filt["batch_sum2"]
        batch_n_cells = pass1_filt["batch_n_cells"]
    else:
        batch_sum = pass1["batch_sum"]
        batch_sum2 = pass1["batch_sum2"]
        batch_n_cells = pass1["batch_n_cells"]

    # Pass 2: Seurat v3 HVG
    hvg_df, hvg_stats = compute_hvg_seurat_v3_streaming(
        h5ad_path=src_path,
        counts_key=counts_key,
        var=var,
        batch_codes=batch_codes,
        batch_names=batch_names,
        batch_sum=batch_sum,
        batch_sum2=batch_sum2,
        batch_n_cells=batch_n_cells,
        row_active_mask=active_mask,
        n_top_genes=int(hvg_cfg.get("n_top_genes", 3000)),
        flavor=str(hvg_cfg.get("flavor", "seurat_v3")),
        span=float(hvg_cfg.get("loess_span", 0.3)),
        chunk_size=chunk_size,
        logger=logger,
    )
    hvg_df.to_csv(paths["results_dir"] / "hvg_seurat_v3.csv", index=False, encoding="utf-8")

    # Pass 3: 提取 3,000 HVG 并计算 log1p(CPM) 写入紧凑 .h5ad
    hvg_indices = hvg_df.loc[hvg_df["highly_variable"], "gene_index"].to_numpy(dtype=np.int32)
    ds_col = cols.get("dataset_id", "id")
    dataset_labels = obs[ds_col].to_numpy() if ds_col in obs.columns else np.full(len(obs), "Dataset_0")

    obs_enriched = obs.copy()
    obs_enriched["step02_n_genes_by_counts"] = qc_df["n_genes_by_counts"].to_numpy()
    obs_enriched["step02_total_counts"] = qc_df["total_counts"].to_numpy()
    obs_enriched["step02_pct_counts_mt"] = qc_df["pct_counts_mt"].to_numpy()

    var_enriched = var.copy()
    var_enriched["step02_highly_variable"] = hvg_df["highly_variable"].to_numpy()
    var_enriched["step02_variances_norm"] = hvg_df["variances_norm"].to_numpy()
    var_enriched["step02_highly_variable_nbatches"] = hvg_df["highly_variable_nbatches"].to_numpy()

    hvg_out_path = paths.get("hvg_output_h5ad") or (paths["interim_dir"] / "hnoca_step02_hvg3000.h5ad")
    ext_summary = extract_hvg_and_lognorm_streaming(
        h5ad_path=src_path,
        counts_key=counts_key,
        lognorm_key=lognorm_key,
        obs=obs_enriched,
        var=var_enriched,
        hvg_indices=hvg_indices,
        total_counts_all_genes=qc_df["total_counts"].to_numpy(dtype=np.float64),
        keep_mask=active_mask,
        dataset_labels=dataset_labels,
        output_h5ad_path=hvg_out_path,
        target_sum=float(norm_cfg.get("target_sum", 1_000_000.0)),
        chunk_size=chunk_size,
        verify_sample_cells=int(norm_cfg.get("verify_sample_cells", 5000)),
        logger=logger,
    )
    ds_hvg_cov_df = ext_summary.pop("dataset_hvg_cov_df")
    ds_hvg_cov_df.to_csv(paths["results_dir"] / "dataset_hvg_coverage.csv", index=False, encoding="utf-8")

    stage1_meta = {
        "methods_section": config.get("project", {}).get("methods_section"),
        "input_h5ad": str(src_path),
        "counts_layer": counts_key,
        "qc_stats": qc_stats,
        "qc_rules_table": rule_summary_df.to_dict(orient="records"),
        "hvg_stats": hvg_stats,
        "extraction_summary": ext_summary,
    }
    save_json(stage1_meta, paths["interim_dir"] / "step02_qc_hvg_metadata.json")
    return stage1_meta


def finalize_step02_report_and_plots(
    stage1_meta: dict[str, Any],
    embedding_summary: dict[str, Any],
    config: dict[str, Any],
    paths: dict[str, Path],
    logger: logging.Logger | None = None,
) -> dict[str, Any]:
    """汇总 Step 2 全阶段统计，绘制 HVG+PCA 诊断图并生成最终 Markdown/JSON 报告。"""
    hvg_df = pd.read_csv(paths["results_dir"] / "hvg_seurat_v3.csv")
    ds_hvg_cov_df = pd.read_csv(paths["results_dir"] / "dataset_hvg_coverage.csv")
    pca_var_ratio = np.asarray(embedding_summary.get("pca_var_ratio", []), dtype=np.float64)

    plot_step02_hvg_and_pca(
        hvg_df=hvg_df,
        dataset_hvg_cov_df=ds_hvg_cov_df,
        pca_var_ratio=pca_var_ratio,
        hvg_stats=stage1_meta.get("hvg_stats", {}),
        out_prefix=paths["figures_dir"] / "step02_hvg_and_pca",
        paper_hvg_cov=float(config.get("hvg", {}).get("paper_mean_hvg_coverage", 0.72)),
        logger=logger,
    )

    emb_clean = {k: v for k, v in embedding_summary.items() if k != "pca_var_ratio"}
    full_report = {
        **stage1_meta,
        "embedding_summary": emb_clean,
    }
    save_json(full_report, paths["results_dir"] / "step02_preprocessing_report.json")
    md_text = _format_step02_markdown(full_report)
    save_markdown(md_text, paths["results_dir"] / "step02_preprocessing_report.md")
    if logger:
        logger.info("Step 2 报告已输出: %s", paths["results_dir"] / "step02_preprocessing_report.md")
    return full_report
