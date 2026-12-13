"""
Step 2 可视化模块 (`plotting_step02.py`)
=======================================

对应论文 He et al. (Nature, 2024) Methods Section 2:
"Preprocessing of the HNOCA scRNA-seq data"

提供三组核心可视化（均导出 300 DPI `.png` 与矢量 `.pdf`）：
1. `plot_step02_qc_diagnostics`:
   展示全图谱基因检出数与线粒体比例分布、`min_genes=200` 与 `±1.96 SD` 阈值，
   以及 `10x 3' v3` 数据集双峰检测（GMM BIC 与谷底阈值）诊断结果。
2. `plot_step02_hvg_and_pca`:
   展示批次感知 Seurat v3 3,000 高变基因均值-标准化方差关系（含与图谱存储 HVG 重合度）、
   各数据集 HVG 检出覆盖率（对标论文 72% 均值基准）及 50 维 PCA 方差解释碎石图。
3. `plot_step02_unintegrated_umap`:
   复现原文 **Extended Data Fig. 1a** 中的非整合 PCA 基线 UMAP（分别按细胞类型、
   文献来源/批次、测序技术与粗粒度 Leiden res=1 聚类着色），直观呈现数据整合前的批次效应。
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import matplotlib

# 强制使用无窗口 Agg 后端，确保在 WSL / Ubuntu 无头终端稳定出图
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import seaborn as sns


def _configure_plot_style() -> None:
    """设置科研级绘图风格，优先使用 Linux / Ubuntu 常见字体。"""
    sns.set_style("whitegrid")
    plt.rcParams.update(
        {
            "font.sans-serif": [
                "DejaVu Sans",
                "Liberation Sans",
                "Noto Sans CJK SC",
                "WenQuanYi Micro Hei",
                "Arial",
                "sans-serif",
            ],
            "axes.unicode_minus": False,
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def _save_fig_pair(fig: plt.Figure, out_prefix: Path) -> list[Path]:
    """将 Figure 同时保存为 PNG (300 DPI) 和 PDF 双格式并关闭画布释放内存。"""
    out_prefix = Path(out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    png_path = out_prefix.with_suffix(".png")
    pdf_path = out_prefix.with_suffix(".pdf")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)
    return [png_path, pdf_path]


def _plot_fast_histogram(
    ax: plt.Axes,
    values: np.ndarray,
    bins: int = 80,
    clip_upper_quantile: float | None = None,
    color: str = "#4C78A8",
) -> tuple[float, float]:
    """利用 NumPy 预先统计直方图再调用 `ax.stairs`，百万细胞级别仅需几十毫秒。"""
    arr = np.asarray(values, dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return 0.0, 1.0
    hi = float(np.quantile(arr, clip_upper_quantile)) if clip_upper_quantile is not None else float(arr.max())
    lo = float(arr.min())
    if hi <= lo:
        hi = lo + 1.0
    clipped = np.clip(arr, lo, hi)
    counts, edges = np.histogram(clipped, bins=bins)
    ax.stairs(counts, edges, fill=True, color=color, alpha=0.78, edgecolor="white", linewidth=0.4)
    return lo, hi


def plot_step02_qc_diagnostics(
    qc_df: pd.DataFrame,
    v3_bimodal_df: pd.DataFrame,
    sample_v3_arrays: dict[str, np.ndarray],
    qc_stats: dict[str, Any],
    out_prefix: Path | str,
    logger: logging.Logger | None = None,
) -> list[Path]:
    """
    绘制 Step 2 质量控制四联诊断图：
    (a) 每细胞表达基因数分布与 min_genes=200 / ±1.96 SD 界线；
    (b) 线粒体比例分布与 ±1.96 SD 界线；
    (c) 10x 3' v3 数据集双峰检测 delta-BIC 概览；
    (d) 代表性 10x 3' v3 数据集的基因数直方图与谷底阈值。
    """
    _configure_plot_style()
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.5))
    ax_gene, ax_mt, ax_bic, ax_v3 = axes.ravel()

    # Panel A: n_genes_by_counts
    ng_arr = qc_df["n_genes_by_counts"].to_numpy(dtype=np.float64)
    _plot_fast_histogram(ax_gene, ng_arr, bins=80, clip_upper_quantile=0.998, color="#3B82F6")
    min_g = float(qc_stats.get("min_genes_threshold", 200))
    ng_lo = qc_stats.get("n_genes_z_low")
    ng_hi = qc_stats.get("n_genes_z_high")
    ax_gene.axvline(min_g, color="#111827", linestyle="-", linewidth=1.4, label=f"Min genes = {min_g:.0f}")
    if ng_lo is not None and ng_lo > 0:
        ax_gene.axvline(ng_lo, color="#DC2626", linestyle="--", linewidth=1.2, label=f"z = -1.96 ({ng_lo:.0f})")
    if ng_hi is not None:
        ax_gene.axvline(ng_hi, color="#DC2626", linestyle="--", linewidth=1.2, label=f"z = +1.96 ({ng_hi:.0f})")
    ax_gene.set_xlabel("Expressed genes per cell")
    ax_gene.set_ylabel("Number of cells")
    ax_gene.set_title("(a) Expressed Genes Distribution & Outlier Bounds", fontweight="bold")
    ax_gene.legend(fontsize=8.5, frameon=True)

    # Panel B: pct_counts_mt
    mt_arr = qc_df["pct_counts_mt"].to_numpy(dtype=np.float64)
    _plot_fast_histogram(ax_mt, mt_arr, bins=80, clip_upper_quantile=0.995, color="#F59E0B")
    mt_hi = qc_stats.get("pct_mt_z_high")
    mt_lo = qc_stats.get("pct_mt_z_low")
    if mt_lo is not None and mt_lo > 0:
        ax_mt.axvline(mt_lo, color="#DC2626", linestyle="--", linewidth=1.2, label=f"z = -1.96 ({mt_lo:.2f}%)")
    if mt_hi is not None:
        ax_mt.axvline(mt_hi, color="#DC2626", linestyle="--", linewidth=1.3, label=f"z = +1.96 ({mt_hi:.2f}%)")
    ax_mt.set_xlabel("Mitochondrial count percentage (%)")
    ax_mt.set_ylabel("Number of cells")
    ax_mt.set_title("(b) Mitochondrial Content & Z-score Cutoff", fontweight="bold")
    ax_mt.legend(fontsize=8.5, frameon=True)

    # Panel C: 10x 3' v3 bimodal scan summary
    if not v3_bimodal_df.empty and "delta_bic" in v3_bimodal_df.columns:
        v3_sorted = v3_bimodal_df.sort_values("delta_bic", ascending=True).tail(25)
        y_pos = np.arange(len(v3_sorted))
        bar_cols = ["#DC2626" if bool(b) else "#64748B" for b in v3_sorted["is_bimodal"]]
        ax_bic.barh(y_pos, v3_sorted["delta_bic"], color=bar_cols, alpha=0.85, height=0.72)
        labels = [str(x)[-28:] for x in v3_sorted["dataset_id"]]
        ax_bic.set_yticks(y_pos)
        ax_bic.set_yticklabels(labels, fontsize=7)
        ax_bic.set_xlabel("BIC(1-Gaussian) - BIC(2-Gaussian)")
        n_bi = int(v3_bimodal_df["is_bimodal"].sum())
        ax_bic.set_title(f"(c) 10x 3' v3 Bimodal Check ({n_bi}/{len(v3_bimodal_df)} bimodal)", fontweight="bold")
    else:
        ax_bic.text(0.5, 0.5, "No 10x 3' v3 datasets (>500 cells) found", ha="center", va="center", transform=ax_bic.transAxes)
        ax_bic.set_title("(c) 10x 3' v3 Bimodal Check", fontweight="bold")

    # Panel D: Representative 10x 3' v3 dataset histogram
    if sample_v3_arrays and not v3_bimodal_df.empty:
        # 优先选取 delta_bic 最大的双峰数据集，否则选细胞数最多的 v3 数据集
        bi_sub = v3_bimodal_df[v3_bimodal_df["is_bimodal"]]
        if not bi_sub.empty:
            rep_row = bi_sub.sort_values("delta_bic", ascending=False).iloc[0]
        else:
            rep_row = v3_bimodal_df.sort_values("n_cells_checked", ascending=False).iloc[0]
        rep_id = str(rep_row["dataset_id"])
        rep_arr = sample_v3_arrays.get(rep_id)
        if rep_arr is not None and len(rep_arr) > 0:
            _plot_fast_histogram(ax_v3, rep_arr, bins=55, color="#10B981")
            if bool(rep_row["is_bimodal"]) and pd.notna(rep_row.get("valley_threshold")):
                val = float(rep_row["valley_threshold"])
                ax_v3.axvline(val, color="#DC2626", linestyle="--", linewidth=1.6, label=f"Valley = {val:.0f}")
                ax_v3.legend(fontsize=8.5, frameon=True)
            short_id = rep_id if len(rep_id) <= 38 else ("..." + rep_id[-35:])
            ax_v3.set_title(f"(d) Rep. 10x 3' v3 Dataset: {short_id}", fontweight="bold", fontsize=10)
            ax_v3.set_xlabel("Expressed genes per cell")
            ax_v3.set_ylabel("Number of cells")
        else:
            ax_v3.text(0.5, 0.5, "Representative v3 array empty", ha="center", va="center", transform=ax_v3.transAxes)
    else:
        ax_v3.text(0.5, 0.5, "No 10x 3' v3 dataset histogram available", ha="center", va="center", transform=ax_v3.transAxes)
        ax_v3.set_title("(d) Representative 10x 3' v3 Histogram", fontweight="bold")

    for ax in axes.ravel():
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    mode_tag = "Active Filtering Applied" if qc_stats.get("apply_secondary_qc_filter") else "Audit Mode (No Secondary Removal)"
    fig.suptitle(
        f"Step 2 Quality Control Diagnostics ({mode_tag})",
        fontsize=13,
        fontweight="bold",
        y=0.99,
    )
    plt.tight_layout()
    saved = _save_fig_pair(fig, Path(out_prefix))
    if logger:
        logger.info("已输出 Step 2 QC 诊断图: %s", ", ".join(str(p) for p in saved))
    return saved


def plot_step02_hvg_and_pca(
    hvg_df: pd.DataFrame,
    dataset_hvg_cov_df: pd.DataFrame,
    pca_var_ratio: np.ndarray,
    hvg_stats: dict[str, Any],
    out_prefix: Path | str,
    paper_hvg_cov: float = 0.72,
    logger: logging.Logger | None = None,
) -> list[Path]:
    """
    绘制 Step 2 高变基因 (Seurat v3) 与 PCA 方差解释三联图：
    (a) 基因均值 vs 标准化方差（红色高亮 3,000 HVGs）；
    (b) 各数据集 HVG 检出覆盖率分布 vs 论文 72% 基准；
    (c) 50 维 PCA 单个与累计方差解释率碎石图。
    """
    _configure_plot_style()
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2))
    ax_hvg, ax_cov, ax_pca = axes

    # Panel A: Seurat v3 mean vs normalized variance
    df = hvg_df.copy()
    valid = (df["means"] > 0) & np.isfinite(df["variances_norm"])
    sub = df.loc[valid]
    non_hvg = sub[~sub["highly_variable"]]
    is_hvg = sub[sub["highly_variable"]]

    ax_hvg.scatter(
        np.log10(non_hvg["means"] + 1e-6),
        non_hvg["variances_norm"],
        s=5,
        color="#94A3B8",
        alpha=0.45,
        edgecolors="none",
        rasterized=True,
        label=f"Non-HVG ({len(non_hvg):,})",
    )
    ax_hvg.scatter(
        np.log10(is_hvg["means"] + 1e-6),
        is_hvg["variances_norm"],
        s=8,
        color="#DC2626",
        alpha=0.75,
        edgecolors="none",
        rasterized=True,
        label=f"Top HVGs ({len(is_hvg):,})",
    )
    overlap_pct = hvg_stats.get("overlap_with_stored_pct")
    title_a = "(a) Seurat v3 Batch-aware HVGs"
    if overlap_pct is not None:
        title_a += f"\n(Overlap vs stored HVGs: {overlap_pct:.1f}%)"
    ax_hvg.set_title(title_a, fontweight="bold")
    ax_hvg.set_xlabel("log10(Mean raw counts + 1e-6)")
    ax_hvg.set_ylabel("Mean standardized variance")
    if not sub.empty:
        y_top = max(
            min(float(sub["variances_norm"].quantile(0.999)) * 1.15, float(sub["variances_norm"].max()) * 1.05),
            1.0,
        )
        ax_hvg.set_ylim(bottom=0, top=y_top)
    ax_hvg.legend(fontsize=8.5, frameon=True, loc="upper right")

    # Panel B: Per-dataset HVG coverage vs 72% benchmark
    if not dataset_hvg_cov_df.empty and "reported_hvg_fraction" in dataset_hvg_cov_df.columns:
        cov_vals = dataset_hvg_cov_df["reported_hvg_fraction"].to_numpy(dtype=float) * 100.0
        obs_mean = float(np.mean(cov_vals))
        ax_cov.hist(cov_vals, bins=18, color="#0EA5E9", alpha=0.80, edgecolor="white", linewidth=0.6)
        ax_cov.axvline(paper_hvg_cov * 100.0, color="#DC2626", linestyle="--", linewidth=1.5, label=f"Paper mean ({paper_hvg_cov*100:.0f}%)")
        ax_cov.axvline(obs_mean, color="#16A34A", linestyle="-.", linewidth=1.5, label=f"Observed mean ({obs_mean:.1f}%)")
        ax_cov.set_xlabel("Reported HVGs per dataset (%)")
        ax_cov.set_ylabel("Number of datasets")
        ax_cov.set_title("(b) Per-dataset Coverage of 3,000 HVGs", fontweight="bold")
        ax_cov.legend(fontsize=8.5, frameon=True)
    else:
        ax_cov.text(0.5, 0.5, "No HVG coverage table", ha="center", va="center", transform=ax_cov.transAxes)
        ax_cov.set_title("(b) Per-dataset Coverage of 3,000 HVGs", fontweight="bold")

    # Panel C: PCA Scree plot
    if len(pca_var_ratio) > 0:
        pcs = np.arange(1, len(pca_var_ratio) + 1)
        var_pct = np.asarray(pca_var_ratio, dtype=float) * 100.0
        cum_pct = np.cumsum(var_pct)
        ax_pca.bar(pcs, var_pct, color="#6366F1", alpha=0.8, label="Individual PC (%)")
        ax_cum = ax_pca.twinx()
        ax_cum.plot(pcs, cum_pct, color="#EA580C", marker="o", markersize=2.5, linewidth=1.6, label="Cumulative (%)")
        ax_cum.set_ylabel("Cumulative variance explained (%)", color="#EA580C")
        ax_cum.tick_params(axis="y", labelcolor="#EA580C")
        ax_cum.spines["top"].set_visible(False)
        ax_pca.set_xlabel("Principal component")
        ax_pca.set_ylabel("Variance explained (%)")
        ax_pca.set_title(f"(c) Sparse PCA Scree (Top {len(pcs)} PCs: {cum_pct[-1]:.1f}%)", fontweight="bold")
    else:
        ax_pca.text(0.5, 0.5, "PCA variance ratio unavailable", ha="center", va="center", transform=ax_pca.transAxes)
        ax_pca.set_title("(c) Sparse PCA Scree Plot", fontweight="bold")

    for ax in axes:
        ax.spines["top"].set_visible(False)
        if ax is not ax_pca:
            ax.spines["right"].set_visible(False)

    fig.suptitle(
        "Step 2 Feature Selection & PCA Diagnostics (He et al., Nature 2024 Methods Sec. 2)",
        fontsize=12.5,
        fontweight="bold",
        y=1.02,
    )
    plt.tight_layout()
    saved = _save_fig_pair(fig, Path(out_prefix))
    if logger:
        logger.info("已输出 Step 2 HVG 与 PCA 诊断图: %s", ", ".join(str(p) for p in saved))
    return saved


def plot_step02_unintegrated_umap(
    umap_coords: np.ndarray,
    obs_plot: pd.DataFrame,
    panel_specs: list[tuple[str, str]],
    out_prefix: Path | str,
    random_seed: int = 42,
    logger: logging.Logger | None = None,
) -> list[Path]:
    """
    复现 Extended Data Fig. 1a（非整合 PCA 基线 UMAP 四联图）。

    关键工程细节：
    - 随机打乱细胞绘制顺序 (`rng.permutation`)，防止后排数据集/批次遮挡前排点；
    - 全矢量散点开启 `rasterized=True`，使 177 万细胞的 PDF 既清晰又保持可控体积。
    """
    _configure_plot_style()
    n_cells = len(umap_coords)
    rng = np.random.default_rng(random_seed)
    order = rng.permutation(n_cells)
    coords_shuf = umap_coords[order]
    pt_size = 0.25 if n_cells > 100_000 else 8.0
    alpha = 0.55 if n_cells > 100_000 else 0.78

    n_panels = max(len(panel_specs), 1)
    ncols = 2
    nrows = int(np.ceil(n_panels / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(16.0, 6.8 * nrows))
    axes_flat = np.atleast_1d(axes).ravel()

    for idx, (col_name, panel_title) in enumerate(panel_specs):
        ax = axes_flat[idx]
        if col_name not in obs_plot.columns or obs_plot[col_name].isna().all():
            ax.text(0.5, 0.5, f"Column `{col_name}` unavailable", ha="center", va="center", transform=ax.transAxes)
            ax.set_title(panel_title, fontweight="bold")
            ax.set_xticks([])
            ax.set_yticks([])
            continue

        ser = obs_plot[col_name].astype("string").fillna("Unknown").iloc[order]
        vc = ser.value_counts()
        cats = vc.index.tolist()
        n_cats = len(cats)

        if n_cats <= 20:
            palette = sns.color_palette("tab20", n_colors=n_cats)
        else:
            palette = sns.color_palette("husl", n_colors=n_cats)
        cat_to_idx = {c: i for i, c in enumerate(cats)}
        # 对 177 万细胞使用向量化 pd.Categorical.codes，比 Series.map(dict) 显著更快且更省内存
        codes = np.asarray(pd.Categorical(ser, categories=cats).codes, dtype=np.int32)
        palette_arr = np.asarray(palette, dtype=np.float32)
        point_colors = palette_arr[codes]

        ax.scatter(
            coords_shuf[:, 0],
            coords_shuf[:, 1],
            c=point_colors,
            s=pt_size,
            alpha=alpha,
            edgecolors="none",
            rasterized=True,
        )
        ax.set_title(f"{panel_title} ({n_cats} groups)", fontweight="bold", fontsize=11)
        ax.set_xlabel("UMAP 1")
        ax.set_ylabel("UMAP 2")
        ax.set_xticks([])
        ax.set_yticks([])

        # 类别过多时只列出 Top 15 避免图例溢出画布
        show_cats = cats[:15] if n_cats > 24 else cats
        handles = [
            Line2D(
                [0],
                [0],
                marker="o",
                color="w",
                markerfacecolor=palette[cat_to_idx[c]],
                markersize=6,
                label=(str(c)[:26] + "...") if len(str(c)) > 29 else str(c),
            )
            for c in show_cats
        ]
        if n_cats > 24:
            handles.append(Line2D([0], [0], color="w", label=f"... +{n_cats - 15} more"))
        ax.legend(
            handles=handles,
            loc="center left",
            bbox_to_anchor=(1.01, 0.5),
            frameon=False,
            fontsize=7.5,
            ncol=1,
            handletextpad=0.3,
        )
        for spine in ["top", "right"]:
            ax.spines[spine].set_visible(False)

    for j in range(len(panel_specs), len(axes_flat)):
        axes_flat[j].axis("off")

    fig.suptitle(
        f"Reproduction of Extended Data Fig. 1a (Unintegrated PCA Baseline, n = {n_cells:,} cells)",
        fontsize=13.5,
        fontweight="bold",
        y=0.995,
    )
    plt.tight_layout()
    saved = _save_fig_pair(fig, Path(out_prefix))
    if logger:
        logger.info("已输出非整合 UMAP (Extended Data Fig. 1a) 图: %s", ", ".join(str(p) for p in saved))
    return saved
