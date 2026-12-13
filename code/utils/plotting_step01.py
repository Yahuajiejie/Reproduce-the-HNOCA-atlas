"""
Step 1 可视化模块 (`plotting_step01.py`)
=======================================

功能：
1. `plot_fig1b_metadata_overview`: 复现原文 **Fig. 1b**（各数据集生物样本的时间跨度、
   单细胞测序平台、单样本细胞数气泡图及 Guided / Unguided 培养方案分组条）。
2. `plot_curation_diagnostics`: 绘制 Step 1 质控与核验三联诊断图，包含：
   (a) 各数据集报告基因数占 Ensembl 104 特征空间的覆盖率 vs 原文 50% 均值基准；
   (b) 各数据集最终纳入的细胞规模柱状图；
   (c) 样本培养天数 (`organoid_age_days`) 分布及论文 7 个发育时间分箱界线。

所有图像同时导出高分辨率 `.png` (300 DPI) 与矢量 `.pdf` 以便写入课程报告。
"""

from __future__ import annotations

import logging
from pathlib import Path

import matplotlib

# 在导入 pyplot 前强制设置为无窗口 Agg 后端，确保 Linux / WSL 无头终端稳定出图
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
import seaborn as sns


def _configure_plot_style() -> None:
    """设置简洁科研级绘图风格，优先使用 Linux / Ubuntu 常见无衬线字体。"""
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


def _normalize_protocol_type(val: object) -> str:
    """将不同写法的培养类型标准化为 Guided / Unguided / Unknown。"""
    if pd.isna(val):
        return "Unknown"
    s = str(val).strip().lower()
    if s in {"", "nan", "none", "na", "unknown"}:
        return "Unknown"
    if "unguided" in s or s in {"false", "0", "no", "self-patterned", "self_patterned"}:
        return "Unguided"
    if "guided" in s or s in {"true", "1", "yes", "directed"}:
        return "Guided"
    return str(val).strip()


def _save_fig_pair(fig: plt.Figure, out_prefix: Path) -> list[Path]:
    """将 Figure 保存为 PNG (300 DPI) 和 PDF 双格式并释放内存。"""
    out_prefix = Path(out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    png_path = out_prefix.with_suffix(".png")
    pdf_path = out_prefix.with_suffix(".pdf")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)
    return [png_path, pdf_path]


def plot_fig1b_metadata_overview(
    sample_df: pd.DataFrame,
    out_prefix: Path | str,
    logger: logging.Logger | None = None,
) -> list[Path]:
    """
    复现论文 Fig. 1b: 纳入 HNOCA 的各数据集生物样本元数据总览气泡图。

    视觉映射（对照 He et al., Nature 2024 Fig. 1b）:
    - 纵轴 (Y): 数据集 (`dataset_id`)，按培养模式 (`Guided` / `Unguided`) 与数据集名称排序；
    - 横轴 (X): 类器官培养天数 (`organoid_age_days`)，采用对数坐标轴（参考刻度 10, 30, 100, 300 天）；
    - 气泡大小 (Size): 该生物样本 (`bio_sample`) 包含的细胞数 (`n_cells`，图例标示 100 / 1,000 / 10,000)；
    - 气泡颜色 (Color): 单细胞测序技术 (`assay`，如 10x 3' v2/v3, Smart-seq2 等)；
    - 左侧标注条: 分化模式 (`Guided` vs `Unguided`)。

    Parameters
    ----------
    sample_df : pd.DataFrame
        样本级汇总表，至少包含 `dataset_id`、`bio_sample`、`n_cells` 列，
        推荐同时包含 `organoid_age_days`、`assay`、`protocol_type`。
    out_prefix : Path | str
        输出文件路径前缀（不含扩展名）。
    logger : logging.Logger | None
        可选日志记录器。

    Returns
    -------
    list[Path]
        已保存的 `[png_path, pdf_path]` 列表。
    """
    _configure_plot_style()
    df = sample_df.copy()

    if df.empty or "dataset_id" not in df.columns:
        fig, ax = plt.subplots(figsize=(8, 4))
        ax.text(0.5, 0.5, "No sample metadata available for Fig. 1b", ha="center", va="center")
        ax.axis("off")
        return _save_fig_pair(fig, Path(out_prefix))

    df["dataset_id"] = df["dataset_id"].astype(str)
    if "protocol_type" in df.columns:
        df["protocol_type_norm"] = df["protocol_type"].map(_normalize_protocol_type)
    else:
        df["protocol_type_norm"] = "Unknown"

    if "assay" not in df.columns:
        df["assay"] = "Unknown"
    else:
        df["assay"] = df["assay"].astype("string").fillna("Unknown").astype(str)

    if "organoid_age_days" in df.columns:
        df["age_num"] = pd.to_numeric(df["organoid_age_days"], errors="coerce")
    else:
        df["age_num"] = np.nan

    # 数据集排序：先按 protocol_type_norm (Guided -> Unguided -> Unknown)，再按中位培养时间与数据集名
    ds_order_df = (
        df.groupby("dataset_id", observed=True)
        .agg(
            protocol_type_norm=("protocol_type_norm", lambda s: s.mode().iloc[0] if len(s) else "Unknown"),
            median_age=("age_num", "median"),
            n_cells=("n_cells", "sum"),
        )
        .reset_index()
    )
    type_rank = {"Guided": 0, "Unguided": 1, "Unknown": 2}
    ds_order_df["type_rank"] = ds_order_df["protocol_type_norm"].map(lambda x: type_rank.get(x, 3))
    ds_order_df = ds_order_df.sort_values(
        by=["type_rank", "median_age", "dataset_id"],
        ascending=[True, True, True],
        na_position="last",
    )
    datasets = ds_order_df["dataset_id"].tolist()
    y_map = {ds: idx for idx, ds in enumerate(datasets)}
    df["y_pos"] = df["dataset_id"].map(y_map)

    n_datasets = max(len(datasets), 1)
    fig_height = max(4.8, min(14.0, 2.2 + 0.30 * n_datasets))
    fig, (ax_strip, ax_main) = plt.subplots(
        nrows=1,
        ncols=2,
        figsize=(12.5, fig_height),
        sharey=True,
        gridspec_kw={"width_ratios": [0.45, 9.55], "wspace": 0.04},
    )

    # 左侧培养模式色带 (Guided vs Unguided)
    proto_palette = {
        "Guided": "#2B6CB0",
        "Unguided": "#DD6B20",
        "Unknown": "#A0AEC0",
    }
    for _, row in ds_order_df.iterrows():
        y_idx = y_map[row["dataset_id"]]
        color = proto_palette.get(row["protocol_type_norm"], "#A0AEC0")
        ax_strip.barh(y_idx, width=1.0, height=0.82, color=color, edgecolor="none")

    ax_strip.set_xlim(0, 1)
    ax_strip.set_xticks([])
    ax_strip.set_yticks(range(len(datasets)))
    ax_strip.set_yticklabels(datasets, fontsize=8.5)
    ax_strip.invert_yaxis()
    ax_strip.set_xlabel("Type", fontsize=8.5, labelpad=6)
    for spine in ["top", "right", "bottom"]:
        ax_strip.spines[spine].set_visible(False)

    # 右侧主散点气泡图
    valid_age = df["age_num"].notna() & (df["age_num"] > 0)
    if valid_age.any():
        plot_df = df.loc[valid_age].copy()
        assays = sorted(plot_df["assay"].unique().tolist())
        cmap = sns.color_palette("tab10" if len(assays) <= 10 else "husl", n_colors=len(assays))
        assay_colors = dict(zip(assays, cmap))

        # 使用 sqrt 缩放使面积近似正比于细胞数（或对数压缩避免超大样本遮挡）
        cells = np.clip(plot_df["n_cells"].to_numpy(dtype=float), 1.0, None)
        sizes = np.clip(np.sqrt(cells) * 1.45, 16.0, 320.0)
        plot_df["marker_size"] = sizes

        # 微小垂直抖动避免同数据集相同天数样本完全重叠
        rng = np.random.default_rng(42)
        plot_df["y_jitter"] = plot_df["y_pos"] + rng.uniform(-0.16, 0.16, size=len(plot_df))

        for assay_name in assays:
            sub = plot_df[plot_df["assay"] == assay_name]
            ax_main.scatter(
                sub["age_num"],
                sub["y_jitter"],
                s=sub["marker_size"],
                color=assay_colors[assay_name],
                alpha=0.78,
                edgecolors="#222222",
                linewidths=0.45,
                label=assay_name,
                zorder=3,
            )

        ax_main.set_xscale("log")
        min_age = max(1.0, float(plot_df["age_num"].min()) * 0.75)
        max_age = max(480.0, float(plot_df["age_num"].max()) * 1.2)
        ax_main.set_xlim(min_age, max_age)
        ticks = [t for t in [7, 10, 30, 100, 300, 450] if min_age <= t <= max_age]
        if ticks:
            ax_main.set_xticks(ticks)
            ax_main.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())

        # 构建图例 1: scRNA-seq 技术
        leg_assay = ax_main.legend(
            title="scRNA-seq method",
            bbox_to_anchor=(1.02, 1.0),
            loc="upper left",
            frameon=False,
            fontsize=8,
            title_fontsize=8.5,
            markerscale=0.85,
        )
        ax_main.add_artist(leg_assay)

        # 构建图例 2: 样本细胞数气泡尺寸 (100 / 1,000 / 10,000)
        size_handles = [
            ax_main.scatter([], [], s=np.clip(np.sqrt(n) * 1.45, 16.0, 320.0), color="#718096", alpha=0.65, edgecolors="#222222", linewidths=0.5, label=f"{n:,}")
            for n in [100, 1000, 10000]
        ]
        leg_size = ax_main.legend(
            handles=size_handles,
            title="Cell number",
            bbox_to_anchor=(1.02, 0.48),
            loc="upper left",
            frameon=False,
            fontsize=8,
            title_fontsize=8.5,
            labelspacing=0.9,
        )
        ax_main.add_artist(leg_size)

        # 构建图例 3: 分化模式
        present_types = [t for t in ["Guided", "Unguided", "Unknown"] if t in set(ds_order_df["protocol_type_norm"])]
        proto_handles = [mpatches.Patch(color=proto_palette[t], label=t) for t in present_types]
        ax_main.legend(
            handles=proto_handles,
            title="Differentiation",
            bbox_to_anchor=(1.02, 0.16),
            loc="upper left",
            frameon=False,
            fontsize=8,
            title_fontsize=8.5,
        )
    else:
        ax_main.text(
            0.5,
            0.5,
            "No valid positive `organoid_age_days` values found in metadata.",
            transform=ax_main.transAxes,
            ha="center",
            va="center",
            fontsize=10,
        )

    # 添加水平分隔淡线增强多数据集可读性
    for y_idx in range(len(datasets)):
        ax_main.axhline(y_idx, color="#E2E8F0", linewidth=0.5, zorder=1)

    ax_main.set_xlabel("Organoid age in culture (days, log scale)", fontsize=10)
    ax_main.set_title(
        "Reproduction of Fig. 1b: Metadata of Biological Samples Included in HNOCA",
        fontsize=11.5,
        fontweight="bold",
        pad=10,
    )
    ax_main.grid(True, axis="x", linestyle="--", alpha=0.4)
    ax_main.grid(False, axis="y")
    ax_main.spines["top"].set_visible(False)
    ax_main.spines["right"].set_visible(False)

    saved = _save_fig_pair(fig, Path(out_prefix))
    if logger:
        logger.info("已输出 Fig. 1b 元数据总览图: %s", ", ".join(str(p) for p in saved))
    return saved


def plot_curation_diagnostics(
    dataset_df: pd.DataFrame,
    sample_df: pd.DataFrame,
    out_prefix: Path | str,
    paper_gene_cov: float = 0.50,
    age_bins: list[int] | None = None,
    logger: logging.Logger | None = None,
) -> list[Path]:
    """
    绘制 Step 1 质控与特征空间统一诊断三联图：
    (a) 各数据集基因检出覆盖率 vs. 原文 50% 基准；
    (b) 各数据集细胞数分布（按 Guided / Unguided 着色）；
    (c) 样本培养天数 (`organoid_age_days`) 直方图与论文 7 阶段分箱标记。
    """
    _configure_plot_style()
    ds = dataset_df.copy()
    sm = sample_df.copy()

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2))
    ax_cov, ax_cnt, ax_age = axes

    # ------------------------------------------------------------------
    # Panel A: 各数据集特征空间覆盖率 (vs 论文 50% 均值)
    # ------------------------------------------------------------------
    if not ds.empty and "reported_gene_fraction" in ds.columns and ds["reported_gene_fraction"].notna().any():
        ds_cov = ds.dropna(subset=["reported_gene_fraction"]).sort_values("reported_gene_fraction", ascending=True)
        mean_cov = float(ds_cov["reported_gene_fraction"].mean())
        y_pos = np.arange(len(ds_cov))
        ax_cov.barh(y_pos, ds_cov["reported_gene_fraction"] * 100.0, color="#4C78A8", alpha=0.85, height=0.72)
        ax_cov.axvline(paper_gene_cov * 100.0, color="#D62728", linestyle="--", linewidth=1.4, label=f"Paper mean ({paper_gene_cov*100:.0f}%)")
        ax_cov.axvline(mean_cov * 100.0, color="#2CA02C", linestyle="-.", linewidth=1.4, label=f"Observed mean ({mean_cov*100:.1f}%)")
        if len(ds_cov) <= 45:
            ax_cov.set_yticks(y_pos)
            ax_cov.set_yticklabels(ds_cov["dataset_id"].astype(str), fontsize=6.5)
        else:
            ax_cov.set_yticks([])
        ax_cov.set_xlim(0, 105)
        ax_cov.set_xlabel("Reported genes in feature space (%)")
        ax_cov.set_title("(a) Per-dataset Gene Space Coverage", fontweight="bold")
        ax_cov.legend(fontsize=8, loc="lower right", frameon=True)
    else:
        ax_cov.text(
            0.5,
            0.55,
            "Gene coverage scan skipped\nor matrix unavailable.\nRun without --skip-matrix-scan\nto measure coverage.",
            ha="center",
            va="center",
            fontsize=9.5,
            transform=ax_cov.transAxes,
        )
        ax_cov.set_title("(a) Per-dataset Gene Space Coverage", fontweight="bold")
        ax_cov.set_xticks([])
        ax_cov.set_yticks([])

    # ------------------------------------------------------------------
    # Panel B: 各数据集细胞数柱状图
    # ------------------------------------------------------------------
    if not ds.empty and "n_cells" in ds.columns:
        ds_cnt = ds.sort_values("n_cells", ascending=True).copy()
        if "protocol_type" in ds_cnt.columns:
            ds_cnt["ptype"] = ds_cnt["protocol_type"].map(_normalize_protocol_type)
        else:
            ds_cnt["ptype"] = "Unknown"
        p_colors = {"Guided": "#2B6CB0", "Unguided": "#DD6B20", "Unknown": "#A0AEC0"}
        bar_colors = [p_colors.get(p, "#A0AEC0") for p in ds_cnt["ptype"]]
        y_pos = np.arange(len(ds_cnt))
        ax_cnt.barh(y_pos, ds_cnt["n_cells"], color=bar_colors, alpha=0.88, height=0.75)
        if len(ds_cnt) <= 45:
            ax_cnt.set_yticks(y_pos)
            ax_cnt.set_yticklabels(ds_cnt["dataset_id"].astype(str), fontsize=6.5)
        else:
            ax_cnt.set_yticks([])
        ax_cnt.set_xlabel("Cell count")
        ax_cnt.set_title(f"(b) Cells per Dataset (Total: {int(ds_cnt['n_cells'].sum()):,})", fontweight="bold")
        handles = [mpatches.Patch(color=p_colors[k], label=k) for k in ["Guided", "Unguided", "Unknown"] if k in set(ds_cnt["ptype"])]
        if handles:
            ax_cnt.legend(handles=handles, fontsize=8, loc="lower right", frameon=True)
    else:
        ax_cnt.text(0.5, 0.5, "No dataset counts available", ha="center", va="center", transform=ax_cnt.transAxes)
        ax_cnt.set_title("(b) Cells per Dataset", fontweight="bold")

    # ------------------------------------------------------------------
    # Panel C: 培养天数 (organoid_age_days) 分布与 7 个时间分箱
    # ------------------------------------------------------------------
    if not sm.empty and "organoid_age_days" in sm.columns:
        ages = pd.to_numeric(sm["organoid_age_days"], errors="coerce")
        weights = pd.to_numeric(sm.get("n_cells", pd.Series(1, index=sm.index)), errors="coerce").fillna(1)
        valid = ages.notna() & (ages > 0)
        if valid.any():
            ax_age.hist(
                ages[valid],
                bins=30,
                weights=weights[valid],
                color="#59A14F",
                alpha=0.78,
                edgecolor="white",
                linewidth=0.6,
            )
            bins_ref = age_bins or [0, 15, 30, 60, 90, 120, 150, 450]
            for b in bins_ref[1:]:
                ax_age.axvline(b, color="#555555", linestyle=":", linewidth=1.0, alpha=0.8)
            ax_age.set_xlabel("Organoid age (days)")
            ax_age.set_ylabel("Number of cells")
            ax_age.set_title(
                f"(c) Age Distribution ({ages[valid].min():.0f}–{ages[valid].max():.0f} days)",
                fontweight="bold",
            )
        else:
            ax_age.text(0.5, 0.5, "No positive age values", ha="center", va="center", transform=ax_age.transAxes)
            ax_age.set_title("(c) Organoid Age Distribution", fontweight="bold")
    else:
        ax_age.text(0.5, 0.5, "`organoid_age_days` unavailable", ha="center", va="center", transform=ax_age.transAxes)
        ax_age.set_title("(c) Organoid Age Distribution", fontweight="bold")

    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    fig.suptitle(
        "Step 1 Curation & Harmonization Diagnostics (He et al., Nature 2024 Methods Sec. 1)",
        fontsize=12.5,
        fontweight="bold",
        y=1.02,
    )
    plt.tight_layout()

    saved = _save_fig_pair(fig, Path(out_prefix))
    if logger:
        logger.info("已输出 Step 1 诊断图: %s", ", ".join(str(p) for p in saved))
    return saved
