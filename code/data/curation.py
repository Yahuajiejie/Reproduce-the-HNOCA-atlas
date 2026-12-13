"""
Step 1 元数据整理、子集过滤与特征空间统一模块 (`curation.py`)
============================================================

严格对应论文 He et al. (Nature, 2024) Methods Section 1:
"Metadata curation and harmonization of human neural organoid scRNA-seq datasets"

设计双模式工作流（均针对 WSL / Ubuntu 低内存安全与助教核查可读性优化）：
1. **Part A — 原始多数据集整合流 (`harmonize_raw_datasets`)**：
   - 元数据映射至 sfaira 标准结构并规范化 `organoid_age_days`；
   - 执行文献所述的 6 类非适用子集过滤（患病/突变、融合类器官、原代胎儿脑、激素处理、神经诱导前样本、SHARE-seq）；
   - 通过稀疏矩阵列重索引将各研究对齐到 Ensembl release 104 (`protein_coding` + `lncRNA`) 共同基因空间，
     对缺失基因执行零计数填充（绝不稠密化），最后拼接形成单个 `AnnData` 对象。
2. **Part B — 公开整合图谱流式核验流 (`audit_and_harmonize_zenodo_h5ad`)**：
   - 使用 `h5py` 只读探测 `.h5ad` 的 `X` / `layers` / `raw` 结构与数值分布（原始计数 vs 对数归一化）；
   - 通过 `h5py` + `anndata.io.read_elem` 仅从磁盘读取 `/obs` 与 `/var` 元数据表（完全跳过体量巨大的 `/X` 与 `/layers/*`，避免几十 GB 矩阵加载导致 OOM）；
   - 按分块流式扫描大型稀疏矩阵 (`csr_matrix` / `csc_matrix`)，精确统计各数据集的基因报告率（对照论文 50% of 36,842 genes）；
   - 核验 6 类排除规则是否确已在发布版中剔除干净；
   - 产出 `metadata_harmonized.parquet`、样本/数据集汇总表、`step01_audit_report.md` 及 Fig. 1b 复现图。
"""

from __future__ import annotations

import logging
import re
from pathlib import Path
from typing import Any

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from tqdm import tqdm

from code.utils.io_utils import save_json, save_markdown
from code.utils.plotting_step01 import (
    plot_curation_diagnostics,
    plot_fig1b_metadata_overview,
)

_RE_ENSEMBL_ID = re.compile(r"^ENSG\d{11}(?:\.\d+)?$", re.IGNORECASE)
_RE_FIRST_NUMBER = re.compile(r"[-+]?\d+(?:\.\d+)?")


# ==============================================================================
# 通用元数据列名解析与特征 ID 识别工具
# ==============================================================================


def resolve_obs_columns(
    obs: pd.DataFrame,
    column_aliases: dict[str, list[str]],
) -> dict[str, str | None]:
    """
    根据配置中的别名优先级表，自动识别 `obs` 中各标准化语义字段对应的真实列名。

    Parameters
    ----------
    obs : pd.DataFrame
        细胞元数据表。
    column_aliases : dict[str, list[str]]
        `{标准字段名: [候选列名1, 候选列名2, ...]}`。

    Returns
    -------
    dict[str, str | None]
        `{标准字段名: 命中的真实列名或 None}`。
    """
    cols_list = list(obs.columns)
    lower_to_actual = {str(c).lower(): str(c) for c in cols_list}
    resolved: dict[str, str | None] = {}

    for canonical, candidates in column_aliases.items():
        matched: str | None = None
        for cand in candidates:
            if cand in obs.columns:
                matched = str(cand)
                break
            cand_lower = str(cand).lower()
            if cand_lower in lower_to_actual:
                matched = lower_to_actual[cand_lower]
                break
        resolved[canonical] = matched

    return resolved


def detect_var_ensembl_ids(var: pd.DataFrame) -> tuple[pd.Series, str]:
    """
    自动识别 `var` 索引或属性列中的 Ensembl 基因 ID（并剥离版本号 `.1` 后缀）。

    Returns
    -------
    tuple[pd.Series, str]
        `(标准化后的 ID 序列, 来源描述)`。若未检测到 Ensembl ID，则回退为 `var.index`（通常为 Gene Symbol）。
    """
    idx_str = pd.Series(var.index.astype(str), index=var.index)
    if len(idx_str) > 0:
        frac_idx = idx_str.str.match(_RE_ENSEMBL_ID).mean()
        if frac_idx >= 0.5:
            return idx_str.str.split(".").str[0].str.upper(), "var.index"

    priority_cols = sorted(
        [str(c) for c in var.columns],
        key=lambda c: (
            0
            if any(k in c.lower() for k in ["ensembl", "gene_id", "feature_id"])
            else (1 if "id" in c.lower() else 2)
        ),
    )
    for col in priority_cols:
        col_vals = var[col].astype("string").fillna("").str.strip()
        if len(col_vals) > 0 and col_vals.str.match(_RE_ENSEMBL_ID).mean() >= 0.5:
            cleaned = pd.Series(col_vals.to_numpy(), index=var.index).str.split(".").str[0].str.upper()
            return cleaned, f"var['{col}']"

    return idx_str, "var.index_fallback_symbol"


def _parse_numeric_age_days(series: pd.Series) -> pd.Series:
    """将培养天数序列解析为数值（兼容 `'30'`, `'30.0'`, `'30 days'`, `'day 45'` 等格式）。"""
    direct = pd.to_numeric(series, errors="coerce")
    if direct.notna().sum() >= 0.8 * series.notna().sum():
        return direct.astype(float)

    def _extract_num(val: object) -> float:
        if pd.isna(val):
            return np.nan
        s = str(val).strip()
        m = _RE_FIRST_NUMBER.search(s)
        return float(m.group(0)) if m else np.nan

    return series.map(_extract_num).astype(float)


def standardize_metadata(
    obs: pd.DataFrame,
    column_aliases: dict[str, list[str]],
    study_defaults: dict[str, Any] | None = None,
) -> tuple[pd.DataFrame, dict[str, str | None]]:
    """
    提取并构造标准化元数据表（对标 sfaira + 手动整理 `organoid_age_days`）。

    Parameters
    ----------
    obs : pd.DataFrame
        原始 `adata.obs`。
    column_aliases : dict[str, list[str]]
        列名别名映射。
    study_defaults : dict[str, Any] | None
        可选的默认值填充字典（用于原始单研究集成时补齐缺失字段）。

    Returns
    -------
    tuple[pd.DataFrame, dict[str, str | None]]
        `(标准化元数据 DataFrame, 字段映射字典)`。
    """
    resolved = resolve_obs_columns(obs, column_aliases)
    defaults = study_defaults or {}
    std_df = pd.DataFrame(index=obs.index)

    for canonical in column_aliases.keys():
        src_col = resolved.get(canonical)
        if src_col is not None and src_col in obs.columns:
            col_series = obs[src_col]
            if canonical == "organoid_age_days":
                std_df[canonical] = _parse_numeric_age_days(col_series)
            else:
                col_str = col_series.astype("string")
                is_null = col_str.isna() | col_str.isin(["nan", "NaN", "None", "<NA>"])
                std_df[canonical] = pd.Series(
                    np.where(is_null.to_numpy(), np.nan, col_str.fillna("").to_numpy(dtype=object)),
                    index=obs.index,
                    dtype=object,
                )
        else:
            if canonical == "organoid_age_days":
                std_df[canonical] = np.nan
            else:
                std_df[canonical] = pd.Series(np.nan, index=obs.index, dtype=object)

        if canonical in defaults and defaults[canonical] is not None:
            if canonical == "organoid_age_days":
                std_df[canonical] = pd.to_numeric(std_df[canonical], errors="coerce").fillna(
                    float(defaults[canonical])
                )
            else:
                cur = std_df[canonical]
                std_df[canonical] = pd.Series(
                    np.where(cur.isna().to_numpy(), str(defaults[canonical]), cur.to_numpy(dtype=object)),
                    index=obs.index,
                    dtype=object,
                )

    # 若 dataset_id 缺失而 publication 存在，则回退使用 publication
    if std_df["dataset_id"].isna().all() and "publication" in std_df and not std_df["publication"].isna().all():
        std_df["dataset_id"] = std_df["publication"]

    # 按 Methods Section 4 定义构建批次协变量: id + bio_sample + tech_sample
    id_part = std_df["dataset_id"].astype("string").fillna("NA")
    bio_part = std_df["bio_sample"].astype("string").fillna("NA")
    tech_part = std_df["tech_sample"].astype("string").fillna("NA")
    std_df["batch_covariate"] = (id_part + "__" + bio_part + "__" + tech_part).astype(object)

    return std_df, resolved


# ==============================================================================
# 6 类非适用子集过滤与审计 (Methods Section 1)
# ==============================================================================


def evaluate_exclusion_rules(
    obs: pd.DataFrame,
    exclusion_rules: dict[str, Any],
    resolved_cols: dict[str, str | None],
) -> tuple[np.ndarray, pd.DataFrame]:
    """
    评估并执行 Methods Section 1 的 6 类非适用子集判定规则：
    1. disease_or_mutation (refs. 14-16, 18, 19, 26)
    2. fused_organoids (ref. 1)
    3. primary_fetal (refs. 10, 23)
    4. hormone_treated (ref. 22)
    5. pre_neural_induction (refs. 3, 20)
    6. share_seq (ref. 23)

    Returns
    -------
    tuple[np.ndarray, pd.DataFrame]
        - `keep_mask`: 布尔数组，True 表示符合保留条件（未被任何排除规则命中）；
        - `audit_df`: 逐条规则的命中统计与样例说明表。
    """
    n_cells = len(obs)
    exclude_any = np.zeros(n_cells, dtype=bool)
    audit_rows: list[dict[str, Any]] = []

    for rule_key, rule_cfg in exclusion_rules.items():
        desc = str(rule_cfg.get("description", rule_key))
        refs = ",".join(str(r) for r in rule_cfg.get("paper_refs", []))
        fields = rule_cfg.get("fields", [])
        patterns = rule_cfg.get("patterns", [])
        allow_vals = {
            str(v).strip().lower() for v in rule_cfg.get("healthy_allow_values", [])
        }

        rule_mask = np.zeros(n_cells, dtype=bool)
        hit_fields: list[str] = []
        examples: list[str] = []

        # 为避免对同一样本的多个列重复运行正则导致过慢，针对唯一值集合做映射后还原到行向量
        compiled_regex = (
            re.compile("|".join(f"(?:{p})" for p in patterns), re.IGNORECASE)
            if patterns
            else None
        )

        for field_name in fields:
            actual_col = resolved_cols.get(field_name)
            if actual_col is None or actual_col not in obs.columns:
                continue

            ser = obs[actual_col]
            if ser.isna().all():
                continue

            col_mask = np.zeros(n_cells, dtype=bool)
            # 1) 对疾病状态列检查非健康取值
            if field_name == "disease" and allow_vals:
                uniq_vals = ser.dropna().astype(str).unique()
                bad_vals = {
                    v for v in uniq_vals if v.strip().lower() not in allow_vals
                }
                if bad_vals:
                    col_mask |= ser.astype(str).isin(bad_vals).to_numpy()
            elif compiled_regex is not None:
                # 2) 对其余文本描述列在唯一值上匹配关键字正则（极大提升百万细胞速度）
                uniq_vals = ser.dropna().astype(str).unique()
                bad_vals = {v for v in uniq_vals if compiled_regex.search(v)}
                if bad_vals:
                    col_mask |= ser.astype(str).isin(bad_vals).to_numpy()

            if col_mask.any():
                rule_mask |= col_mask
                hit_fields.append(actual_col)
                sample_vals = ser[col_mask].dropna().astype(str).unique()[:3].tolist()
                examples.extend(f"{actual_col}={v}" for v in sample_vals)

        matched_n = int(rule_mask.sum())
        exclude_any |= rule_mask
        audit_rows.append(
            {
                "rule_key": rule_key,
                "description": desc,
                "paper_refs": refs,
                "matched_cells": matched_n,
                "matched_pct": round(100.0 * matched_n / max(n_cells, 1), 4),
                "matched_columns": "; ".join(hit_fields) if hit_fields else "-",
                "example_values": "; ".join(examples[:5]) if examples else "-",
            }
        )

    keep_mask = ~exclude_any
    return keep_mask, pd.DataFrame(audit_rows)


def filter_non_applicable_subsets(
    adata: ad.AnnData,
    exclusion_rules: dict[str, Any],
    resolved_cols: dict[str, str | None],
) -> tuple[ad.AnnData, pd.DataFrame]:
    """根据 6 类排除规则过滤 `AnnData` 对象，返回保留子集副本与剔除审计表。"""
    keep_mask, audit_df = evaluate_exclusion_rules(adata.obs, exclusion_rules, resolved_cols)
    filtered = adata[keep_mask].copy()
    return filtered, audit_df


# ==============================================================================
# Part A: 原始多数据集特征空间对齐与拼接
# ==============================================================================


def align_to_ensembl_feature_space(
    adata: ad.AnnData,
    ref_genes_df: pd.DataFrame,
    logger: logging.Logger | None = None,
) -> tuple[ad.AnnData, dict[str, Any]]:
    """
    将单个数据集的基因特征空间稀疏零填充对齐至 Ensembl 104 (`protein_coding` + `lncRNA`) 共同空间。

    关键实现细节（内存安全与数值精确）：
    - 构造 `(n_src_genes, n_target_genes)` 的极稀疏指示矩阵 `P`，执行 `X_aligned = X_src @ P`；
    - 缺失基因对应列全为 0，从而自动零填充且保持 `scipy.sparse.csr_matrix` 存储，不发生稠密爆炸；
    - 若同一基因因版本后缀导致重复映射，矩阵乘法会自动将重复行计数累加。
    """
    if ref_genes_df.empty or "ensembl_id" not in ref_genes_df.columns:
        raise ValueError("ref_genes_df 不能为空且必须包含 `ensembl_id` 列。")

    target_ids = ref_genes_df["ensembl_id"].astype(str).tolist()
    n_target = len(target_ids)
    target_id_to_idx = {gid: i for i, gid in enumerate(target_ids)}

    src_ids, id_source = detect_var_ensembl_ids(adata.var)
    mapping_mode = "ensembl_id"

    if id_source == "var.index_fallback_symbol" and "gene_name" in ref_genes_df.columns:
        # 回退到 Gene Symbol 匹配（仅当源数据完全没有 Ensembl ID 时使用）
        mapping_mode = "gene_name_symbol"
        symbol_to_idx: dict[str, int] = {}
        for idx, gname in enumerate(ref_genes_df["gene_name"].astype(str)):
            key = gname.strip().upper()
            if key and key not in symbol_to_idx:
                symbol_to_idx[key] = idx
        mapped_col_indices = [symbol_to_idx.get(str(s).strip().upper(), -1) for s in src_ids]
    else:
        mapped_col_indices = [target_id_to_idx.get(str(s).strip().upper(), -1) for s in src_ids]

    src_rows: list[int] = []
    dst_cols: list[int] = []
    matched_targets: set[int] = set()
    for src_j, dst_j in enumerate(mapped_col_indices):
        if dst_j >= 0:
            src_rows.append(src_j)
            dst_cols.append(dst_j)
            matched_targets.add(dst_j)

    n_src = adata.n_vars
    proj = sp.csr_matrix(
        (np.ones(len(src_rows), dtype=np.float32), (src_rows, dst_cols)),
        shape=(n_src, n_target),
        dtype=np.float32,
    )

    x_src = adata.X
    if not sp.issparse(x_src):
        x_src = sp.csr_matrix(x_src, dtype=np.float32)
    else:
        x_src = x_src.tocsr()

    x_aligned = (x_src @ proj).tocsr()
    x_aligned.eliminate_zeros()

    var_aligned = ref_genes_df.copy()
    # 置空 index.name 避免与 var['ensembl_id'] 列同名导致 anndata.write_h5ad() 报错
    var_aligned.index = pd.Index([str(gid) for gid in target_ids], name=None)

    obs_aligned = adata.obs.copy()
    if obs_aligned.index.name in obs_aligned.columns:
        obs_aligned.index.name = None

    aligned_adata = ad.AnnData(
        X=x_aligned,
        obs=obs_aligned,
        var=var_aligned,
        uns={"feature_alignment": {"mapping_mode": mapping_mode, "id_source": id_source}},
    )

    n_matched = len(matched_targets)
    coverage_stats = {
        "n_genes_source": int(n_src),
        "n_genes_target": int(n_target),
        "n_genes_matched": int(n_matched),
        "n_genes_zero_filled": int(n_target - n_matched),
        "fraction_reported": float(n_matched / max(n_target, 1)),
        "mapping_mode": mapping_mode,
        "id_source": id_source,
    }
    if logger:
        logger.info(
            "特征空间对齐完成 (%s): 源基因=%d, 命中目标=%d/%d (%.1f%%), 零填充=%d",
            mapping_mode,
            n_src,
            n_matched,
            n_target,
            100.0 * coverage_stats["fraction_reported"],
            coverage_stats["n_genes_zero_filled"],
        )
    return aligned_adata, coverage_stats


def harmonize_raw_datasets(
    manifest_csv: Path | str,
    ref_genes_df: pd.DataFrame,
    config: dict[str, Any],
    paths: dict[str, Path],
    output_h5ad: Path | str | None = None,
    logger: logging.Logger | None = None,
) -> dict[str, Any]:
    """
    从原始分研究 `.h5ad` 清单出发，复现 Methods Section 1 全流程并拼接成单个 AnnData。

    Parameters
    ----------
    manifest_csv : Path | str
        包含原始数据集路径的 CSV 清单（必含 `dataset_id`, `file_path`；可选 `publication`,
        `protocol`, `protocol_type`, `assay`, `default_age_days`）。
    """
    manifest_path = Path(manifest_csv)
    if not manifest_path.exists():
        raise FileNotFoundError(f"找不到原始数据集清单 CSV: {manifest_path}")

    manifest_df = pd.read_csv(manifest_path)
    if not {"dataset_id", "file_path"}.issubset(manifest_df.columns):
        raise ValueError("manifest_csv 必须包含 `dataset_id` 和 `file_path` 两列。")

    curation_cfg = config.get("curation_rules", {})
    column_aliases = curation_cfg.get("column_aliases", {})
    exclusion_rules = curation_cfg.get("excluded_subsets", {})

    aligned_list: list[ad.AnnData] = []
    per_dataset_logs: list[dict[str, Any]] = []

    for _, row in manifest_df.iterrows():
        ds_id = str(row["dataset_id"])
        fpath = Path(str(row["file_path"]))
        if not fpath.is_absolute():
            fpath = (manifest_path.parent / fpath).resolve()
        if not fpath.exists():
            raise FileNotFoundError(f"找不到数据集 {ds_id} 文件: {fpath}")

        if logger:
            logger.info("正在处理原始数据集: %s (%s)", ds_id, fpath.name)

        adata = ad.read_h5ad(fpath)
        n_cells_raw = int(adata.n_obs)

        defaults = {
            "dataset_id": ds_id,
            "publication": row["publication"] if "publication" in row and pd.notna(row["publication"]) else ds_id,
            "protocol": row["protocol"] if "protocol" in row and pd.notna(row["protocol"]) else None,
            "protocol_type": row["protocol_type"] if "protocol_type" in row and pd.notna(row["protocol_type"]) else None,
            "assay": row["assay"] if "assay" in row and pd.notna(row["assay"]) else None,
            "organoid_age_days": row["default_age_days"] if "default_age_days" in row and pd.notna(row["default_age_days"]) else None,
        }

        std_obs, resolved_cols = standardize_metadata(adata.obs, column_aliases, study_defaults=defaults)
        for col in std_obs.columns:
            adata.obs[col] = std_obs[col]

        # 基于标准化后的列再次解析，确保默认补全字段也可参与 6 类规则过滤
        resolved_after = resolve_obs_columns(adata.obs, column_aliases)
        adata_filt, excl_df = filter_non_applicable_subsets(adata, exclusion_rules, resolved_after)
        n_cells_kept = int(adata_filt.n_obs)

        if n_cells_kept == 0:
            if logger:
                logger.warning("数据集 %s 过滤后剩余 0 个细胞，跳过拼接。", ds_id)
            continue

        adata_aligned, cov_stats = align_to_ensembl_feature_space(adata_filt, ref_genes_df, logger=logger)
        aligned_list.append(adata_aligned)

        per_dataset_logs.append(
            {
                "dataset_id": ds_id,
                "n_cells_before_filter": n_cells_raw,
                "n_cells_after_filter": n_cells_kept,
                "n_cells_excluded": n_cells_raw - n_cells_kept,
                **cov_stats,
                "exclusions": excl_df.to_dict(orient="records"),
            }
        )

    if not aligned_list:
        raise RuntimeError("没有任何数据集通过过滤并可用于拼接。")

    concat_adata = ad.concat(
        aligned_list,
        axis=0,
        join="inner",
        merge="first",
        index_unique="-",
    )

    out_path = Path(output_h5ad) if output_h5ad is not None else (paths["interim_dir"] / "hnoca_harmonized_step01.h5ad")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    # 写入前将 obs 字符串/混合类型安全转正，避免 h5ad 写入报错
    for col in concat_adata.obs.columns:
        if concat_adata.obs[col].dtype == object:
            concat_adata.obs[col] = concat_adata.obs[col].astype(str)
    concat_adata.write_h5ad(out_path, compression="gzip")

    mean_cov = float(np.mean([x["fraction_reported"] for x in per_dataset_logs]))
    summary = {
        "output_h5ad": str(out_path),
        "n_datasets": len(per_dataset_logs),
        "total_cells": int(concat_adata.n_obs),
        "total_genes": int(concat_adata.n_vars),
        "mean_gene_coverage": mean_cov,
        "per_dataset": per_dataset_logs,
    }
    save_json(summary, paths["results_dir"] / "harmonize_raw_summary.json")
    if logger:
        logger.info(
            "原始数据集整合拼接完成: %d 个数据集, %d 细胞 x %d 基因, 平均基因覆盖率 %.1f%% -> %s",
            summary["n_datasets"],
            summary["total_cells"],
            summary["total_genes"],
            mean_cov * 100.0,
            out_path,
        )
    return summary


# ==============================================================================
# Part B: 针对 Zenodo HNOCA `.h5ad` 的低内存流式审计与核验
# ==============================================================================


def _inspect_h5_matrix_node(node: h5py.Group | h5py.Dataset, sample_n: int = 5000) -> dict[str, Any]:
    """只读检查 HDF5 矩阵节点（支持 CSR/CSC sparse group 与 dense dataset）的编码与值域。"""
    enc_raw = node.attrs.get("encoding-type", "array")
    encoding = enc_raw.decode("utf-8") if isinstance(enc_raw, bytes) else str(enc_raw)

    info: dict[str, Any] = {"encoding": encoding}
    if isinstance(node, h5py.Group) and "data" in node and "indptr" in node and "indices" in node:
        shape_attr = node.attrs.get("shape", None)
        shape = [int(x) for x in shape_attr] if shape_attr is not None else None
        data_ds = node["data"]
        nnz = int(data_ds.shape[0])
        info.update({"shape": shape, "dtype": str(data_ds.dtype), "nnz": nnz})
        if nnz > 0:
            sample = np.asarray(data_ds[: min(sample_n, nnz)])
            nz = sample[sample != 0]
            if len(nz) > 0:
                is_int = bool(np.allclose(nz, np.round(nz), atol=1e-6))
                info.update(
                    {
                        "sample_min_nonzero": float(np.min(nz)),
                        "sample_max_nonzero": float(np.max(nz)),
                        "sample_is_integer_valued": is_int,
                    }
                )
    elif isinstance(node, h5py.Dataset):
        shape = [int(x) for x in node.shape]
        info.update({"shape": shape, "dtype": str(node.dtype), "nnz": None})
        if len(shape) == 2 and shape[0] > 0 and shape[1] > 0:
            sub = np.asarray(node[: min(64, shape[0]), : min(256, shape[1])])
            nz = sub[sub != 0]
            if len(nz) > 0:
                info.update(
                    {
                        "sample_min_nonzero": float(np.min(nz)),
                        "sample_max_nonzero": float(np.max(nz)),
                        "sample_is_integer_valued": bool(np.allclose(nz, np.round(nz), atol=1e-6)),
                    }
                )
    return info


def inspect_h5ad_structure(h5ad_path: Path | str) -> dict[str, Any]:
    """
    使用纯 `h5py` 只读扫描 `.h5ad` 内部层级结构、表达矩阵存储位置与数值类型。
    整个过程仅读取元数据头与前 5,000 个非零采样值，内存占用接近于零。
    """
    path = Path(h5ad_path)
    if not path.exists():
        raise FileNotFoundError(f"找不到 h5ad 文件: {path}")

    matrices: dict[str, dict[str, Any]] = {}
    groups_summary: dict[str, list[str]] = {}

    with h5py.File(path, "r") as h5f:
        if "X" in h5f:
            matrices["X"] = _inspect_h5_matrix_node(h5f["X"])
        if "layers" in h5f and isinstance(h5f["layers"], h5py.Group):
            for layer_name in sorted(h5f["layers"].keys()):
                matrices[f"layers/{layer_name}"] = _inspect_h5_matrix_node(h5f["layers"][layer_name])
        if "raw" in h5f and isinstance(h5f["raw"], h5py.Group) and "X" in h5f["raw"]:
            matrices["raw/X"] = _inspect_h5_matrix_node(h5f["raw"]["X"])

        for grp_name in ["obs", "var", "obsm", "varm", "uns", "obsp", "varp"]:
            if grp_name in h5f and isinstance(h5f[grp_name], h5py.Group):
                groups_summary[grp_name] = sorted(h5f[grp_name].keys())
            else:
                groups_summary[grp_name] = []

    return {
        "file_path": str(path),
        "file_size_gb": round(path.stat().st_size / (1024**3), 4),
        "matrices": matrices,
        "groups": groups_summary,
    }


def _read_h5ad_obs_var(h5ad_path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    仅从 `.h5ad` 中读取 `/obs` 与 `/var` DataFrame，完全跳过 `/X`、`/layers/*` 与 `/raw`。

    原因：`anndata.read_h5ad(..., backed="r")` 虽不加载 `/X`，但仍会尝试将全部 `/layers/*`
    （例如数十 GB 的 `counts_lengthnorm` 稀疏矩阵）一次性读入内存；改用 `read_elem` 按节点
    读取可将内存占用从 >30 GiB 降至 <500 MB。
    """
    try:
        from anndata.io import read_elem  # anndata >= 0.10.x
    except ImportError:
        from anndata.experimental import read_elem  # 旧版 anndata 回退路径

    with h5py.File(h5ad_path, "r") as h5f:
        obs = read_elem(h5f["obs"])
        var = read_elem(h5f["var"])
    return obs, var


def _select_matrix_key_for_scan(structure: dict[str, Any], n_obs: int, user_key: str | None = None) -> str | None:
    """自动选择最适合统计基因检出覆盖率的表达矩阵节点（优先原始 counts 层）。"""
    matrices = structure.get("matrices", {})
    if not matrices:
        return None
    if user_key:
        if user_key not in matrices:
            raise KeyError(f"指定的 matrix_key `{user_key}` 不存在，可用矩阵: {list(matrices.keys())}")
        return user_key

    for preferred in ["layers/counts", "layers/raw_counts", "layers/counts_lengthnorm", "layers/raw"]:
        if preferred in matrices:
            return preferred

    if "X" in matrices and matrices["X"].get("sample_is_integer_valued"):
        return "X"

    if "raw/X" in matrices:
        raw_shape = matrices["raw/X"].get("shape")
        if raw_shape and raw_shape[0] == n_obs:
            return "raw/X"

    return "X" if "X" in matrices else next(iter(matrices.keys()))


def compute_per_dataset_gene_coverage_streaming(
    h5ad_path: Path | str,
    dataset_labels: np.ndarray,
    matrix_key: str = "X",
    chunk_size: int = 50000,
    logger: logging.Logger | None = None,
) -> pd.DataFrame:
    """
    分块流式扫描大型 `.h5ad` 矩阵，计算每个数据集在目标基因空间中至少检出 1 个计数 (>0) 的基因比例。

    内存友好设计：
    - 仅维护布尔矩阵 `detected[n_datasets, n_genes]`（36 × 36,842 约仅需 1.3 MB）；
    - 按 `chunk_size` 切片读取 HDF5 底层 `indices`/`data`，绝不一次性把数 GB 表达矩阵读入 RAM。
    """
    path = Path(h5ad_path)
    ds_series = pd.Series(dataset_labels, dtype="string").fillna("Unknown").astype(str)
    ds_cat = pd.Categorical(ds_series)
    ds_names = [str(x) for x in ds_cat.categories]
    ds_codes = np.asarray(ds_cat.codes, dtype=np.int32)
    n_datasets = len(ds_names)
    ds_cell_counts = np.bincount(ds_codes, minlength=n_datasets)

    with h5py.File(path, "r") as h5f:
        node = h5f[matrix_key]
        enc_raw = node.attrs.get("encoding-type", "array")
        encoding = enc_raw.decode("utf-8") if isinstance(enc_raw, bytes) else str(enc_raw)

        if isinstance(node, h5py.Group) and encoding in {"csr_matrix", "csc_matrix"}:
            shape = node.attrs["shape"]
            n_cells, n_genes = int(shape[0]), int(shape[1])
            if n_cells != len(ds_codes):
                raise ValueError(
                    f"矩阵行数 ({n_cells}) 与细胞数 ({len(ds_codes)}) 不一致: {matrix_key}"
                )

            detected = np.zeros((n_datasets, n_genes), dtype=bool)
            indptr = node["indptr"][:]
            indices_ds = node["indices"]
            data_ds = node["data"]

            if encoding == "csr_matrix":
                if logger:
                    logger.info("流式扫描 CSR 矩阵 `%s` (%d × %d, chunk=%d)...", matrix_key, n_cells, n_genes, chunk_size)
                for start in tqdm(
                    range(0, n_cells, chunk_size),
                    desc=f"Scanning {matrix_key}",
                    unit="chunk",
                ):
                    end = min(start + chunk_size, n_cells)
                    ptr_s, ptr_e = int(indptr[start]), int(indptr[end])
                    if ptr_e <= ptr_s:
                        continue
                    c_indptr = indptr[start : end + 1] - ptr_s
                    c_indices = np.asarray(indices_ds[ptr_s:ptr_e], dtype=np.int32)
                    c_data = np.asarray(data_ds[ptr_s:ptr_e])
                    pos = c_data > 0
                    if pos.any():
                        row_lens = np.diff(c_indptr)
                        row_ds = np.repeat(ds_codes[start:end], row_lens)
                        detected[row_ds[pos], c_indices[pos]] = True
                        del row_lens, row_ds
                    del c_indptr, c_indices, c_data, pos
            else:
                col_chunk = max(1000, min(n_genes, max(1, chunk_size // 10)))
                if logger:
                    logger.info("流式扫描 CSC 矩阵 `%s` (%d × %d, col_chunk=%d)...", matrix_key, n_cells, n_genes, col_chunk)
                for g_start in tqdm(
                    range(0, n_genes, col_chunk),
                    desc=f"Scanning {matrix_key}",
                    unit="chunk",
                ):
                    g_end = min(g_start + col_chunk, n_genes)
                    ptr_s, ptr_e = int(indptr[g_start]), int(indptr[g_end])
                    if ptr_e <= ptr_s:
                        continue
                    c_indptr = indptr[g_start : g_end + 1] - ptr_s
                    c_indices = np.asarray(indices_ds[ptr_s:ptr_e], dtype=np.int32)
                    c_data = np.asarray(data_ds[ptr_s:ptr_e])
                    pos = c_data > 0
                    if pos.any():
                        col_lens = np.diff(c_indptr)
                        col_genes = np.repeat(np.arange(g_start, g_end, dtype=np.int32), col_lens)
                        detected[ds_codes[c_indices[pos]], col_genes[pos]] = True
                        del col_lens, col_genes
                    del c_indptr, c_indices, c_data, pos

        elif isinstance(node, h5py.Dataset):
            n_cells, n_genes = int(node.shape[0]), int(node.shape[1])
            if n_cells != len(ds_codes):
                raise ValueError(f"稠密矩阵行数 ({n_cells}) 与细胞数 ({len(ds_codes)}) 不一致")
            detected = np.zeros((n_datasets, n_genes), dtype=bool)
            if logger:
                logger.info("流式扫描稠密矩阵 `%s` (%d × %d, chunk=%d)...", matrix_key, n_cells, n_genes, chunk_size)
            for start in tqdm(
                range(0, n_cells, chunk_size),
                desc=f"Scanning {matrix_key}",
                unit="chunk",
            ):
                end = min(start + chunk_size, n_cells)
                block = np.asarray(node[start:end, :]) > 0
                block_ds = ds_codes[start:end]
                for d_idx in np.unique(block_ds):
                    detected[d_idx] |= np.any(block[block_ds == d_idx], axis=0)
                del block, block_ds
        else:
            raise TypeError(f"不支持的矩阵存储格式 `{encoding}` 于节点 `{matrix_key}`。")

    n_reported = detected.sum(axis=1)
    cov_df = pd.DataFrame(
        {
            "dataset_id": ds_names,
            "n_cells_matrix_scan": ds_cell_counts.astype(int),
            "n_genes_reported": n_reported.astype(int),
            "n_genes_matrix": int(n_genes),
            "reported_gene_fraction": n_reported.astype(float) / max(int(n_genes), 1),
        }
    )
    return cov_df


def _first_mode(series: pd.Series) -> object:
    """安全返回众数，空序列时返回 NaN。"""
    clean = series.dropna()
    if clean.empty:
        return np.nan
    modes = clean.mode()
    return modes.iloc[0] if not modes.empty else clean.iloc[0]


def _audit_obs_columns(obs: pd.DataFrame) -> pd.DataFrame:
    """生成 `obs` 全列质量审计表（数据类型、缺失率、唯一值数与 Top 示例）。"""
    n_rows = max(len(obs), 1)
    rows: list[dict[str, Any]] = []
    for col in obs.columns:
        ser = obs[col]
        n_missing = int(ser.isna().sum())
        n_unique = int(ser.nunique(dropna=True))
        top_vals = ser.dropna().astype(str).value_counts().head(4)
        top_str = "; ".join(f"{k} ({v:,})" for k, v in top_vals.items())
        rows.append(
            {
                "column": str(col),
                "dtype": str(ser.dtype),
                "non_null_count": int(len(obs) - n_missing),
                "missing_count": n_missing,
                "missing_pct": round(100.0 * n_missing / n_rows, 3),
                "n_unique": n_unique,
                "top_values": top_str,
            }
        )
    return pd.DataFrame(rows)


def _format_audit_markdown(report: dict[str, Any]) -> str:
    """生成中英双语对照论文基准的 Step 1 审计与复现报告 Markdown。"""
    bm = report.get("paper_benchmarks", {})
    obs_sum = report.get("atlas_summary", {})
    var_sum = report.get("ensembl_audit", {})
    excl_rows = report.get("exclusion_audit", [])
    cov_sum = report.get("gene_coverage_summary", {})

    mean_cov_obs = cov_sum.get("mean_reported_fraction")
    mean_cov_str = f"{mean_cov_obs * 100:.2f}%" if mean_cov_obs is not None else "未扫描（使用了 `--skip-matrix-scan`）"
    age_min = obs_sum.get("age_days_min")
    age_max = obs_sum.get("age_days_max")
    age_range_str = f"{age_min:.0f} – {age_max:.0f} 天" if (age_min is not None and age_max is not None) else "未检测到有效培养天数"

    lines = [
        "# Step 1 审计与复现报告：元数据整理与共同特征空间核验",
        "",
        f"> **对应论文小节**: {report.get('methods_section', 'Metadata curation and harmonization of human neural organoid scRNA-seq datasets')}",
        f"> **输入数据文件**: `{report.get('h5ad_path')}` ({report.get('file_size_gb')} GB)",
        "",
        "---",
        "",
        "## 1. 复现结果与论文 Methods / 正文基准逐项对比",
        "",
        "| 核验维度 | 论文原文基准 (He et al., *Nature* 2024) | 本地实测结果 | 一致性说明 |",
        "| :--- | :--- | :--- | :--- |",
        f"| **细胞总数** | ~1,770,000（正文约 1.77M） | **{obs_sum.get('n_cells', 0):,}** | 核对最终质控与过滤后总细胞规模 |",
        f"| **数据集数量 (`dataset_id`)** | 36（25篇文献33个+3个未发表 / 正文34+2） | **{obs_sum.get('n_datasets', 'N/A')}** | 对应列 `{obs_sum.get('dataset_col')}` |",
        f"| **生物样本数 (`bio_sample`)** | 跨数据集多时间点样本 | **{obs_sum.get('n_bio_samples', 'N/A')}** | 对应列 `{obs_sum.get('bio_sample_col')}` |",
        f"| **批次数 (`id+bio+tech`)** | 396 个独立批次 (Methods Sec. 4) | **{obs_sum.get('n_batch_combinations', 'N/A')}** | 统计 `(dataset_id, bio_sample, tech_sample)` 唯一组合数 |",
        f"| **培养方案数 (`protocol`)** | 26 种（3 种 unguided + 23 种 guided） | **{obs_sum.get('n_protocols', 'N/A')}** | 对应列 `{obs_sum.get('protocol_col')}` |",
        f"| **培养天数 (`organoid_age_days`)** | 7 – 450 天 | **{age_range_str}** | 对应列 `{obs_sum.get('age_col')}` |",
        f"| **共同基因特征空间维度** | 36,842（Ensembl r104 `protein_coding` + `lncRNA`） | **{obs_sum.get('n_vars', 0):,}** | Ensembl 104 交集率见第 3 节 |",
        f"| **单数据集平均基因检出率** | 平均 ~50%（缺测基因零填充） | **{mean_cov_str}** | 扫描矩阵 `{cov_sum.get('matrix_key_scanned') or 'N/A'}` |",
        "",
        "---",
        "",
        "## 2. `.h5ad` 表达矩阵结构探测（用于规划 Step 2 预处理起点）",
        "",
        "| 矩阵节点 | 存储格式 | 维度 `(cells × genes)` | 数据类型 | 非零值范围 | 是否为原始整数 Counts |",
        "| :--- | :--- | :--- | :--- | :--- | :--- |",
    ]
    for m_name, m_info in report.get("h5ad_structure", {}).get("matrices", {}).items():
        s_min = m_info.get("sample_min_nonzero")
        s_max = m_info.get("sample_max_nonzero")
        rng_str = f"[{s_min:.3g}, {s_max:.3g}]" if s_min is not None else "-"
        is_int = m_info.get("sample_is_integer_valued")
        int_str = "是 (Raw counts)" if is_int is True else ("否 (浮点/已归一化)" if is_int is False else "-")
        lines.append(
            f"| `{m_name}` | `{m_info.get('encoding')}` | `{m_info.get('shape')}` | `{m_info.get('dtype')}` | {rng_str} | {int_str} |"
        )

    lines.extend(["", "---", "", "## 3. Ensembl Release 104 基因特征空间一致性核验", ""])
    if var_sum and var_sum.get("reference_available"):
        lines.extend(
            [
                f"- **Ensembl 104 参考总数 (`protein_coding` + `lncRNA`)**: `{var_sum.get('n_ref_genes', 0):,}`",
                f"- **`.h5ad` 中特征来源与总数**: `{var_sum.get('var_id_source')}` -> `{var_sum.get('n_var_genes', 0):,}`",
                f"- **精确交集基因数**: `{var_sum.get('n_overlap', 0):,}` （占图谱基因 `{var_sum.get('overlap_pct_of_var', 0):.2f}%`，占参考基因 `{var_sum.get('overlap_pct_of_ref', 0):.2f}%`）",
                f"- **命中基因生物型分布**: `{var_sum.get('overlap_biotype_counts')}`",
                f"- **图谱独有但未在 Ensembl 104 筛选集中的特征数**: `{var_sum.get('n_var_only', 0):,}`",
            ]
        )
    else:
        lines.append("- 未提供或跳过 Ensembl 104 参考表核验 (`--skip-ensembl`)。")

    lines.extend(
        [
            "",
            "---",
            "",
            "## 4. 六类非适用子集排除审计（验证公开图谱是否已洁净剔除）",
            "",
            "| 排除规则 | 原文参考文献 | 命中细胞数 | 占比 (%) | 命中的元数据列 | 示例取值 |",
            "| :--- | :--- |---:|---:| :--- | :--- |",
        ]
    )
    for row in excl_rows:
        lines.append(
            f"| `{row['rule_key']}` ({row['description']}) | refs. {row['paper_refs']} | {row['matched_cells']:,} | {row['matched_pct']:.4f}% | {row['matched_columns']} | {row['example_values']} |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 5. 本步骤输出文件清单",
            "",
            "- `data/interim/step01_curation/metadata_harmonized.parquet`: 全细胞标准化元数据表（供 Step 2+ 快速读取）。",
            "- `results/step01_curation/dataset_summary.csv`: 数据集级细胞数、样本数、培养方案与基因覆盖率汇总。",
            "- `results/step01_curation/sample_summary.csv`: 生物样本级（`bio_sample`）汇总表，用于复现 Fig. 1b。",
            "- `results/step01_curation/obs_column_audit.csv`: 原始 `obs` 全部元数据列缺失率与唯一值统计。",
            "- `results/step01_curation/exclusion_rules_audit.csv`: 6 类排除规则审计表。",
            "- `results/step01_curation/figures/fig1b_metadata_overview.{png,pdf}`: 原文 Fig. 1b 复现图。",
            "- `results/step01_curation/figures/step01_curation_diagnostics.{png,pdf}`: Step 1 覆盖率与时间分布诊断图。",
            "",
        ]
    )
    return "\n".join(lines)


def audit_and_harmonize_zenodo_h5ad(
    h5ad_path: Path | str,
    ref_genes_df: pd.DataFrame | None,
    config: dict[str, Any],
    paths: dict[str, Path],
    skip_matrix_scan: bool = False,
    matrix_key: str | None = None,
    chunk_size_override: int | None = None,
    logger: logging.Logger | None = None,
) -> dict[str, Any]:
    """
    对从 Zenodo 下载的 HNOCA `.h5ad` 执行全面、低内存占用的元数据整理与特征空间核验。
    """
    path = Path(h5ad_path)
    if not path.exists():
        raise FileNotFoundError(
            f"找不到目标 h5ad 文件: {path}\n请先运行 `--mode download` 下载 Zenodo 数据。"
        )

    if logger:
        logger.info("Step 1.1: 正在只读探测 .h5ad 底层结构: %s", path)
    structure = inspect_h5ad_structure(path)

    if logger:
        logger.info("Step 1.2: 通过 h5py + read_elem 仅加载 obs/var 元数据表（跳过大型 layers）...")
    obs, var = _read_h5ad_obs_var(path)

    curation_cfg = config.get("curation_rules", {})
    column_aliases = curation_cfg.get("column_aliases", {})
    exclusion_rules = curation_cfg.get("excluded_subsets", {})
    audit_cfg = config.get("audit", {})
    chunk_size = int(chunk_size_override or audit_cfg.get("chunk_size", 50000))

    std_obs, resolved_cols = standardize_metadata(obs, column_aliases)
    obs_audit_df = _audit_obs_columns(obs)
    obs_audit_df.to_csv(paths["results_dir"] / "obs_column_audit.csv", index=False, encoding="utf-8")

    # 6 类非适用子集核验
    _, excl_df = evaluate_exclusion_rules(obs, exclusion_rules, resolved_cols)
    excl_df.to_csv(paths["results_dir"] / "exclusion_rules_audit.csv", index=False, encoding="utf-8")

    # Ensembl 104 特征空间交叉核验
    var_ids, var_id_source = detect_var_ensembl_ids(var)
    ensembl_audit: dict[str, Any] = {
        "reference_available": ref_genes_df is not None and not ref_genes_df.empty,
        "var_id_source": var_id_source,
        "n_var_genes": int(len(var)),
    }
    if ref_genes_df is not None and not ref_genes_df.empty:
        use_symbol = var_id_source == "var.index_fallback_symbol"
        var_key_col = "gene_name" if use_symbol else "ensembl_id"
        var_clean = var_ids.astype(str).str.strip().str.upper()
        ref_clean = ref_genes_df[var_key_col].astype(str).str.strip().str.upper()

        var_set = set(var_clean)
        ref_set = set(ref_clean)
        overlap = var_set & ref_set

        overlap_biotypes = (
            ref_genes_df.loc[ref_clean.isin(overlap), "gene_biotype"]
            .value_counts()
            .to_dict()
        )
        ensembl_audit.update(
            {
                "match_key": var_key_col,
                "n_ref_genes": int(len(ref_genes_df)),
                "n_overlap": int(len(overlap)),
                "n_var_only": int(len(var_set - ref_set)),
                "n_ref_only": int(len(ref_set - var_set)),
                "overlap_pct_of_var": round(100.0 * len(overlap) / max(len(var_set), 1), 2),
                "overlap_pct_of_ref": round(100.0 * len(overlap) / max(len(ref_set), 1), 2),
                "overlap_biotype_counts": overlap_biotypes,
            }
        )
        overlap_df = pd.DataFrame(
            {
                "feature_id_cleaned": var_clean.to_numpy(),
                "original_var_index": var.index.astype(str).to_numpy(),
                "in_ensembl_104_target": var_clean.isin(ref_set).to_numpy(),
            }
        )
        overlap_df.to_csv(paths["results_dir"] / "ensembl_gene_overlap.csv", index=False, encoding="utf-8")

    # 保存全细胞标准化元数据为 Parquet（快速、体积小、适合后续步骤直接读取）
    parquet_path = paths["interim_dir"] / "metadata_harmonized.parquet"
    std_to_save = std_obs.copy()
    std_to_save.insert(0, "cell_barcode", obs.index.astype(str))
    for col in std_to_save.columns:
        if col != "organoid_age_days":
            std_to_save[col] = std_to_save[col].astype("string")
    std_to_save.to_parquet(parquet_path, index=False)

    # 流式扫描表达矩阵统计各数据集基因覆盖率
    selected_matrix = None if skip_matrix_scan else _select_matrix_key_for_scan(structure, len(obs), user_key=matrix_key)
    cov_df = pd.DataFrame()
    gene_cov_summary: dict[str, Any] = {"matrix_key_scanned": selected_matrix}
    if selected_matrix is not None:
        ds_labels = std_obs["dataset_id"].astype("string").fillna("Unknown").astype(str).to_numpy()
        cov_df = compute_per_dataset_gene_coverage_streaming(
            h5ad_path=path,
            dataset_labels=ds_labels,
            matrix_key=selected_matrix,
            chunk_size=chunk_size,
            logger=logger,
        )
        gene_cov_summary.update(
            {
                "mean_reported_fraction": float(cov_df["reported_gene_fraction"].mean()),
                "median_reported_fraction": float(cov_df["reported_gene_fraction"].median()),
                "min_reported_fraction": float(cov_df["reported_gene_fraction"].min()),
                "max_reported_fraction": float(cov_df["reported_gene_fraction"].max()),
            }
        )

    # 聚合形成样本级 (sample_summary) 与数据集级 (dataset_summary) 统计表
    work_df = std_obs.copy()
    work_df["dataset_id"] = work_df["dataset_id"].astype("string").fillna("Unknown").astype(str)
    if work_df["bio_sample"].isna().all():
        work_df["bio_sample_eff"] = (
            work_df["tech_sample"].astype("string").fillna(work_df["dataset_id"].astype("string")).astype(str)
        )
    else:
        work_df["bio_sample_eff"] = (
            work_df["bio_sample"].astype("string").fillna(work_df["dataset_id"].astype("string")).astype(str)
        )

    sample_df = (
        work_df.groupby(["dataset_id", "bio_sample_eff"], observed=True, dropna=False)
        .agg(
            n_cells=("dataset_id", "size"),
            organoid_age_days=("organoid_age_days", "median"),
            assay=("assay", _first_mode),
            protocol=("protocol", _first_mode),
            protocol_type=("protocol_type", _first_mode),
            publication=("publication", _first_mode),
        )
        .reset_index()
        .rename(columns={"bio_sample_eff": "bio_sample"})
    )
    sample_df.to_csv(paths["results_dir"] / "sample_summary.csv", index=False, encoding="utf-8")

    dataset_df = (
        work_df.groupby("dataset_id", observed=True, dropna=False)
        .agg(
            n_cells=("dataset_id", "size"),
            n_bio_samples=("bio_sample_eff", "nunique"),
            n_batches=("batch_covariate", "nunique"),
            age_min_days=("organoid_age_days", "min"),
            age_max_days=("organoid_age_days", "max"),
            age_median_days=("organoid_age_days", "median"),
            assay=("assay", _first_mode),
            protocol=("protocol", _first_mode),
            protocol_type=("protocol_type", _first_mode),
            publication=("publication", _first_mode),
        )
        .reset_index()
    )
    if not cov_df.empty:
        dataset_df = dataset_df.merge(
            cov_df[["dataset_id", "n_genes_reported", "n_genes_matrix", "reported_gene_fraction"]],
            on="dataset_id",
            how="left",
        )
    dataset_df = dataset_df.sort_values("n_cells", ascending=False)
    dataset_df.to_csv(paths["results_dir"] / "dataset_summary.csv", index=False, encoding="utf-8")

    # 汇总关键规模指标对比原文基准
    valid_ages = std_obs["organoid_age_days"].dropna()
    atlas_summary = {
        "n_cells": int(len(obs)),
        "n_vars": int(len(var)),
        "n_obs_columns": int(len(obs.columns)),
        "n_datasets": int(work_df["dataset_id"].nunique()),
        "n_bio_samples": int(work_df["bio_sample_eff"].nunique()),
        "n_batch_combinations": int(work_df["batch_covariate"].nunique()),
        "n_protocols": int(std_obs["protocol"].dropna().nunique()) if not std_obs["protocol"].isna().all() else None,
        "n_assays": int(std_obs["assay"].dropna().nunique()) if not std_obs["assay"].isna().all() else None,
        "age_days_min": float(valid_ages.min()) if not valid_ages.empty else None,
        "age_days_max": float(valid_ages.max()) if not valid_ages.empty else None,
        "dataset_col": resolved_cols.get("dataset_id"),
        "bio_sample_col": resolved_cols.get("bio_sample"),
        "protocol_col": resolved_cols.get("protocol"),
        "age_col": resolved_cols.get("organoid_age_days"),
    }

    report = {
        "methods_section": config.get("project", {}).get("methods_section"),
        "h5ad_path": str(path),
        "file_size_gb": structure.get("file_size_gb"),
        "paper_benchmarks": config.get("paper_benchmarks", {}),
        "resolved_columns": resolved_cols,
        "atlas_summary": atlas_summary,
        "h5ad_structure": structure,
        "ensembl_audit": ensembl_audit,
        "gene_coverage_summary": gene_cov_summary,
        "exclusion_audit": excl_df.to_dict(orient="records"),
    }
    save_json(report, paths["results_dir"] / "step01_audit_report.json")
    md_text = _format_audit_markdown(report)
    save_markdown(md_text, paths["results_dir"] / "step01_audit_report.md")

    # 绘制 Fig. 1b 复现图与 Step 1 质控诊断图
    fig1b_paths = plot_fig1b_metadata_overview(
        sample_df=sample_df,
        out_prefix=paths["figures_dir"] / "fig1b_metadata_overview",
        logger=logger,
    )
    diag_paths = plot_curation_diagnostics(
        dataset_df=dataset_df,
        sample_df=sample_df,
        out_prefix=paths["figures_dir"] / "step01_curation_diagnostics",
        paper_gene_cov=float(config.get("paper_benchmarks", {}).get("mean_gene_coverage_per_dataset", 0.50)),
        age_bins=audit_cfg.get("age_bins_paper"),
        logger=logger,
    )
    report["figures"] = [str(p) for p in (fig1b_paths + diag_paths)]

    if logger:
        logger.info("Step 1 审计与核验完成！核心报告已保存至: %s", paths["results_dir"] / "step01_audit_report.md")
    return report
