"""
数据处理模块 (`code.data`)
=========================

对应论文 Methods Section 1–2：
- Section 1 (`download_hnoca.py`, `ensembl_reference.py`, `curation.py`):
  Zenodo / Ensembl 数据获取、元数据标准化、6 类非适用子集过滤与特征空间统一。
- Section 2 (`preprocessing.py`):
  流式细胞质控、10x 3' v3 双峰检测、Smart-seq2 基因长度归一化、CPM-log1p、
  双遍流式 Seurat v3 高变基因筛选、稀疏 PCA、余弦 30-NN、UMAP 与 Leiden 聚类。
"""

from .curation import (
    align_to_ensembl_feature_space,
    audit_and_harmonize_zenodo_h5ad,
    compute_per_dataset_gene_coverage_streaming,
    detect_var_ensembl_ids,
    evaluate_exclusion_rules,
    filter_non_applicable_subsets,
    harmonize_raw_datasets,
    inspect_h5ad_structure,
    resolve_obs_columns,
    standardize_metadata,
)
from .download_hnoca import (
    compute_md5,
    download_ensembl_gtf,
    download_file_resumable,
    download_zenodo_files,
    fetch_zenodo_manifest,
    format_zenodo_manifest_table,
)
from .ensembl_reference import (
    build_synthetic_ensembl_table,
    parse_ensembl_gtf_genes,
)
from .preprocessing import (
    compute_hvg_seurat_v3_streaming,
    compute_qc_and_batch_moments_streaming,
    detect_bimodal_valley_10x_v3,
    evaluate_qc_filtering_rules,
    extract_hvg_and_lognorm_streaming,
    finalize_step02_report_and_plots,
    normalize_smartseq2_gene_length,
    run_pca_knn_umap_leiden,
    run_step02_qc_and_hvg,
)

__all__ = [
    "fetch_zenodo_manifest",
    "format_zenodo_manifest_table",
    "compute_md5",
    "download_file_resumable",
    "download_zenodo_files",
    "download_ensembl_gtf",
    "parse_ensembl_gtf_genes",
    "build_synthetic_ensembl_table",
    "resolve_obs_columns",
    "detect_var_ensembl_ids",
    "standardize_metadata",
    "evaluate_exclusion_rules",
    "filter_non_applicable_subsets",
    "align_to_ensembl_feature_space",
    "harmonize_raw_datasets",
    "inspect_h5ad_structure",
    "compute_per_dataset_gene_coverage_streaming",
    "audit_and_harmonize_zenodo_h5ad",
    "detect_bimodal_valley_10x_v3",
    "normalize_smartseq2_gene_length",
    "compute_qc_and_batch_moments_streaming",
    "evaluate_qc_filtering_rules",
    "compute_hvg_seurat_v3_streaming",
    "extract_hvg_and_lognorm_streaming",
    "run_pca_knn_umap_leiden",
    "run_step02_qc_and_hvg",
    "finalize_step02_report_and_plots",
]
