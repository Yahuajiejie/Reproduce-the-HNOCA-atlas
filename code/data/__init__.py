"""
数据处理模块 (`code.data`)
=========================

对应论文 Methods Section 1 (*Metadata curation and harmonization of human neural organoid scRNA-seq datasets*)：
- `download_hnoca.py`: 查询 Zenodo 记录 (DOI: 10.5281/zenodo.11203684) 清单，支持断点续传下载与 MD5 校验，同时下载 Ensembl release 104 基因注释 GTF。
- `ensembl_reference.py`: 流式解析 Ensembl release 104 GTF，提取 `protein_coding` 与 `lncRNA` 基因，构建统一特征空间基准表。
- `curation.py`: 实现原始多数据集整合流水线（元数据标准化、6 类非适用子集过滤、稀疏零填充对齐统一基因空间）及针对 Zenodo HNOCA `.h5ad` 的低内存流式审计与核验。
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
]
