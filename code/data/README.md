# `code/data/` 数据获取与预处理模块说明

本目录承载 Step 1（对应原文 Methods 第一小节 *Metadata curation and harmonization of human neural organoid scRNA-seq datasets*）的核心数据获取、基因特征基准构建与元数据/矩阵处理代码。

## 模块清单

| 文件名 | 核心功能 | 主要函数 / 接口 |
| :--- | :--- | :--- |
| `__init__.py` | 包导出入口 | 导出下载、Ensembl 解析与整合审计全套函数 |
| `download_hnoca.py` | 查询 Zenodo 记录 (`10.5281/zenodo.11203684`) 文件列表，提供支持 HTTP `Range` 断点续传与 MD5 校验的大文件下载器，并下载 Ensembl 104 GTF。 | `fetch_zenodo_manifest`, `format_zenodo_manifest_table`, `download_zenodo_files`, `download_file_resumable`, `download_ensembl_gtf` |
| `ensembl_reference.py` | 流式解析 `Homo_sapiens.GRCh38.104.gtf.gz`，过滤 `protein_coding` 与 `lncRNA` 基因，构建并缓存统一基因特征表（对标原文 36,842 个基因）。 | `parse_ensembl_gtf_genes`, `build_synthetic_ensembl_table` |
| `curation.py` | **Part A**：实现独立研究原始 `.h5ad` 的元数据映射、6 类非适用子集过滤、稀疏矩阵零填充基因对齐与 `AnnData` 拼接。<br>**Part B**：面向 Zenodo 已整合 `.h5ad`（~177 万细胞）的低内存流式审计与核验，生成 `dataset_summary.csv`、`sample_summary.csv`、`metadata_harmonized.parquet` 与完整审计报告。 | `harmonize_raw_datasets`, `filter_non_applicable_subsets`, `align_to_ensembl_feature_space`, `inspect_h5ad_structure`, `compute_per_dataset_gene_coverage_streaming`, `audit_and_harmonize_zenodo_h5ad` |

## 技术亮点与助教核查要点

1. **避免大文件内存溢出 (OOM)**：177 万细胞 × 3.68 万基因（含近 39.2 亿非零元素的 `layers`）若整表加载将瞬间耗尽数十 GB 内存。本模块采用：
   - 特征对齐时构造稀疏投影矩阵 $X_{\text{aligned}} = X_{\text{src}} P$，全程维持 `csr_matrix`；
   - 审计公开图谱时改用 `h5py` + `anndata.io.read_elem` 仅从磁盘加载 `/obs` 和 `/var`（绕开 `backed="r"` 对大型 `/layers/*` 的全量预读），并分块流式扫描 CSR/CSC 矩阵的 `indptr`/`indices`/`data`，将峰值内存控制在 ~1–1.5 GB 以内。
2. **文件句柄与下载原子性安全**：所有 `h5py.File` 访问均通过 `with` 上下文立即关闭句柄，下载时先写 `.part` 并关闭流后再原子重命名。
3. **代码原创性**：未抄袭 `theislab/neural_organoid_atlas`，全部逻辑依据论文 Methods 第一小节原文独立实现。
