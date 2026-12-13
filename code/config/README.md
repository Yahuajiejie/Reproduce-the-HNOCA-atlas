# `code/config/` 配置目录说明

本目录用于存放各分析步骤的参数与规则配置文件（YAML 格式），确保实验参数与分析逻辑分离、参数可溯源、助教可直接核对复现细节。

## 文件清单

| 文件名 | 用途说明 | 对应的文献章节 |
| :--- | :--- | :--- |
| `step01_curation.yaml` | Step 1 全局配置：定义项目路径、Zenodo 记录信息（`10.5281/zenodo.11203684`）、Ensembl release 104 下载地址与允许基因生物型（`protein_coding` / `lncRNA`）、6 类非适用子集过滤规则、标准化元数据列名别名表，以及大矩阵流式扫描分块大小与论文对照基准指标。 | Methods Section 1: *Metadata curation and harmonization of human neural organoid scRNA-seq datasets* |
| `step02_preprocessing.yaml` | Step 2 全局配置：基于 Step 1 审计确定的精准列名（`id`、`bio_sample`、`assay_sc`、`assay_type_differentiation`、`layers/counts_lengthnorm` 等），定义细胞质控阈值（`min_genes=200`、`z=±1.96`、`10x 3' v3` 双峰谷底）、CPM 归一化（`1,000,000` + `log1p`）、`seurat_v3` 3,000 高变基因筛选（`batch_key='bio_sample'`）、50 维 PCA、30-NN (`cosine`)、UMAP 与双分辨率 Leiden 聚类（`1.0` 与 `80.0`）参数。 | Methods Section 2: *Preprocessing of the HNOCA scRNA-seq data* |

## 如何修改与自定义

1. **切换下载文件（Step 1）**：默认在 `zenodo.default_files` 中指定 `hnoca_cleanedmeta.h5ad`。如需下载 Zenodo 记录中的全部文件或特定文件，可修改该列表，或在执行命令行时传入 `--zenodo-files ALL`。
2. **启用硬质控过滤（Step 2）**：针对已公开清洗的 `hnoca_cleanedmeta.h5ad`，`qc.apply_secondary_qc_filter` 默认设为 `false`（仅审计阈值、避免对已清洗数据的正态尾部二次误删）；若对未经 QC 的原始数据跑 Step 2，可在配置中改为 `true` 或在 CLI 中追加 `--apply-qc-filter`。
3. **调整流式分块大小**：若内存紧张，可将 `chunk_size` 从 `25000` 调小（如 `15000`），以进一步降低扫描 39.2 亿非零元矩阵时的峰值内存占用。
