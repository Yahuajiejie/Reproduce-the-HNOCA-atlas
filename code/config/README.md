# `code/config/` 配置目录说明

本目录用于存放各分析步骤的参数与规则配置文件（YAML 格式），确保实验参数与分析逻辑分离、参数可溯源、助教可直接核对复现细节。

## 文件清单

| 文件名 | 用途说明 | 对应的文献章节 |
| :--- | :--- | :--- |
| `step01_curation.yaml` | Step 1 全局配置：定义项目路径、Zenodo 记录信息（`10.5281/zenodo.11203684`）、Ensembl release 104 下载地址与允许基因生物型（`protein_coding` / `lncRNA`）、6 类非适用子集过滤规则、标准化元数据列名别名表，以及大矩阵流式扫描分块大小与论文对照基准指标。 | Methods Section 1: *Metadata curation and harmonization of human neural organoid scRNA-seq datasets* |

## 如何修改与自定义

1. **切换下载文件**：默认在 `zenodo.default_files` 中指定 `hnoca_cleanedmeta.h5ad`。如需下载 Zenodo 记录中的全部文件或特定文件，可修改该列表，或在执行命令行时传入 `--zenodo-files ALL`。
2. **补充元数据别名**：若从不同版本或原始发布库加载的数据列名有所差异，可在 `curation_rules.column_aliases` 中对应标准字段下补充候选列名（按优先级从高到低匹配）。
3. **调整流式分块大小**：在内存较紧张的机器上，可将 `audit.chunk_size` 从 `50000` 调小（如 `20000`），以进一步降低扫描 177 万细胞矩阵时的峰值内存占用。
