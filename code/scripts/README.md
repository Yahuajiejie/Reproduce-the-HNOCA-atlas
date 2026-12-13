# `code/scripts/` 分步执行脚本目录说明

本目录按论文 *Methods* 小节顺序组织可执行流水线，每一步独占一个子目录，包含 Python 主脚本、Windows PowerShell 封装脚本及该步的独立 `README.md`。

## 复现步骤总览

| 步骤目录 | 对应论文 Methods 小节 | 状态 |
| :--- | :--- | :--- |
| `step01_metadata_curation/` | *Metadata curation and harmonization of human neural organoid scRNA-seq datasets* | **已完成** |
| `step02_preprocessing/` *(规划中)* | *Preprocessing of the HNOCA scRNA-seq data* | 待开始 |
| `step03_snapseed_annotation/` *(规划中)* | *Hierarchical auto-annotation with snapseed* | 待开始 |
| `step04_scpoli_integration/` *(规划中)* | *Label-aware data integration with scPoli* & *Benchmark of data integration methods* | 待开始 |
| `step05_pseudotime/` *(规划中)* | *Pseudotime inference* | 待开始 |
| `step06_primary_mapping/` *(规划中)* | *Preprocessing of primary brain atlas* ~ *Presence scores* | 待开始 |
| `step07_fidelity_and_stress/` *(规划中)* | *DE analysis*, *Transcriptomic similarity & glycolysis stress*, *Telencephalic heterogeneity* | 待开始 |
