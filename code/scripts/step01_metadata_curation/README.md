# Step 1 执行指南：元数据整理与特征空间统一

**对应原文 Methods 小节**：
> *Metadata curation and harmonization of human neural organoid scRNA-seq datasets*（He et al., *Nature* 2024）

## 1. 脚本清单

| 文件名 | 作用说明 |
| :--- | :--- |
| `run_step01.py` | Step 1 Python 主程序，集成清单探测、断点续传下载、Ensembl 104 GTF 解析、低内存 `.h5ad` 流式审计、原始数据拼接与 Fig. 1b 出图。 |
| `run_step01.sh` | Linux / WSL Ubuntu Bash 一键启动脚本，自动设置 UTF-8 环境、定位项目根目录并调度 Conda 环境执行。 |

---

## 2. 在 WSL / Ubuntu（RTX 5090）上的标准运行流程

请打开 WSL Ubuntu 终端，进入项目根目录 `GenomeAnalysis/`（推荐存放在 WSL 原生 Linux 文件系统下以加快 HDF5 读取速度）：

```bash
# 如首次使用，确保脚本具有可执行权限
chmod +x code/scripts/step01_metadata_curation/run_step01.sh
```

### 第 1 步：离线合成自测（无需联网或下载数据，验证环境与代码）
```bash
./code/scripts/step01_metadata_curation/run_step01.sh --mode self_test
```

### 第 2 步：查询 Zenodo 文件清单（`10.5281/zenodo.11203684`）
```bash
./code/scripts/step01_metadata_curation/run_step01.sh --mode list_zenodo
```
运行后会在 `data/raw/zenodo_11203684_manifest.json` 保存全部文件目录与精确大小。

### 第 3 步：下载公开数据与 Ensembl Release 104 注释
默认下载 `hnoca_cleanedmeta.h5ad` 与 `Homo_sapiens.GRCh38.104.gtf.gz`（支持断点续传与 MD5 校验）：
```bash
./code/scripts/step01_metadata_curation/run_step01.sh --mode download
```
> 若希望下载 Zenodo 中的其他文件，可追加参数 `--zenodo-files file1 file2` 或 `--zenodo-files ALL`。

### 第 4 步：执行元数据整理核验与 Fig. 1b 复现
```bash
./code/scripts/step01_metadata_curation/run_step01.sh --mode audit_h5ad
```
若需仅快速检查元数据和生成 Fig. 1b（暂时跳过百万细胞稀疏矩阵全扫描），可加 `--skip-matrix-scan`：
```bash
./code/scripts/step01_metadata_curation/run_step01.sh --mode audit_h5ad --skip-matrix-scan
```

---

## 3. 输出目录与核查对照指标

运行完成后，主要结果将输出至以下位置：

- **中间标准化产物**：`data/interim/step01_curation/`
  - `ensembl_r104_protein_coding_lncrna.tsv`：Ensembl 104 筛选后参考基因表（对标论文 **36,842** 个基因）。
  - `metadata_harmonized.parquet`：全图谱标准化细胞元数据（供 Step 2 质控直接调用）。
- **核心核验报表与图件**：`results/step01_curation/`
  - `step01_audit_report.md` / `.json`：包含与原文献逐项对比的汇总表及表达矩阵数值类型探测结果。
  - `dataset_summary.csv` / `sample_summary.csv`：数据集级（~36 个）与生物样本级统计表。
  - `exclusion_rules_audit.csv`：6 类非适用子集（疾病/突变、融合、原代胎儿、激素、神经诱导前、SHARE-seq）交叉检查结果。
  - `figures/fig1b_metadata_overview.{png,pdf}`：论文 **Fig. 1b** 复现图。
  - `figures/step01_curation_diagnostics.{png,pdf}`：基因空间覆盖率（对标论文均值 **50%**）、数据集规模与培养天数分布诊断图。
