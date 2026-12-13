# Step 2 执行指南：HNOCA 单细胞转录组预处理与非整合基线

**对应原文 Methods 小节**：
> *Preprocessing of the HNOCA scRNA-seq data*（He et al., *Nature* 2024）

## 1. 脚本清单

| 文件名 | 作用说明 |
| :--- | :--- |
| `run_step02.py` | Step 2 Python 主程序，实现流式 QC 审计/过滤、`10x 3' v3` 双峰检测、Smart-seq2 长度归一化、CPM-log1p 核验、双遍流式 `Seurat v3` 3,000 HVG 筛选、50 维稀疏 PCA、30-NN (`cosine`)、非整合 UMAP 与双分辨率 Leiden (`res=1` / `res=80`) 聚类。 |
| `run_step02.sh` | Linux / WSL Ubuntu Bash 一键封装脚本，自动设置 UTF-8、定位项目根目录并调度 `hnoca` Conda 环境执行。 |

---

## 2. 在 WSL / Ubuntu（RTX 5090）上的标准运行流程

### 第 1 步：增量安装 Step 2 依赖
```bash
conda activate hnoca
pip install -r code/envs/requirements_step02.txt
chmod +x code/scripts/step02_preprocessing/run_step02.sh
```

### 第 2 步：离线合成自测（与 Scanpy 原生内存接口逐一对照）
```bash
./code/scripts/step02_preprocessing/run_step02.sh --mode self_test
```
确认日志最后输出 `SELF-TEST PASSED`。

### 第 3 步：运行全图谱预处理（推荐按阶段或直接一键运行）

可以一次性运行完整流程：
```bash
./code/scripts/step02_preprocessing/run_step02.sh --mode all
```
或者拆分为两步方便观察资源与阶段结果：
```bash
# 阶段 A: 流式 QC 审计 + 双遍 Seurat v3 HVG + 构造紧凑 3,000-HVG .h5ad
./code/scripts/step02_preprocessing/run_step02.sh --mode qc_and_hvg

# 阶段 B: 50D 稀疏 PCA + 30-NN (cosine) + 非整合 UMAP + Leiden (res=1, res=80)
./code/scripts/step02_preprocessing/run_step02.sh --mode embed_and_cluster
```

> **关于 `apply_secondary_qc_filter` 的重要说明**：
> `hnoca_cleanedmeta.h5ad` 已经过作者的一次 QC 过滤（保留 1,770,578 细胞）。本流水线默认在**审计模式**下逐条统计 `min_genes >= 200`、`|z| <= 1.96` 与 `10x 3' v3` 双峰比例，但不做二次删尾，从而严格保留全部 1,770,578 细胞；如果输入未经质控的原始拼接数据时，可追加 `--apply-qc-filter`。

---

## 3. 输出产物与论文核查基准

- **中间标准化数据集**：`data/interim/step02_preprocessing/`
  - `hnoca_step02_hvg3000.h5ad`：裁剪为 3,000 HVGs 的紧凑 `.h5ad`（含 `/X` `log1p(CPM)`、`/layers/counts_lengthnorm`、`obsm/X_pca`、`obsm/X_umap_unintegrated` 及 Leiden 聚类标签），供 Step 3–5 直接加载。
  - `step02_unintegrated_embeddings.parquet` / `X_pca_unintegrated.npy`：非整合嵌入与聚类结果独立导出。
- **统计报告与可视化**：`results/step02_preprocessing/`
  - `step02_preprocessing_report.md` / `.json`：汇总 QC 审计、HVG 与原存储集合重合率、各数据集 HVG 检出覆盖率（对标论文 **72%** 均值）、PCA 解释方差与 Leiden 簇数量。
  - `hvg_seurat_v3.csv` / `dataset_hvg_coverage.csv` / `v3_bimodal_diagnostics.csv` / `pca_variance_ratio.csv`。
  - `figures/step02_qc_diagnostics.{png,pdf}`：质控分布与双峰检验诊断图。
  - `figures/step02_hvg_and_pca.{png,pdf}`：Seurat v3 方差、72% HVG 覆盖率及 PCA 碎石图。
  - `figures/unintegrated_umap_extfig1a.{png,pdf}`：**Extended Data Fig. 1a** 非整合基线 UMAP 四联图复现。
