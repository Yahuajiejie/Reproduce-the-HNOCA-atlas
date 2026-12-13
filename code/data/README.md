# `code/data/` 数据获取与预处理模块说明

本目录承载 HNOCA 复现流水线中数据获取、整理清洗与大规模预处理核心代码（对应论文 Methods 第 1–2 节）。

## 模块清单

| 文件名 | 对应章节 | 核心功能与主要接口 |
| :--- | :--- | :--- |
| `__init__.py` | - | 包导出入口，汇总 Step 1 与 Step 2 全部数据接口 |
| `download_hnoca.py` | Methods Sec. 1 | Zenodo (`10.5281/zenodo.11203684`) 清单获取、`aria2c`/HTTP `Range` 断点续传下载与 MD5 校验、Ensembl 104 GTF 下载 |
| `ensembl_reference.py` | Methods Sec. 1 | 流式解析 `Homo_sapiens.GRCh38.104.gtf.gz` 提取 36,842 个 `protein_coding` + `lncRNA` 基因 |
| `curation.py` | Methods Sec. 1 | 原始多研究集成、6 类非适用子集过滤、稀疏零填充特征对齐及 Zenodo `.h5ad` 流式结构核验 |
| `preprocessing.py` | Methods Sec. 2 | 流式全细胞 QC 指标统计、10x 3' v3 高斯双峰检测、Smart-seq2 基因长度归一化、CPM-log1p 核验、双遍流式 `Seurat v3` 批次感知 3,000 HVG、HDF5 分块写入紧凑 `.h5ad`、稀疏 PCA (50D)、30-NN (`cosine`)、非整合 UMAP 与 Leiden (`res=1` / `res=80`) |

## 技术亮点与内存安全设计（针对 WSL2 40 GB RAM）

1. **绕开全量层预读**：通过 `h5py` + `anndata.io.read_elem` 按节点抽取 `/obs` 与 `/var`，避免 `backed="r"` 强行加载 29.2 GiB `layers/counts_lengthnorm`。
2. **向量化双遍流式 Seurat v3**：采用稀疏批次指示矩阵乘法 (`B @ chunk_csr`) 在单遍扫描中完成全部 303 个批次 × 36,842 个基因的均值/方差与截断矩累计，无 Python 批次循环，峰值内存控制在数 GB。
3. **HDF5 可扩展直写与及时释放**：通过 `h5py` resizable dataset 分块直写 `/X` 与 `/layers/counts_lengthnorm`；进入图计算前完成 50 维 PCA 后即刻 `del` 释放表达矩阵，将邻接图、UMAP 与 Leiden 聚类压在 1–4 GB 内存内运行。
