# `code/envs/` 环境配置目录说明

本目录用于管理在 **WSL / Ubuntu（NVIDIA RTX 5090）** 上复现 HNOCA 各步骤所需的 Python 环境依赖文件，确保计算环境可复现。

## 文件清单

| 文件名 | 用途说明 |
| :--- | :--- |
| `requirements_step01.txt` | Step 1（数据下载、Ensembl 104 注释解析、HDF5 流式审计、Fig. 1b 复现绘图）所需的最小稳定依赖列表，基于纯 Python 轮子，不依赖 GPU 或特定编译环境。 |
| `requirements_step02.txt` | Step 2（`scanpy` 预处理、`scikit-misc` LOESS 回归拟合 Seurat v3 方差、`scikit-learn` 高斯混合双峰检测、`pynndescent` 余弦 kNN、`umap-learn` 降维及 `igraph` + `leidenalg` 社区聚类）所需依赖。 |

## WSL / Ubuntu 环境安装步骤

推荐在 WSL / Ubuntu 终端中使用 Python 3.11 创建并持续增量安装到同一 `hnoca` Conda 环境：

```bash
# 1. 创建并激活环境（若 Step 1 已创建可直接 activate）
conda create -n hnoca python=3.11 -y
conda activate hnoca

# 2. 安装 Step 1 基础依赖
pip install -r code/envs/requirements_step01.txt

# 3. 增量安装 Step 2 预处理与图聚类依赖
pip install -r code/envs/requirements_step02.txt
```

## 关于后续步骤、WSL2 内存与 RTX 5090 GPU 的说明

- **Step 1–2 主要运行于 CPU（流式低内存设计）**：Step 2 通过双遍流式读取与 HDF5 直接分块写盘，峰值内存可控制在 **~8–15 GB** 以内，在 WSL2 (`memory=40GB, swap=24GB`) 上可稳定运行。
- **后续步骤（Step 3–6: `snapseed` / `scPoli` / `scVI` / `moscot`）将充分调用 RTX 5090 GPU**：
  - RTX 5090 属于 NVIDIA Blackwell 架构（Compute Capability `sm_120`），后续安装深度学习环境时需在 WSL2 Ubuntu 中匹配 **CUDA 12.8+ 与支持 `sm_120` 的 PyTorch 2.7+**（WSL2 直接透传宿主机显卡驱动，无需在 Ubuntu 内额外安装 NVIDIA 驱动）。
  - 在 **WSL / Ubuntu** 下，可按需选装 Linux 版 **RAPIDS `rapids-singlecell` / `cuML`**（Step 2 已支持 `--backend rapids`，未安装时自动无缝回退至 `PyNNDescent` + `igraph` CPU 管线）。
- **WSL2 内存与磁盘建议**：
  - 建议将项目与 `data/` 存放在 WSL2 原生 ext4 文件系统（例如 `~/genomeAnalysis/project`），避免 `/mnt/c/` 的 9P 跨系统挂载拖慢大文件读写速度。
