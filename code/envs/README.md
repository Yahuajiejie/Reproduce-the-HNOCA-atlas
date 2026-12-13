# `code/envs/` 环境配置目录说明

本目录用于管理在 **WSL / Ubuntu（NVIDIA RTX 5090）** 上复现 HNOCA 各步骤所需的 Python 环境依赖文件，确保计算环境可复现。

## 文件清单

| 文件名 | 用途说明 |
| :--- | :--- |
| `requirements_step01.txt` | Step 1（数据下载、Ensembl 104 注释解析、HDF5 流式审计、Fig. 1b 复现绘图）所需的最小稳定依赖列表，基于纯 Python 轮子，不依赖 GPU 或特定编译环境。 |

## WSL / Ubuntu 环境安装步骤

推荐在 WSL / Ubuntu 终端中使用 Python 3.11 创建独立 Conda（或 Mamba）环境：

```bash
# 1. 创建并激活环境
conda create -n hnoca python=3.11 -y
conda activate hnoca

# 2. 升级 pip（可选但推荐）
python -m pip install --upgrade pip

# 3. 安装 Step 1 依赖
pip install -r code/envs/requirements_step01.txt
```

## 关于后续步骤、WSL2 内存与 RTX 5090 GPU 的提前说明

- **Step 1 仅在 CPU 上运行**：依赖 `h5py` / `anndata` 流式读取和 `pandas` / `matplotlib` 汇总绘图，不需要 CUDA 或 PyTorch。
- **后续步骤（Step 3–6: `snapseed` / `scPoli` / `scVI` / `moscot`）将充分调用 RTX 5090 GPU**：
  - RTX 5090 属于 NVIDIA Blackwell 架构（Compute Capability `sm_120`），后续安装深度学习环境时需在 WSL2 Ubuntu 中匹配 **CUDA 12.8+ 与支持 `sm_120` 的 PyTorch 2.7+**（WSL2 直接透传宿主机显卡驱动，无需在 Ubuntu 内额外安装 NVIDIA 驱动）。
  - 在 **WSL / Ubuntu** 下，可原生安装 Linux 版 **RAPIDS `cuML` / `rapids-singlecell`**，用于复现原文 Methods 中提到的 GPU 加速 kNN 图构建与 Leiden 聚类（亦可无缝回退至 `PyNNDescent`）。
- **WSL2 内存与磁盘建议**：
  - 建议将项目与 `data/raw/` 存放在 WSL2 原生 ext4 文件系统（例如 `~/projects/GenomeAnalysis`），避免 `/mnt/c/` 的 9P 跨系统挂载拖拽大文件读写速度。
  - 若后续需要加载大型数据集，可在宿主机用户目录 `.wslconfig` 中适当提高 `memory=` 上限，确保 WSL2 拥有充足可用内存。
