# `code/envs/` 环境配置目录说明

本目录用于管理在 **Windows（RTX 5090）** 上复现 HNOCA 各步骤所需的 Python 环境依赖文件，确保计算环境可复现。

## 文件清单

| 文件名 | 用途说明 |
| :--- | :--- |
| `requirements_step01.txt` | Step 1（数据下载、Ensembl 104 注释解析、HDF5 流式审计、Fig. 1b 复现绘图）所需的最小稳定依赖列表，全部提供原生 Windows 预编译 wheel，不依赖 GPU 或 Linux 专用编译库。 |

## Windows（RTX 5090）环境安装步骤

推荐在 Windows PowerShell 或 Anaconda Prompt 中使用 Python 3.11 创建独立 Conda 环境：

```powershell
# 1. 创建并激活环境
conda create -n hnoca python=3.11 -y
conda activate hnoca

# 2. 升级 pip（可选但推荐）
python -m pip install --upgrade pip

# 3. 安装 Step 1 依赖
pip install -r code\envs\requirements_step01.txt
```

## 关于后续步骤与 RTX 5090 GPU 的提前说明

- **Step 1 仅在 CPU 上运行**：依赖 `h5py` / `anndata` 流式读取和 `pandas` / `matplotlib` 汇总绘图，不需要 CUDA 或 PyTorch。
- **后续步骤（Step 3–6: `snapseed` / `scPoli` / `scVI` / `moscot`）将调用 RTX 5090 GPU**：
  - RTX 5090 属于 NVIDIA Blackwell 架构（Compute Capability `sm_120`），后续安装深度学习环境时需匹配 **CUDA 12.8+ 与 PyTorch 2.7+（支持 `sm_120` 的版本）**。
  - 原文中部分图邻接加速步骤提及 RAPIDS `cuML`；由于 RAPIDS 官方仅原生支持 Linux，若后续要在 Windows 5090 上使用 GPU 加速 kNN，可在 **WSL2 Ubuntu** 下安装 RAPIDS，或在原生 Windows 下自动回退至 `PyNNDescent`（原文 Methods 第 9 节明确支持 `PyNNDescent` 作为替代后端）。
