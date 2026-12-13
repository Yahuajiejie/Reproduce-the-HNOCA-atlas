# HNOCA 复现与创新分析代码库 (`code/`)

本项目为《基因组学数据分析》课程大作业代码仓库，围绕以下核心科学问题展开研究：
1. **轨迹偏离关键节点**：不同培养方案诱导的人脑神经类器官在细胞命运分化轨迹上偏离真实胎儿大脑的关键节点在哪里？
2. **代谢应激伪影混淆度**：体外培养诱导的细胞代谢应激伪影对发育分型及转录组保真度造成了多大程度的混淆？

**基准文献**：He, Dony, Fleck, Camp, Theis, Treutlein *et al.*, *An integrated transcriptomic cell atlas of human neural organoids*, **Nature** 635, 690–697 (2024).
**公开数据源**：Zenodo DOI `10.5281/zenodo.11203684`（含 `hnoca_cleanedmeta.h5ad` 等）。

---

## 目录架构

```text
code/
├── README.md                     # 本文件：总览架构、设计规范与复现路线
├── __init__.py                   # Python 包标识（防止与标准库 `code` 模块命名冲突）
├── config/                       # 各步骤 YAML 参数与规则配置
│   ├── README.md
│   ├── step01_curation.yaml
│   └── step02_preprocessing.yaml
├── envs/                         # WSL / Ubuntu (RTX 5090) Conda/pip 环境依赖清单
│   ├── README.md
│   ├── requirements_step01.txt
│   └── requirements_step02.txt
├── data/                         # 数据下载、参考基因解析、元数据整理与流式预处理
│   ├── README.md
│   ├── __init__.py
│   ├── download_hnoca.py
│   ├── ensembl_reference.py
│   ├── curation.py
│   └── preprocessing.py
├── utils/                        # 跨平台 I/O、UTF-8 日志与科研绘图模块
│   ├── README.md
│   ├── __init__.py
│   ├── io_utils.py
│   ├── plotting_step01.py
│   └── plotting_step02.py
└── scripts/                      # 按 Methods 小节划分的端到端执行脚本
    ├── README.md
    ├── step01_metadata_curation/
    │   ├── README.md
    │   ├── run_step01.py
    │   └── run_step01.sh
    └── step02_preprocessing/
        ├── README.md
        ├── run_step02.py
        └── run_step02.sh
```

---

## 开发与复现规范

1. **目标运行环境**：所有计算与数据下载均面向 **WSL / Ubuntu + NVIDIA RTX 5090** 环境设计；脚本使用 `pathlib.Path`、UTF-8 I/O 及流式 HDF5 读取，避免大矩阵内存溢出或文件句柄残留。建议将大型 `.h5ad` 数据存放在 WSL2 原生 Linux 文件系统（如 `~/genomeAnalysis/project`）下而非 `/mnt/c/...` 跨系统挂载目录，以获得最佳 HDF5 吞吐性能。
2. **分小节渐进复现**：严格依照原文 *Methods* 小节逐节实现、逐节核验并与原文图表定量比较。
3. **文档与可追溯性**：每个子目录均配备 `README.md`，所有核心函数均附带中文注释与论文 Methods 对应引用，方便课程助教检查代码结构与生物信息学逻辑。
4. **代码原创性**：除合规调用公开科学计算库及作者发布的标准工具包（后续步骤如 `snapseed` / `HNOCA-tools`）外，全部数据处理与分析流程均依据论文算法描述独立编写实现。
