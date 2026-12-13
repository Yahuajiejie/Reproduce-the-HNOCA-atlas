# `code/utils/` 通用工具目录说明

本目录存放各复现阶段复用的底层基础设施与可视化辅助模块。

## 模块清单

| 文件名 | 核心功能 | 主要公开函数 |
| :--- | :--- | :--- |
| `__init__.py` | 包导出入口 | 导出所有 I/O 与 Step 1–2 绘图接口 |
| `io_utils.py` | 跨平台路径解析、YAML 加载、UTF-8 双通道日志、JSON/Markdown 持久化 | `get_project_root`, `load_yaml_config`, `resolve_project_paths`, `setup_logger`, `save_json`, `save_markdown` |
| `plotting_step01.py` | 复现原文 Fig. 1b 元数据气泡总览图及 Step 1 质控覆盖率诊断图（双导出 PNG + PDF） | `plot_fig1b_metadata_overview`, `plot_curation_diagnostics` |
| `plotting_step02.py` | 绘制 Step 2 QC 与 `10x 3' v3` 双峰诊断图、Seurat v3 HVG + PCA 碎石图，并复现 Extended Data Fig. 1a 非整合 UMAP 四联图（百万级散点栅格化导出 PNG + PDF） | `plot_step02_qc_diagnostics`, `plot_step02_hvg_and_pca`, `plot_step02_unintegrated_umap` |

## 工程设计要点

- **UTF-8 全链路保障**：所有文本 I/O 与 Logger 强制 `encoding="utf-8"`，并在初始化阶段尝试配置 `sys.stdout` 为 UTF-8，确保 WSL / Ubuntu 终端下中文日志与报告无乱码。
- **无图形界面与百万点高性能出图**：强制使用 Matplotlib `Agg` 后端与 Linux 原生字体；百万细胞直方图先经 NumPy 分箱再绘制，百万点 UMAP 启用 `rasterized=True` 并打乱绘制顺序，避免点覆盖偏倚与 PDF 体积膨胀。
