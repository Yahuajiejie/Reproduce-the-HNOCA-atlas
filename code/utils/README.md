# `code/utils/` 通用工具目录说明

本目录存放各复现阶段复用的底层基础设施与可视化辅助模块。

## 模块清单

| 文件名 | 核心功能 | 主要公开函数 |
| :--- | :--- | :--- |
| `__init__.py` | 包导出入口 | 导出所有 I/O 与 Step 1 绘图接口 |
| `io_utils.py` | 跨平台路径解析、YAML 加载、UTF-8 双通道日志、JSON/Markdown 持久化 | `get_project_root`, `load_yaml_config`, `resolve_project_paths`, `setup_logger`, `save_json`, `save_markdown` |
| `plotting_step01.py` | 复现原文 Fig. 1b 元数据气泡总览图及 Step 1 质控覆盖率诊断图（双导出 PNG + PDF） | `plot_fig1b_metadata_overview`, `plot_curation_diagnostics` |

## 工程设计要点

- **Windows 兼容**：所有文本 I/O 与 Logger 强制 `encoding="utf-8"`，并在 PowerShell 运行时自动尝试配置 `sys.stdout` 为 UTF-8，避免中文日志及报告保存乱码。
- **无图形界面依赖**：`plotting_step01.py` 强制使用 Matplotlib `Agg` 后端，适合在 Windows 终端或后台批处理脚本中稳定出图。
