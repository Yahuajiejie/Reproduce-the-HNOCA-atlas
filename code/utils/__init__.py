"""
公用工具模块 (`code.utils`)
==========================

提供跨平台（重点面向 WSL / Ubuntu Linux）的路径解析、YAML 配置加载、双通道日志、
JSON/Markdown 安全读写，以及 Step 1–2 元数据与预处理可视化功能。
"""

from .io_utils import (
    get_project_root,
    load_yaml_config,
    resolve_project_paths,
    save_json,
    save_markdown,
    setup_logger,
)
from .plotting_step01 import (
    plot_curation_diagnostics,
    plot_fig1b_metadata_overview,
)
from .plotting_step02 import (
    plot_step02_hvg_and_pca,
    plot_step02_qc_diagnostics,
    plot_step02_unintegrated_umap,
)

__all__ = [
    "get_project_root",
    "load_yaml_config",
    "resolve_project_paths",
    "setup_logger",
    "save_json",
    "save_markdown",
    "plot_fig1b_metadata_overview",
    "plot_curation_diagnostics",
    "plot_step02_qc_diagnostics",
    "plot_step02_hvg_and_pca",
    "plot_step02_unintegrated_umap",
]
