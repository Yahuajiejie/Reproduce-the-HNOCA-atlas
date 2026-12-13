#!/usr/bin/env bash
# ==============================================================================
# Step 2 Linux / WSL Ubuntu 封装脚本：HNOCA 预处理、HVG 筛选与非整合基线嵌入
# 对应 He et al. (Nature, 2024) Methods 第二小节：
#   Preprocessing of the HNOCA scRNA-seq data
#
# 使用示例：
#   ./code/scripts/step02_preprocessing/run_step02.sh --mode self_test
#   ./code/scripts/step02_preprocessing/run_step02.sh --mode qc_and_hvg
#   ./code/scripts/step02_preprocessing/run_step02.sh --mode embed_and_cluster
#   ./code/scripts/step02_preprocessing/run_step02.sh --mode all
# ==============================================================================

set -euo pipefail

export PYTHONUTF8=1
export LC_ALL="${LC_ALL:-C.UTF-8}"
export LANG="${LANG:-C.UTF-8}"

MODE="all"
CONDA_ENV="hnoca"
CONFIG="code/config/step02_preprocessing.yaml"
H5AD_PATH=""
BACKEND="auto"
CHUNK_SIZE=""
APPLY_QC_FILTER=false
SKIP_LEIDEN80=false

usage() {
    cat <<'EOF'
用法: run_step02.sh [选项]

选项:
  -m, --mode <模式>         执行模式: self_test | qc_and_hvg | embed_and_cluster | all (默认: all)
  -e, --conda-env <环境名>  Conda 环境名 (默认: hnoca；设为 none 则使用当前 PATH python)
  -c, --config <路径>       YAML 配置文件路径 (默认: code/config/step02_preprocessing.yaml)
      --h5ad-path <路径>    覆盖输入 .h5ad 路径
      --backend <后端>      图计算后端: auto | cpu | rapids (默认: auto)
      --chunk-size <整数>   流式扫描分块大小 (默认读取 YAML 中 25000)
      --apply-qc-filter     启用主动硬剔除 QC 异常细胞（仅针对未清洗原始数据）
      --skip-leiden80       跳过细粒度 resolution=80 Leiden 聚类
  -h, --help                显示本帮助信息
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        -m|--mode)
            [[ $# -lt 2 ]] && { echo "[Error] $1 需要参数值" >&2; exit 1; }
            MODE="$2"
            shift 2
            ;;
        -e|--conda-env)
            [[ $# -lt 2 ]] && { echo "[Error] $1 需要参数值" >&2; exit 1; }
            CONDA_ENV="$2"
            shift 2
            ;;
        -c|--config)
            [[ $# -lt 2 ]] && { echo "[Error] $1 需要参数值" >&2; exit 1; }
            CONFIG="$2"
            shift 2
            ;;
        --h5ad-path)
            [[ $# -lt 2 ]] && { echo "[Error] $1 需要参数值" >&2; exit 1; }
            H5AD_PATH="$2"
            shift 2
            ;;
        --backend)
            [[ $# -lt 2 ]] && { echo "[Error] $1 需要参数值" >&2; exit 1; }
            BACKEND="$2"
            shift 2
            ;;
        --chunk-size)
            [[ $# -lt 2 ]] && { echo "[Error] $1 需要参数值" >&2; exit 1; }
            CHUNK_SIZE="$2"
            shift 2
            ;;
        --apply-qc-filter)
            APPLY_QC_FILTER=true
            shift
            ;;
        --skip-leiden80)
            SKIP_LEIDEN80=true
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "[Error] 未知参数: $1" >&2
            usage >&2
            exit 1
            ;;
    esac
done

case "${MODE}" in
    self_test|qc_and_hvg|embed_and_cluster|all)
        ;;
    *)
        echo "[Error] 不支持的 --mode 值: '${MODE}'" >&2
        echo "允许值: self_test, qc_and_hvg, embed_and_cluster, all" >&2
        exit 1
        ;;
esac

case "${BACKEND}" in
    auto|cpu|rapids)
        ;;
    *)
        echo "[Error] 不支持的 --backend 值: '${BACKEND}' (允许值: auto, cpu, rapids)" >&2
        exit 1
        ;;
esac

# 自动定位项目根目录 (GenomeAnalysis/)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"
cd "${PROJECT_ROOT}"

PY_SCRIPT="code/scripts/step02_preprocessing/run_step02.py"
PY_ARGS=("${PY_SCRIPT}" "--config" "${CONFIG}" "--mode" "${MODE}" "--backend" "${BACKEND}")

if [[ -n "${H5AD_PATH}" ]]; then
    PY_ARGS+=("--h5ad-path" "${H5AD_PATH}")
fi
if [[ -n "${CHUNK_SIZE}" ]]; then
    PY_ARGS+=("--chunk-size" "${CHUNK_SIZE}")
fi
if [[ "${APPLY_QC_FILTER}" == true ]]; then
    PY_ARGS+=("--apply-qc-filter")
fi
if [[ "${SKIP_LEIDEN80}" == true ]]; then
    PY_ARGS+=("--skip-leiden80")
fi

echo "============================================================"
echo " HNOCA Step 2: Preprocessing, Seurat v3 HVG & Baseline UMAP"
echo " Project Root : ${PROJECT_ROOT}"
echo " Mode         : ${MODE}"
echo " Backend      : ${BACKEND}"
echo " Conda Env    : ${CONDA_ENV}"
echo "============================================================"

if [[ -n "${CONDA_ENV}" && "${CONDA_ENV}" != "none" && "${CONDA_DEFAULT_ENV:-}" != "${CONDA_ENV}" ]] && command -v conda >/dev/null 2>&1; then
    echo "[Info] 使用 conda run -n ${CONDA_ENV} 启动 Python..."
    conda run --no-capture-output -n "${CONDA_ENV}" python "${PY_ARGS[@]}"
else
    PYTHON_BIN="python"
    if ! command -v python >/dev/null 2>&1; then
        PYTHON_BIN="python3"
    fi
    echo "[Info] 使用当前环境 ${PYTHON_BIN} 执行..."
    "${PYTHON_BIN}" "${PY_ARGS[@]}"
fi

echo ""
echo "[Done] Step 2 (${MODE}) 运行成功！"
if [[ "${MODE}" == "embed_and_cluster" || "${MODE}" == "all" ]]; then
    echo "  - 预处理报告  : ${PROJECT_ROOT}/results/step02_preprocessing/step02_preprocessing_report.md"
    echo "  - HVG 紧凑数据: ${PROJECT_ROOT}/data/interim/step02_preprocessing/hnoca_step02_hvg3000.h5ad"
    echo "  - 诊断与图件  : ${PROJECT_ROOT}/results/step02_preprocessing/figures/"
fi
