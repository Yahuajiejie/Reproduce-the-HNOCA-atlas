#!/usr/bin/env bash
# ==============================================================================
# Step 1 Linux/WSL Ubuntu 封装脚本：HNOCA 元数据整理、数据下载与流式核验
# 对应 He et al. (Nature, 2024) Methods 第一小节：
#   Metadata curation and harmonization of human neural organoid scRNA-seq datasets
#
# 使用示例：
#   ./code/scripts/step01_metadata_curation/run_step01.sh --mode self_test
#   ./code/scripts/step01_metadata_curation/run_step01.sh --mode list_zenodo
#   ./code/scripts/step01_metadata_curation/run_step01.sh --mode download
#   ./code/scripts/step01_metadata_curation/run_step01.sh --mode audit_h5ad
# ==============================================================================

set -euo pipefail

export PYTHONUTF8=1
export LC_ALL="${LC_ALL:-C.UTF-8}"
export LANG="${LANG:-C.UTF-8}"

MODE="audit_h5ad"
CONDA_ENV="hnoca"
CONFIG="code/config/step01_curation.yaml"
ZENODO_FILES=()
H5AD_PATH=""
RAW_MANIFEST=""
MATRIX_KEY=""
CHUNK_SIZE=""
SKIP_ENSEMBL=false
SKIP_MATRIX_SCAN=false
FORCE_REBUILD_ENSEMBL=false

usage() {
    cat <<'EOF'
用法: run_step01.sh [选项]

选项:
  -m, --mode <模式>         执行模式: list_zenodo | download | audit_h5ad | harmonize_raw | self_test | all (默认: audit_h5ad)
  -e, --conda-env <环境名>  Conda 环境名 (默认: hnoca；设为 none 或空字符串则直接使用当前 PATH 中的 python)
  -c, --config <路径>       YAML 配置文件路径 (默认: code/config/step01_curation.yaml)
      --zenodo-files <...>  指定下载的 Zenodo 文件名/关键字（空格分隔，或传 ALL 下载全部）
      --h5ad-path <路径>    手动指定本地 .h5ad 文件路径
      --raw-manifest <路径> 原始分研究数据集清单 CSV（仅 harmonize_raw 模式需要）
      --matrix-key <节点>   指定流式扫描矩阵节点（如 X, layers/counts, raw/X）
      --chunk-size <整数>   流式扫描分块行数（默认读取 YAML 中 50000）
      --skip-ensembl        跳过 Ensembl 104 下载与特征核验
      --skip-matrix-scan    跳过大矩阵流式扫描（仅检查元数据并绘图）
      --force-rebuild-ensembl 强制重新解析 Ensembl 104 GTF 并重建缓存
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
        --zenodo-files)
            shift
            while [[ $# -gt 0 && "$1" != -* ]]; do
                ZENODO_FILES+=("$1")
                shift
            done
            ;;
        --h5ad-path)
            [[ $# -lt 2 ]] && { echo "[Error] $1 需要参数值" >&2; exit 1; }
            H5AD_PATH="$2"
            shift 2
            ;;
        --raw-manifest)
            [[ $# -lt 2 ]] && { echo "[Error] $1 需要参数值" >&2; exit 1; }
            RAW_MANIFEST="$2"
            shift 2
            ;;
        --matrix-key)
            [[ $# -lt 2 ]] && { echo "[Error] $1 需要参数值" >&2; exit 1; }
            MATRIX_KEY="$2"
            shift 2
            ;;
        --chunk-size)
            [[ $# -lt 2 ]] && { echo "[Error] $1 需要参数值" >&2; exit 1; }
            CHUNK_SIZE="$2"
            shift 2
            ;;
        --skip-ensembl)
            SKIP_ENSEMBL=true
            shift
            ;;
        --skip-matrix-scan)
            SKIP_MATRIX_SCAN=true
            shift
            ;;
        --force-rebuild-ensembl)
            FORCE_REBUILD_ENSEMBL=true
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
    list_zenodo|download|audit_h5ad|harmonize_raw|self_test|all)
        ;;
    *)
        echo "[Error] 不支持的 --mode 值: '${MODE}'" >&2
        echo "允许值: list_zenodo, download, audit_h5ad, harmonize_raw, self_test, all" >&2
        exit 1
        ;;
esac

# 自动定位项目根目录 (GenomeAnalysis/)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/../../.." && pwd)"
cd "${PROJECT_ROOT}"

PY_SCRIPT="code/scripts/step01_metadata_curation/run_step01.py"
PY_ARGS=("${PY_SCRIPT}" "--config" "${CONFIG}" "--mode" "${MODE}")

if [[ ${#ZENODO_FILES[@]} -gt 0 ]]; then
    PY_ARGS+=("--zenodo-files" "${ZENODO_FILES[@]}")
fi
if [[ -n "${H5AD_PATH}" ]]; then
    PY_ARGS+=("--h5ad-path" "${H5AD_PATH}")
fi
if [[ -n "${RAW_MANIFEST}" ]]; then
    PY_ARGS+=("--raw-manifest" "${RAW_MANIFEST}")
fi
if [[ -n "${MATRIX_KEY}" ]]; then
    PY_ARGS+=("--matrix-key" "${MATRIX_KEY}")
fi
if [[ -n "${CHUNK_SIZE}" ]]; then
    PY_ARGS+=("--chunk-size" "${CHUNK_SIZE}")
fi
if [[ "${SKIP_ENSEMBL}" == true ]]; then
    PY_ARGS+=("--skip-ensembl")
fi
if [[ "${SKIP_MATRIX_SCAN}" == true ]]; then
    PY_ARGS+=("--skip-matrix-scan")
fi
if [[ "${FORCE_REBUILD_ENSEMBL}" == true ]]; then
    PY_ARGS+=("--force-rebuild-ensembl")
fi

echo "============================================================"
echo " HNOCA Step 1: Metadata Curation & Feature Harmonization"
echo " Project Root : ${PROJECT_ROOT}"
echo " Mode         : ${MODE}"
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
echo "[Done] Step 1 运行成功！"
if [[ "${MODE}" == "audit_h5ad" || "${MODE}" == "all" ]]; then
    echo "  - 审计报告: ${PROJECT_ROOT}/results/step01_curation/step01_audit_report.md"
    echo "  - Fig 1b 图: ${PROJECT_ROOT}/results/step01_curation/figures/fig1b_metadata_overview.png"
    echo "  - 诊断图表 : ${PROJECT_ROOT}/results/step01_curation/figures/step01_curation_diagnostics.png"
elif [[ "${MODE}" == "list_zenodo" || "${MODE}" == "download" ]]; then
    echo "  - Zenodo 清单: ${PROJECT_ROOT}/data/raw/zenodo_11203684_manifest.json"
fi
