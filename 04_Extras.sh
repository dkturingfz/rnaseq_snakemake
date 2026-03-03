#!/usr/bin/env bash
set -Eeuo pipefail
IFS=$'\n\t'
trap 'echo "[ERROR] 04_Extras.sh failed at line $LINENO"; exit 1' ERR

usage() {
  cat <<'USAGE'
Usage:
  bash 00_scripts/04_Extras.sh <project> [genome_key] <TREATMENT> <REFERENCE> [--q 0.05] [--fc 1]

Examples:
  bash 00_scripts/04_Extras.sh sn250918 hg38 KO WT
  bash 00_scripts/04_Extras.sh sn250918 hg38 KO WT --q 0.01 --fc 1.5

Notes:
  - 调用外部 R：00_scripts/visualization_and_enrichment.R
  - 仅使用相对路径（以脚本所在目录为基准），不拼绝对路径
USAGE
}

if [[ ${1:-} == "-h" || ${1:-} == "--help" ]]; then usage; exit 0; fi
if [[ $# -lt 4 ]]; then echo "[FATAL] 参数不足"; usage; exit 2; fi

PROJECT=${1:?}; GENOME=${2:-hg38}; TREAT=${3:?}; REF=${4:?}
Q=0.05; FC=1
shift 4 || true
while [[ $# -gt 0 ]]; do
  case "$1" in
    --q) Q="${2:-}"; [[ -z "${Q}" ]] && echo "[FATAL] --q 需要一个值" && usage && exit 2; shift 2;;
    --fc) FC="${2:-}"; [[ -z "${FC}" ]] && echo "[FATAL] --fc 需要一个值" && usage && exit 2; shift 2;;
    -h|--help) usage; exit 0;;
    *) echo "[FATAL] 未知参数: $1"; usage; exit 2;;
  esac
done

SCRIPT_DIR="$(dirname "$0")"
ROOT_DIR="$SCRIPT_DIR/.."
PROJECT_DIR="$ROOT_DIR/02_projects/$PROJECT"
LOG_DIR="$PROJECT_DIR/Results/logs"; mkdir -p "$LOG_DIR"
LOG_FILE="$LOG_DIR/04_Extras.log"
exec > >(tee -a "$LOG_FILE") 2>&1

RSCRIPT_PATH="$SCRIPT_DIR/visualization_and_enrichment.R"
if [[ ! -f "$RSCRIPT_PATH" ]]; then
  echo "[FATAL] R script not found: ${RSCRIPT_PATH#./}"
  exit 2
fi

echo "============================================"
echo "🧩 Extras (Venn + GSEA/KEGG/GO + decoupleR)"
echo "============================================"
echo "Project: $PROJECT"
echo "Genome: $GENOME"
echo "Treatment: $TREAT"
echo "Reference: $REF"
echo "q (FDR cutoff): $Q"
echo "log2FC cutoff: $FC"
echo

echo "[run] Rscript visualization_and_enrichment.R -- project=$PROJECT genome=$GENOME treat=$TREAT ref=$REF q=$Q fc=$FC"
Rscript "$RSCRIPT_PATH" "$PROJECT_DIR" "$GENOME" "$TREAT" "$REF" --q "$Q" --fc "$FC"
echo "[done] Extras (see Results/Extras/ and ${LOG_FILE#./})"
