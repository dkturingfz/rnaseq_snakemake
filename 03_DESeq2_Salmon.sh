#!/usr/bin/env bash
set -Eeuo pipefail
IFS=$'\n\t'
trap 'echo "[ERROR] 03_DESeq2_Salmon.sh failed at line $LINENO"; exit 1' ERR

usage() {
  cat <<'USAGE'
Usage:
  bash 00_scripts/03_DESeq2_Salmon.sh <project> [genome_key] <TREATMENT> <REFERENCE> [--q 0.05] [--fc 1]

Notes:
  - 只运行本 Bash，它会调用 00_scripts/deseq2_analysis.R（命名参数）
  - 产出后会同步一份标准命名：<TREAT>_vs_<REF>_DESeq2_results_q<q>_fc<fc>.csv
USAGE
}

if [[ ${1:-} == "-h" || ${1:-} == "--help" ]]; then usage; exit 0; fi
if [[ $# -lt 4 ]]; then echo "[FATAL] 参数不足"; usage; exit 2; fi

PROJECT=${1:?}; GENOME=${2:-hg38}; TREAT=${3:?}; REF=${4:?}
Q=0.05; FC=1
CONS=4; shift "$CONS" || true

while [[ $# -gt 0 ]]; do
  case "$1" in
    --q)  Q="${2:-}"; shift 2;;
    --fc) FC="${2:-}"; shift 2;;
    -h|--help) usage; exit 0;;
    *) echo "[FATAL] 未知参数: $1"; usage; exit 2;;
  esac
done

SCRIPT_DIR="$(dirname "$0")"
ROOT_DIR="$SCRIPT_DIR/.."
PROJECT_DIR="$ROOT_DIR/02_projects/$PROJECT"
LOG_DIR="$PROJECT_DIR/Results/logs"; mkdir -p "$LOG_DIR"
LOG_FILE="$LOG_DIR/03_DESeq2_Salmon.log"
exec > >(tee -a "$LOG_FILE") 2>&1

RSCRIPT_PATH="$SCRIPT_DIR/deseq2_analysis.R"
[[ -f "$RSCRIPT_PATH" ]] || { echo "[FATAL] R script not found: ${RSCRIPT_PATH#./}"; exit 2; }

echo "============================================"
echo "🧪 DESeq2 (Salmon)"
echo "============================================"
echo "Project: $PROJECT"
echo "Genome: $GENOME"
echo "Treatment: $TREAT"
echo "Reference: $REF"
echo "q (FDR cutoff): $Q"
echo "log2FC cutoff: $FC"
echo

echo "[run] Rscript deseq2_analysis.R -- project=$PROJECT genome=$GENOME treat=$TREAT ref=$REF q=$Q fc=$FC"
Rscript "$RSCRIPT_PATH" "$PROJECT_DIR" "$GENOME" "$TREAT" "$REF" --q "$Q" --fc "$FC"

# --- 标准命名副本 ---
DESEQ_DIR="$PROJECT_DIR/Results/DESeq2"; mkdir -p "$DESEQ_DIR"
CANON="$DESEQ_DIR/${TREAT}_vs_${REF}_DESeq2_results_q${Q}_fc${FC}.csv"
if [[ ! -f "$CANON" ]]; then
  sig=$(ls -1t "$DESEQ_DIR/${TREAT}_vs_${REF}"*_significant_padj*"_fc${FC}.csv" 2>/dev/null | head -n1 || true)
  all=$(ls -1t "$DESEQ_DIR/${TREAT}_vs_${REF}"*_all_results_padj*"_fc${FC}.csv" 2>/dev/null | head -n1 || true)
  qfmt=$(ls -1t "$DESEQ_DIR/${TREAT}_vs_${REF}_DESeq2_results_q"*"_fc${FC}.csv" 2>/dev/null | head -n1 || true)
  src="${sig:-${all:-$qfmt}}"
  if [[ -n "${src}" && -f "${src}" ]]; then
    cp -f "$src" "$CANON"
    echo "[sync] canonical -> ${CANON#./} (from $(basename "$src"))"
  else
    echo "[warn] 未找到可同步为标准名的 DESeq2 结果 CSV"
  fi
fi

echo "[done] DESeq2 (see Results/DESeq2/ and ${LOG_FILE#./})"
