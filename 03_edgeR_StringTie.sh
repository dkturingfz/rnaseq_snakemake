#!/usr/bin/env bash
set -Eeuo pipefail
IFS=$'\n\t'
trap 'echo "[ERROR] 03_edgeR_StringTie.sh failed at line $LINENO"; exit 1' ERR

usage() {
  cat <<'USAGE'
Usage:
  bash 00_scripts/03_edgeR_StringTie.sh <project> [genome_key] <TREATMENT> <REFERENCE> [known|novel] [--q 0.05] [--fc 1]
USAGE
}

if [[ ${1:-} == "-h" || ${1:-} == "--help" ]]; then usage; exit 0; fi
if [[ $# -lt 4 ]]; then echo "[FATAL] 参数不足"; usage; exit 2; fi

PROJECT=${1:?}; GENOME=${2:-hg38}; TREAT=${3:?}; REF=${4:?}; MODE=${5:-known}
Q=0.05; FC=1
CONS=4; [[ $# -ge 5 ]] && CONS=5
shift "$CONS" || true

while [[ $# -gt 0 ]]; do
  case "$1" in
    --q)  Q="${2:-}"; shift 2;;
    --fc) FC="${2:-}"; shift 2;;
    -h|--help) usage; exit 0;;
    *) echo "[FATAL] 未知参数: $1"; usage; exit 2;;
  esac
done

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
PROJECT_DIR="$ROOT_DIR/02_projects/$PROJECT"
STRINGTIE_DIR="$PROJECT_DIR/Results/Hisat2/StringTie"
SAMPLE_INFO="$PROJECT_DIR/sample_info.csv"
COUNT_MATRIX="$STRINGTIE_DIR/gene_count_matrix.csv"

LOG_DIR="$PROJECT_DIR/Results/logs"; mkdir -p "$LOG_DIR"
LOG_FILE="$LOG_DIR/03_edgeR_StringTie.log"
exec > >(tee -a "$LOG_FILE") 2>&1

case "$MODE" in
  known) RFILE="edgeR_known_analysis.R" ;;
  novel) RFILE="edgeR_novel_analysis.R" ;;
  *) echo "[FATAL] Unknown MODE: $MODE (use known|novel)"; usage; exit 2;;
esac
RSCRIPT_PATH="$SCRIPT_DIR/$RFILE"
[[ -f "$RSCRIPT_PATH" ]] || { echo "[FATAL] R script not found: ${RSCRIPT_PATH}"; exit 2; }

echo "============================================"
echo "📊 edgeR Differential Expression Analysis"
echo "============================================"
echo "Project: $PROJECT"
echo "Genome: $GENOME"
echo "Treatment: $TREAT"
echo "Reference: $REF"
echo "Mode: $MODE"
echo "q (FDR cutoff): $Q"
echo "log2FC cutoff: $FC"
echo

[[ -f "$SAMPLE_INFO" ]] || { echo "[FATAL] sample_info.csv 未找到：$SAMPLE_INFO"; exit 2; }
if [[ "$MODE" == "known" && ! -f "$COUNT_MATRIX" ]]; then
  echo "[FATAL] gene_count_matrix.csv 未找到：$COUNT_MATRIX"
  echo "提示：请先运行 02_Hisat2StringTie.sh $PROJECT $GENOME known"
  exit 2
fi

echo "🔬 Running edgeR analysis ($MODE mode)..."
Rscript "$RSCRIPT_PATH" \
  --project "$PROJECT_DIR" \
  --genome "$GENOME" \
  --treat "$TREAT" \
  --ref "$REF" \
  --mode "$MODE" \
  --q "$Q" \
  --fc "$FC"

EDGER_DIR="$PROJECT_DIR/Results/edgeR"; mkdir -p "$EDGER_DIR"
CANON="$EDGER_DIR/${TREAT}_vs_${REF}_edgeR_results_q${Q}_fc${FC}.csv"

# Sync to canonical name if needed
if [[ ! -f "$CANON" ]]; then
  cand=$(ls -1t \
      "$EDGER_DIR/${TREAT}_vs_${REF}_edgeR_results_q${Q}_fc${FC}.csv" \
      "$EDGER_DIR/${TREAT}_vs_${REF}"*_edgeR_results_q*"_fc${FC}.csv" \
      "$EDGER_DIR/${TREAT}_vs_${REF}"*edgeR*results*.csv \
      "$EDGER_DIR/"*edgeR*results*.csv 2>/dev/null | head -n1 || true)
  if [[ -n "$cand" && -f "$cand" ]]; then
    cp -f "$cand" "$CANON"
    echo "[sync] canonical -> $CANON (from $(basename "$cand"))"
  else
    echo "[warn] 未找到可同步为标准名的 edgeR 结果 CSV，请检查 R 端输出文件名。"
  fi
fi

echo "✅ edgeR finished. See Results/edgeR/ and $LOG_FILE"
