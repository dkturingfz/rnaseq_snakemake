#!/usr/bin/env bash
set -Eeuo pipefail
IFS=$'\n\t'
trap 'echo "[ERROR] 02_Hisat2StringTie.sh failed at line $LINENO"; exit 1' ERR

usage() {
  cat <<'USAGE'
Usage:
  bash 00_scripts/02_Hisat2StringTie.sh <project> [genome_key] known|novel [force=T] [-p N]

Assumptions:
  - Project sample sheet is ../02_projects/<project>/sample_info.csv (or .tsv)
  - Required headers (case-insensitive): sample_id, condition, file_r1, file_r2
  - Fastqs are located under: ../02_projects/<project>/CleanData/
    The sheet provides file names (with extensions). Script constructs:
      R1 = ../02_projects/<project>/CleanData/<file_r1>
      R2 = ../02_projects/<project>/CleanData/<file_r2>

Options:
  -p N        threads (default 8)
  force=T     force re-run and overwrite existing outputs
USAGE
}

if [[ ${1:-} == "-h" || ${1:-} == "--help" || $# -lt 2 ]]; then usage; exit 0; fi

PROJECT=${1:?}; GENOME=${2:-hg38}; MODE=${3:-known}
THREADS=8; FORCE="F"

shift $(( $#>=3 ? 3 : 2 )) || true
while [[ $# -gt 0 ]]; do
  case "$1" in
    -p) THREADS="${2:-8}"; shift 2;;
    force=T) FORCE="T"; shift;;
    -h|--help) usage; exit 0;;
    *) echo "[WARN] 忽略未知参数: $1"; shift;;
  esac
done

# Strictly relative paths
SCRIPT_DIR="$(dirname "$0")"
ROOT_DIR="$SCRIPT_DIR/.."
PROJECT_DIR="$ROOT_DIR/02_projects/$PROJECT"
REF_CONF="$ROOT_DIR/01_reference/references.conf"

LOG_DIR="$PROJECT_DIR/Results/logs"; mkdir -p "$LOG_DIR"
LOG_FILE="$LOG_DIR/02_Hisat2StringTie_${MODE}.log"
exec > >(tee -a "$LOG_FILE") 2>&1

echo "============================================"
echo "🧬 HISAT2 + StringTie Pipeline"
echo "============================================"
echo "Project: $PROJECT"
echo "Genome: $GENOME"
echo "Mode: $MODE"
echo "Threads: $THREADS"
echo

# Load refs
echo "📖 Loading reference paths from config file..."
KV_FILE="$LOG_DIR/ref_${GENOME}.kv"
awk -v s="[$GENOME]" '
  BEGIN{insec=0}
  /^[[:space:]]*#/ {next}
  /^[[:space:]]*\[/ {insec=($0==s); next}
  insec && /^[[:space:]]*[A-Za-z0-9_]+[[:space:]]*=/ {
    key=$0; sub(/[[:space:]]*=.*/,"",key); gsub(/^[[:space:]]+|[[:space:]]+$/,"",key)
    val=$0; sub(/^[^=]*=/,"",val);        gsub(/^[[:space:]]+|[[:space:]]+$/,"",val)
    print key"="val
  }' "$REF_CONF" > "$KV_FILE"

HISAT2_INDEX="$(awk -F= '$1=="hisat2_index"{print $2}' "$KV_FILE")"
GTF_FILE="$(awk -F= '$1=="gtf_file"{print $2}' "$KV_FILE")"

echo "   Found section: [$GENOME]"
echo "   HISAT2 index: $HISAT2_INDEX"
echo "   GTF file: $GTF_FILE"
echo "🔍 Using HISAT2 index: $HISAT2_INDEX"
echo "🔍 Using GTF file: $GTF_FILE"
echo "Project directory: ${PROJECT_DIR#./}"
echo

# Dirs
ALIGN_DIR="$PROJECT_DIR/Results/Hisat2"
STRG_DIR="$ALIGN_DIR/StringTie"
GTF_DIR="$STRG_DIR/gtf"
mkdir -p "$ALIGN_DIR" "$STRG_DIR" "$GTF_DIR"

# Sample sheet (CSV or TSV). Require headers: sample_id, condition, file_r1, file_r2
SAMPLE_SHEET_CSV="$PROJECT_DIR/sample_info.csv"
SAMPLE_SHEET_TSV="$PROJECT_DIR/sample_info.tsv"
if [[ -f "$SAMPLE_SHEET_CSV" ]]; then
  SHEET="$SAMPLE_SHEET_CSV"; SEP='[,\t]'
elif [[ -f "$SAMPLE_SHEET_TSV" ]]; then
  SHEET="$SAMPLE_SHEET_TSV"; SEP='[,\t]'
else
  echo "[FATAL] sample_info.csv/.tsv not found under $PROJECT_DIR"; exit 2
fi

readarray -t MAP <<< "$(awk -v FS="$SEP" '
  BEGIN{IGNORECASE=1; sid=-1; cond=-1; r1=-1; r2=-1;}
  NR==1{
    for(i=1;i<=NF;i++){
      h=$i; gsub(/\r/,"",h);
      if(h=="sample_id") sid=i;
      if(h=="condition") cond=i;
      if(h=="file_r1") r1=i;
      if(h=="file_r2") r2=i;
    }
    if(sid<0||cond<0||r1<0||r2<0){ print "ERR"; exit } else { print sid"\t"cond"\t"r1"\t"r2; exit }
  }' "$SHEET")"

if [[ "${MAP[0]}" == "ERR" || -z "${MAP[0]}" ]]; then
  echo "[FATAL] sample_info.* 必须包含表头：sample_id, condition, file_r1, file_r2（区分/不区分大小写均可）"
  exit 2
fi

SIDX=$(cut -f1 <<< "${MAP[0]}"); CONDX=$(cut -f2 <<< "${MAP[0]}"); R1IDX=$(cut -f3 <<< "${MAP[0]}"); R2IDX=$(cut -f4 <<< "${MAP[0]}")

readarray -t SINFO <<< "$(awk -v FS="$SEP" -v s="$SIDX" -v c="$CONDX" -v a="$R1IDX" -v b="$R2IDX" '
  NR>1 && $s!="" {
    sid=$s; cond=$c; r1=$a; r2=$b;
    gsub(/\r/,"",sid); gsub(/^[[:space:]]+|[[:space:]]+$/,"",sid);
    gsub(/\r/,"",cond);gsub(/^[[:space:]]+|[[:space:]]+$/,"",cond);
    gsub(/\r/,"",r1);  gsub(/^[[:space:]]+|[[:space:]]+$/,"",r1);
    gsub(/\r/,"",r2);  gsub(/^[[:space:]]+|[[:space:]]+$/,"",r2);
    print sid"\t"cond"\t"r1"\t"r2
  }' "$SHEET")"

echo "📁 Samples: ${#SINFO[@]} found"

align_one() {
  sid="$1"; r1file="$2"; r2file="$3"
  R1="$PROJECT_DIR/CleanData/$r1file"
  R2="$PROJECT_DIR/CleanData/$r2file"
  BAM="$ALIGN_DIR/${sid}.sorted.bam"

  if [[ -f "$BAM" && "$FORCE" != "T" ]]; then
    echo "⏭️  [SKIP] $sid BAM 已存在（${BAM#./}）"
    return 0
  fi
  [[ -f "$R1" && -f "$R2" ]] || { echo "[FATAL] $sid 的 R1/R2 不存在：${R1#./} / ${R2#./}"; exit 2; }

  echo "🎯 Aligning $sid ..."
  hisat2 -p "$THREADS" --dta -x "$HISAT2_INDEX" -1 "$R1" -2 "$R2" \
    | samtools view -bS - \
    | samtools sort -@ "$THREADS" -o "$BAM" -
  samtools index -@ "$THREADS" "$BAM"
  echo "✅  BAM ready: ${BAM#./}"
}

stringtie_one() {
  sid="$1"
  BAM="$ALIGN_DIR/${sid}.sorted.bam"
  OUT_GTF="$GTF_DIR/${sid}.gtf"

  if [[ -f "$OUT_GTF" && "$FORCE" != "T" ]]; then
    echo "⏭️  [SKIP] $sid GTF 已存在（${OUT_GTF#./}）"
    return 0
  fi
  echo "🧵 StringTie $sid ..."
  stringtie "$BAM" -G "$GTF_FILE" -e -B -p "$THREADS" -o "$OUT_GTF"
  echo "✅  GTF ready: ${OUT_GTF#./}"
}

for row in "${SINFO[@]}"; do
  sid="$(cut -f1 <<< "$row")"; r1="$(cut -f3 <<< "$row")"; r2="$(cut -f4 <<< "$row")"
  align_one "$sid" "$r1" "$r2"
  stringtie_one "$sid"
done

# prepDE (known)
if [[ "$MODE" == "known" ]]; then
  GENE_CSV="$STRG_DIR/gene_count_matrix.csv"
  TRAN_CSV="$STRG_DIR/transcript_count_matrix.csv"

  if [[ -f "$GENE_CSV" && -f "$TRAN_CSV" && "$FORCE" != "T" ]]; then
    echo "⏭️  [SKIP] 计数矩阵已存在（known），使用现有文件"
  else
    echo "🧮 Running prepDE.py to build matrices ..."
    LIST_FILE="$STRG_DIR/gtf_list.txt"; : > "$LIST_FILE"
    for row in "${SINFO[@]}"; do
      sid="$(cut -f1 <<< "$row")"
      echo -e "${sid}\t${GTF_DIR}/${sid}.gtf" >> "$LIST_FILE"
    done

    python "$SCRIPT_DIR/prepDE.py" -i "$LIST_FILE" -g "$GENE_CSV" -t "$TRAN_CSV" || { echo "  ❌ prepDE.py failed"; exit 1; }
    echo "  ✅ Count matrices created: ${GENE_CSV#./} , ${TRAN_CSV#./}"

    # Standardize: strip CR/quotes; blank sample cells -> 0
    for f in "$GENE_CSV" "$TRAN_CSV"; do
      [[ -f "$f" ]] || continue
      tmp="${f}.tmp"
      awk -F',' 'BEGIN{OFS=","}
        NR==1{
          for(i=1;i<=NF;i++){ gsub(/\r/,"",$i); gsub(/"/,"",$i) }
          print; next
        }
        {
          for(i=1;i<=NF;i++){ gsub(/\r/,"",$i); gsub(/"/,"",$i) }
          for(i=2;i<=NF;i++){ if($i=="" || $i ~ /^[[:space:]]*$/){ $i=0 } }
          print
        }' "$f" > "$tmp" && mv "$tmp" "$f"
    done
  fi
fi

echo "🎉 Done 02_Hisat2StringTie ($MODE). Logs: ${LOG_FILE#./}"
