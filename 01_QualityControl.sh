#!/usr/bin/env bash
set -Eeuo pipefail
IFS=$'\n\t'
trap 'echo "[ERROR] 01_QualityControl.sh failed at line $LINENO"; exit 1' ERR

# ============================================================
# 01_QualityControl.sh - Complete quality control pipeline
# Usage: ./01_QualityControl.sh [start_mode] [project]
# start_mode: raw (default) or clean
# ============================================================

# --- Parameters ---
THREADS=8
MIN_LENGTH=36
QUALITY_CUTOFF=20
ADAPTER_STRINGENCY=3

# --- Arguments ---
START_MODE=${1:-"raw"}  # raw or clean
PROJECT=${2:-""}

# Validate start mode
if [[ "$START_MODE" != "raw" && "$START_MODE" != "clean" ]]; then
    echo "Error: start_mode must be 'raw' or 'clean'"
    echo "Usage: $0 [start_mode] [project]"
    echo "Example: $0 raw rna_project1"
    echo "Example: $0 clean rna_project1"
    exit 1
fi

# Check project parameter
if [[ -z "$PROJECT" ]]; then
    echo "Usage: $0 [start_mode] [project]"
    echo "Example: $0 raw rna_project1"
    echo "Example: $0 clean rna_project1"
    exit 1
fi

# --- Paths ---
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"

PROJECT_DIR="$ROOT_DIR/02_projects/$PROJECT"
SAMPLE_INFO="$PROJECT_DIR/sample_info.csv"
RAW_DATA_DIR="$PROJECT_DIR/RawData"
CLEAN_DATA_DIR="$PROJECT_DIR/CleanData"
RAW_QC_DIR="$PROJECT_DIR/QC/RawData"
CLEAN_QC_DIR="$PROJECT_DIR/QC/CleanData"
REPORTS_DIR="$CLEAN_DATA_DIR/Reports"

# Check if project exists and sample_info.csv exists
if [[ ! -d "$PROJECT_DIR" ]]; then
    echo "Error: Project directory not found: $PROJECT_DIR"
    exit 1
fi

if [[ ! -f "$SAMPLE_INFO" ]]; then
    echo "Error: sample_info.csv not found: $SAMPLE_INFO"
    exit 1
fi

# Check start mode requirements
if [[ "$START_MODE" == "raw" ]] && [[ ! -d "$RAW_DATA_DIR" ]]; then
    echo "Error: RawData directory not found: $RAW_DATA_DIR"
    exit 1
fi

if [[ "$START_MODE" == "clean" ]] && [[ ! -d "$CLEAN_DATA_DIR" ]]; then
    echo "Error: CleanData directory not found: $CLEAN_DATA_DIR"
    exit 1
fi

# --- Functions ---
run_fastqc_raw() {
    local sample_id=$1
    local r1_path=$2
    local r2_path=$3
    
    echo "  📊 Running FastQC on raw data..."
    fastqc \
        --threads $THREADS \
        --outdir "$RAW_QC_DIR" \
        "$RAW_DATA_DIR/$r1_path" "$RAW_DATA_DIR/$r2_path"
}

run_trim_galore() {
    local sample_id=$1
    local r1_path=$2
    local r2_path=$3
    
    echo "  ✂️  Running trim_galore..."
    trim_galore \
        --paired \
        --quality $QUALITY_CUTOFF \
        --stringency $ADAPTER_STRINGENCY \
        --length $MIN_LENGTH \
        --retain_unpaired \
        --gzip \
        --output_dir "$CLEAN_DATA_DIR" \
        --cores $THREADS \
        "$RAW_DATA_DIR/$r1_path" "$RAW_DATA_DIR/$r2_path" \
        > "$REPORTS_DIR/${sample_id}_trim.log" 2>&1
    
    # Move trimming reports
    mv "$CLEAN_DATA_DIR"/*_trimming_report.txt "$REPORTS_DIR/" 2>/dev/null || true
}

run_fastqc_clean_from_raw() {
    local sample_id=$1
    local original_r1=$2
    local original_r2=$3
    
    echo "  📊 Running FastQC on clean data..."
    
    # Generate expected trimmed file names based on original names
    local base_r1=$(basename "$original_r1" .fastq.gz | sed 's/.fq.gz$//')
    local base_r2=$(basename "$original_r2" .fastq.gz | sed 's/.fq.gz$//')
    local trimmed_r1="$CLEAN_DATA_DIR/${base_r1}_val_1.fq.gz"
    local trimmed_r2="$CLEAN_DATA_DIR/${base_r2}_val_2.fq.gz"
    
    if [[ -f "$trimmed_r1" && -f "$trimmed_r2" ]]; then
        echo "    Found: $(basename "$trimmed_r1")"
        echo "    Found: $(basename "$trimmed_r2")"
        fastqc \
            --threads $THREADS \
            --outdir "$CLEAN_QC_DIR" \
            "$trimmed_r1" "$trimmed_r2"
    else
        echo "  ❌ Trimmed files not found:"
        echo "    Expected: $(basename "$trimmed_r1")"
        echo "    Expected: $(basename "$trimmed_r2")"
    fi
}

run_fastqc_clean_from_clean() {
    local sample_id=$1
    local r1_path=$2
    local r2_path=$3
    
    echo "  📊 Running FastQC on clean data..."
    echo "    Processing: $(basename "$r1_path")"
    echo "    Processing: $(basename "$r2_path")"
    
    fastqc \
        --threads $THREADS \
        --outdir "$CLEAN_QC_DIR" \
        "$CLEAN_DATA_DIR/$r1_path" "$CLEAN_DATA_DIR/$r2_path"
}

process_sample_from_raw() {
    local sample_id=$1
    local condition=$2
    local r1_path=$3  
    local r2_path=$4
    
    echo "Processing: $sample_id ($condition) - from raw data"
    echo "  R1: $RAW_DATA_DIR/$r1_path"
    echo "  R2: $RAW_DATA_DIR/$r2_path"
    
    # Check input files exist
    if [[ ! -f "$RAW_DATA_DIR/$r1_path" ]]; then
        echo "  ❌ R1 file not found: $RAW_DATA_DIR/$r1_path"
        return 1
    fi
    
    if [[ ! -f "$RAW_DATA_DIR/$r2_path" ]]; then
        echo "  ❌ R2 file not found: $RAW_DATA_DIR/$r2_path"
        return 1
    fi
    
    # Step 1: FastQC on raw data
    run_fastqc_raw "$sample_id" "$r1_path" "$r2_path"
    
    # Step 2: Trim_galore
    run_trim_galore "$sample_id" "$r1_path" "$r2_path"
    
    # Step 3: FastQC on clean data (generated by trim_galore)
    run_fastqc_clean_from_raw "$sample_id" "$r1_path" "$r2_path"
    
    echo "  ✅ Completed: $sample_id"
}

process_sample_from_clean() {
    local sample_id=$1
    local condition=$2
    local r1_path=$3  
    local r2_path=$4
    
    echo "Processing: $sample_id ($condition) - from clean data"
    echo "  R1: $CLEAN_DATA_DIR/$r1_path"
    echo "  R2: $CLEAN_DATA_DIR/$r2_path"
    
    # Check input files exist
    if [[ ! -f "$CLEAN_DATA_DIR/$r1_path" ]]; then
        echo "  ❌ R1 file not found: $CLEAN_DATA_DIR/$r1_path"
        return 1
    fi
    
    if [[ ! -f "$CLEAN_DATA_DIR/$r2_path" ]]; then
        echo "  ❌ R2 file not found: $CLEAN_DATA_DIR/$r2_path"
        return 1
    fi
    
    # Only run FastQC on existing clean data (whatever the filename)
    run_fastqc_clean_from_clean "$sample_id" "$r1_path" "$r2_path"
    
    echo "  ✅ Completed: $sample_id"
}

run_multiqc() {
    echo "🔄 Running MultiQC to summarize all reports..."
    
    # Collect all QC directories for MultiQC
    local multiqc_dirs=()
    [[ -d "$RAW_QC_DIR" ]] && multiqc_dirs+=("$RAW_QC_DIR")
    [[ -d "$CLEAN_QC_DIR" ]] && multiqc_dirs+=("$CLEAN_QC_DIR")
    [[ -d "$REPORTS_DIR" ]] && multiqc_dirs+=("$REPORTS_DIR")
    
    if [[ ${#multiqc_dirs[@]} -gt 0 ]]; then
        multiqc \
            --outdir "$PROJECT_DIR/QC" \
            --filename "multiqc_report" \
            --title "RNA-seq QC Report - $PROJECT" \
            --comment "Quality control report for project $PROJECT (mode: $START_MODE)" \
            "${multiqc_dirs[@]}" \
            --force
            
        echo "📋 MultiQC report generated: $PROJECT_DIR/QC/multiqc_report.html"
    else
        echo "⚠️  No QC directories found for MultiQC"
    fi
}

# --- Main Pipeline ---
echo "============================================"
echo "🧬 RNA-seq Quality Control Pipeline"
echo "============================================"
echo "Start mode: $START_MODE"
echo "Project: $PROJECT"
echo "Threads: $THREADS"
echo "Quality cutoff: $QUALITY_CUTOFF"
echo "Min length: $MIN_LENGTH"
echo "Project directory: $PROJECT_DIR"
echo ""

# Create output directories
echo "📁 Creating output directories..."
if [[ "$START_MODE" == "raw" ]]; then
    mkdir -p "$RAW_QC_DIR" "$CLEAN_QC_DIR" "$CLEAN_DATA_DIR" "$REPORTS_DIR"
else
    mkdir -p "$CLEAN_QC_DIR"
fi

# Process all samples
echo "📁 Processing samples from: $SAMPLE_INFO"
echo ""
processed_count=0
failed_count=0

while IFS=, read -r sample_id condition file_r1 file_r2; do
    [[ "$sample_id" == "sample_id" ]] && continue  # Skip header
    
    # Clean up fields
    sample_id=$(echo "$sample_id" | tr -d ' "')
    condition=$(echo "$condition" | tr -d ' "')
    file_r1=$(echo "$file_r1" | tr -d ' "')
    file_r2=$(echo "$file_r2" | tr -d ' "')
    
    echo "----------------------------------------"
    if [[ "$START_MODE" == "raw" ]]; then
        if process_sample_from_raw "$sample_id" "$condition" "$file_r1" "$file_r2"; then
            ((processed_count++))
        else
            ((failed_count++))
        fi
    else
        if process_sample_from_clean "$sample_id" "$condition" "$file_r1" "$file_r2"; then
            ((processed_count++))
        else
            ((failed_count++))
        fi
    fi
    echo ""
done < "$SAMPLE_INFO"

echo "----------------------------------------"
# Generate MultiQC report
run_multiqc

echo ""
echo "============================================"
echo "✅ Quality control pipeline completed!"
echo "============================================"
echo "📊 Processing summary:"
echo "   - Start mode: $START_MODE"
echo "   - Successfully processed: $processed_count samples"
echo "   - Failed: $failed_count samples"
echo ""
echo "📂 Results location:"
if [[ "$START_MODE" == "raw" ]]; then
    echo "   - Raw data QC: $RAW_QC_DIR"
    echo "   - Clean data: $CLEAN_DATA_DIR"
    echo "   - Processing reports: $REPORTS_DIR"
fi
echo "   - Clean data QC: $CLEAN_QC_DIR"
echo "   - MultiQC report: $PROJECT_DIR/QC/multiqc_report.html"
echo "============================================"

# Exit with appropriate code
if [[ $failed_count -eq 0 ]]; then
    exit 0
else
    echo "⚠️  Some samples failed processing. Check logs above."
    exit 1
fi
