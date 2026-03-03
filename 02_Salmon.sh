#!/usr/bin/env bash
# ============================================================
# 02_Salmon.sh - Salmon quantification pipeline
# Usage: ./02_Salmon.sh [project] [genome]
# ============================================================

# --- Parameters ---
THREADS=8
BOOTSTRAP_SAMPLES=30
LIB_TYPE="A"
GC_BIAS=true
SEQ_BIAS=true
USE_VB_OPT=true
VALIDATE_MAPPINGS=true

# --- Arguments ---
PROJECT=${1:-""}
GENOME=${2:-"hg38"}

# Check parameters
if [[ -z "$PROJECT" ]]; then
    echo "Usage: $0 <project> [genome]"
    echo "Example: $0 rna_project1 hg38"
    exit 1
fi

# --- Load reference paths from config ---
load_reference_config() {
    local genome=$1
    local config_file="../01_reference/references.conf"
    
    # 检查配置文件是否存在
    if [[ ! -f "$config_file" ]]; then
        echo "⚠️  Config file not found: $config_file"
        echo "Using default path structure..."
        return 1
    fi
    
    echo "📖 Loading reference paths from config file..."
    
    # 读取指定genome的配置
    local in_section=false
    while IFS='=' read -r key value; do
        # 去除前后空格，跳过注释和空行
        key=$(echo "$key" | sed 's/^[[:space:]]*//;s/[[:space:]]*$//')
        value=$(echo "$value" | sed 's/^[[:space:]]*//;s/[[:space:]]*$//')
        
        [[ -z "$key" || "$key" =~ ^# ]] && continue
        
        # 检查section标记
        if [[ "$key" =~ ^\[.*\]$ ]]; then
            if [[ "$key" == "[$genome]" ]]; then
                in_section=true
                echo "   Found section: [$genome]"
            else
                in_section=false
            fi
            continue
        fi
        
        # 在目标section中读取配置
        if [[ "$in_section" == true ]]; then
            case $key in
                salmon_index)
                    SALMON_INDEX="$value"
                    echo "   Salmon index: $SALMON_INDEX"
                    ;;
            esac
        fi
    done < "$config_file"
    
    return 0
}

echo "============================================"
echo "🐟 Salmon Quantification Pipeline"
echo "============================================"
echo "Project: $PROJECT"
echo "Genome: $GENOME"
echo "Threads: $THREADS"
echo "Bootstrap samples: $BOOTSTRAP_SAMPLES"
echo "Library type: $LIB_TYPE"
echo ""

# Load reference paths from config
SALMON_INDEX=""
load_reference_config "$GENOME"

# Fallback to default paths if config loading failed
if [[ -z "$SALMON_INDEX" ]]; then
    echo "📁 Using default path structure..."
    SALMON_INDEX="../01_reference/$GENOME/Salmon_Index"
fi

# --- Paths ---
PROJECT_DIR="../02_projects/$PROJECT"
SAMPLE_INFO="$PROJECT_DIR/sample_info.csv"
CLEAN_DATA_DIR="$PROJECT_DIR/CleanData"
RESULTS_DIR="$PROJECT_DIR/Results"
SALMON_DIR="$RESULTS_DIR/Salmon"

# Check if project exists and requirements
if [[ ! -d "$PROJECT_DIR" ]]; then
    echo "❌ Error: Project directory not found: $PROJECT_DIR"
    exit 1
fi

if [[ ! -f "$SAMPLE_INFO" ]]; then
    echo "❌ Error: sample_info.csv not found: $SAMPLE_INFO"
    exit 1
fi

if [[ ! -d "$CLEAN_DATA_DIR" ]]; then
    echo "❌ Error: CleanData directory not found: $CLEAN_DATA_DIR"
    echo "Please run quality control pipeline first"
    exit 1
fi

if [[ ! -d "$SALMON_INDEX" ]]; then
    echo "❌ Error: Salmon index not found: $SALMON_INDEX"
    echo "Please check your config file: ../01_reference/references.conf"
    exit 1
fi

if [[ ! -f "$SALMON_INDEX/info.json" ]]; then
    echo "❌ Error: Invalid Salmon index (missing info.json): $SALMON_INDEX"
    exit 1
fi

echo "🔍 Using Salmon index: $SALMON_INDEX"
echo "Project directory: $PROJECT_DIR"
echo ""

# --- Functions ---
find_clean_files() {
    local sample_id=$1
    local file_r1=$2
    local file_r2=$3
    
    # Strategy 1: Try exact filenames from sample_info.csv
    if [[ -f "$CLEAN_DATA_DIR/$file_r1" ]] && [[ -f "$CLEAN_DATA_DIR/$file_r2" ]]; then
        echo "$file_r1" "$file_r2"
        return 0
    fi
    
    # Strategy 2: Try trim_galore default output names
    local base_r1=$(basename "$file_r1" .fastq.gz | sed 's/.fq.gz$//')
    local base_r2=$(basename "$file_r2" .fastq.gz | sed 's/.fq.gz$//')
    local trimmed_r1="${base_r1}_val_1.fq.gz"
    local trimmed_r2="${base_r2}_val_2.fq.gz"
    
    if [[ -f "$CLEAN_DATA_DIR/$trimmed_r1" ]] && [[ -f "$CLEAN_DATA_DIR/$trimmed_r2" ]]; then
        echo "$trimmed_r1" "$trimmed_r2"
        return 0
    fi
    
    # Strategy 3: Try pattern matching for similar names
    local pattern_r1=$(find "$CLEAN_DATA_DIR" -name "*${sample_id}*R1*.f*q.gz" -o -name "*${sample_id}*_1.f*q.gz" | head -1)
    local pattern_r2=$(find "$CLEAN_DATA_DIR" -name "*${sample_id}*R2*.f*q.gz" -o -name "*${sample_id}*_2.f*q.gz" | head -1)
    
    if [[ -f "$pattern_r1" ]] && [[ -f "$pattern_r2" ]]; then
        echo "$(basename "$pattern_r1")" "$(basename "$pattern_r2")"
        return 0
    fi
    
    echo "ERROR" "ERROR"
    return 1
}

run_salmon_quant() {
    local sample_id=$1
    local r1_file=$2
    local r2_file=$3

    echo "  🐟 Running Salmon quantification..."
    echo "    R1: $r1_file"
    echo "    R2: $r2_file"

    local output_dir="$SALMON_DIR/$sample_id"
    mkdir -p "$output_dir"

    # Build salmon command
    local salmon_cmd="salmon quant"
    salmon_cmd+=" -i $SALMON_INDEX"
    salmon_cmd+=" -l $LIB_TYPE"
    salmon_cmd+=" -1 $CLEAN_DATA_DIR/$r1_file"
    salmon_cmd+=" -2 $CLEAN_DATA_DIR/$r2_file"
    salmon_cmd+=" -p $THREADS"
    salmon_cmd+=" -o $output_dir"
    salmon_cmd+=" --numBootstraps $BOOTSTRAP_SAMPLES"

    # Add bias correction options
    [[ "$GC_BIAS" == "true" ]] && salmon_cmd+=" --gcBias"
    [[ "$SEQ_BIAS" == "true" ]] && salmon_cmd+=" --seqBias"
    [[ "$USE_VB_OPT" == "true" ]] && salmon_cmd+=" --useVBOpt"
    [[ "$VALIDATE_MAPPINGS" == "true" ]] && salmon_cmd+=" --validateMappings"

    echo "    💻 Command: $salmon_cmd"
    echo "    📊 Progress:"

    # Run salmon

    eval $salmon_cmd 2>&1 | tee "$output_dir/salmon.log"

    local exit_code=${PIPESTATUS[0]}

    if [[ $exit_code -eq 0 ]]; then
        echo "  ✅ Salmon completed successfully"
        # Copy key results with sample name
        cp "$output_dir/quant.sf" "$SALMON_DIR/${sample_id}_quant.sf"

        # Show brief statistics
        if [[ -f "$output_dir/aux_info/meta_info.json" ]]; then
            local num_processed=$(grep -o '"num_processed":[0-9]*' "$output_dir/aux_info/meta_info.json" | grep -o '[0-9]*')
            local num_mapped=$(grep -o '"num_mapped":[0-9]*' "$output_dir/aux_info/meta_info.json" | grep -o '[0-9]*')
            if [[ -n "$num_processed" && -n "$num_mapped" ]]; then
                local mapping_rate=$(echo "scale=2; $num_mapped * 100 / $num_processed" | bc -l)
                echo "    📈 Processed: $num_processed reads, Mapped: $num_mapped (${mapping_rate}%)"
            fi
        fi
        return 0
    else
        echo "  ❌ Salmon failed - check log: $output_dir/salmon.log"
        return 1
    fi
}

process_sample() {
    local sample_id=$1
    local condition=$2
    local file_r1=$3
    local file_r2=$4
    
    echo "Processing: $sample_id ($condition)"
    
    # Find clean data files
    local clean_files=($(find_clean_files "$sample_id" "$file_r1" "$file_r2"))
    local actual_r1=${clean_files[0]}
    local actual_r2=${clean_files[1]}
    
    if [[ "$actual_r1" == "ERROR" ]]; then
        echo "  ❌ Clean data files not found for $sample_id"
        echo "    Checked: $CLEAN_DATA_DIR/$file_r1"
        echo "    Checked: $CLEAN_DATA_DIR/${file_r1%.*.*}_val_1.fq.gz"
        echo "    Checked: pattern matching for *${sample_id}*R1*.fq.gz"
        return 1
    fi
    
    # Run Salmon quantification
    if run_salmon_quant "$sample_id" "$actual_r1" "$actual_r2"; then
        echo "  ✅ Completed: $sample_id"
        return 0
    else
        echo "  ❌ Failed: $sample_id"
        return 1
    fi
}

generate_summary() {
    echo "📋 Generating quantification summary..."
    
    local summary_file="$SALMON_DIR/quantification_summary.csv"
    echo "Sample_ID,Condition,Total_Reads,Mapped_Reads,Mapping_Rate,Num_Processed" > "$summary_file"
    
    while IFS=, read -r sample_id condition file_r1 file_r2; do
        [[ "$sample_id" == "sample_id" ]] && continue
        
        sample_id=$(echo "$sample_id" | tr -d ' "')
        condition=$(echo "$condition" | tr -d ' "')
        
        local sample_dir="$SALMON_DIR/$sample_id"
        local log_file="$sample_dir/logs/salmon_quant.log"
        local meta_file="$sample_dir/aux_info/meta_info.json"
        
        if [[ -f "$meta_file" ]]; then
            # Extract mapping statistics from salmon meta_info.json
            local num_processed=$(grep -o '"num_processed":[0-9]*' "$meta_file" 2>/dev/null | grep -o '[0-9]*' || echo "N/A")
            local num_mapped=$(grep -o '"num_mapped":[0-9]*' "$meta_file" 2>/dev/null | grep -o '[0-9]*' || echo "N/A")
            local mapping_rate="N/A"
            
            if [[ "$num_processed" != "N/A" && "$num_mapped" != "N/A" && "$num_processed" -ne 0 ]]; then
                mapping_rate=$(echo "scale=2; $num_mapped * 100 / $num_processed" | bc -l 2>/dev/null || echo "N/A")
                [[ "$mapping_rate" != "N/A" ]] && mapping_rate="${mapping_rate}%"
            fi
            
            echo "$sample_id,$condition,$num_processed,$num_mapped,$mapping_rate,$num_processed" >> "$summary_file"
        else
            echo "$sample_id,$condition,N/A,N/A,N/A,N/A" >> "$summary_file"
        fi
    done < "$SAMPLE_INFO"
    
    echo "📄 Summary saved: $summary_file"
}

# --- Main Pipeline ---
# Create output directories
echo "📁 Creating output directories..."
mkdir -p "$RESULTS_DIR" "$SALMON_DIR"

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
    if process_sample "$sample_id" "$condition" "$file_r1" "$file_r2"; then
        ((processed_count++))
    else
        ((failed_count++))
    fi
    echo ""
done < "$SAMPLE_INFO"

echo "----------------------------------------"
# Generate summary
generate_summary

echo ""
echo "============================================"
echo "✅ Salmon quantification completed!"
echo "============================================"
echo "📊 Processing summary:"
echo "   - Successfully processed: $processed_count samples"
echo "   - Failed: $failed_count samples"
echo ""
echo "📂 Results location:"
echo "   - Quantification results: $SALMON_DIR"
echo "   - Individual quant files: $SALMON_DIR/*_quant.sf"
echo "   - Summary report: $SALMON_DIR/quantification_summary.csv"
echo "============================================"

# Exit with appropriate code
if [[ $failed_count -eq 0 ]]; then
    exit 0
else
    echo "⚠️  Some samples failed processing. Check logs above."
    exit 1
fi
