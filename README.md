# RNA-seq Pipeline（Bash 主流程 + R 分析）

这个仓库提供一个按步骤运行的 RNA-seq 流程：
- 前处理与定量：Bash（FastQC / Trim Galore / HISAT2+StringTie / Salmon）
- 差异分析与可视化：R（由 Bash 自动调用）

适合“按阶段执行、每一步可单独复跑”的场景。

---

## 1. 仓库内容与脚本职责

> 当前仓库脚本位于根目录（不是 `00_scripts/` 子目录）。

- `01_QualityControl.sh`：质控与剪切（支持从 raw 或 clean 起跑）
- `02_Hisat2StringTie.sh`：比对 + 转录本定量（known / novel 模式）
- `02_Salmon.sh`：转录本快速定量
- `03_DESeq2_Salmon.sh`：基于 Salmon 结果调用 `deseq2_analysis.R`
- `03_edgeR_StringTie.sh`：基于 StringTie 矩阵调用 edgeR 分析脚本
- `04_Extras.sh`：调用 `visualization_and_enrichment.R` 生成扩展分析（Venn/GSEA/GO/KEGG/decoupleR）

R 相关脚本：
- `deseq2_analysis.R`
- `edgeR_known_analysis.R`
- `edgeR_novel_analysis.R`
- `visualization_and_enrichment.R`
- `R_theme.R`

---

## 2. 建议目录结构

```text
PROJECT_ROOT/
├── 01_reference/
│   ├── references.conf
│   └── <genome_key>/
│       ├── hisat2_index/
│       ├── salmon_index/
│       ├── gtf/*.gtf
│       ├── salmon_tx2gene.txt
│       ├── salmon_gene2symbol.txt
│       └── genesets/
│           ├── hallmark.gmt
│           ├── kegg.gmt
│           ├── go_bp.gmt
│           ├── go_cc.gmt
│           └── go_mf.gmt
├── 02_projects/
│   └── <project>/
│       ├── sample_info.csv
│       ├── RawData/
│       ├── CleanData/
│       ├── QC/
│       └── Results/
└── rnaseq_snakemake/
    ├── 01_QualityControl.sh
    ├── 02_Hisat2StringTie.sh
    ├── 02_Salmon.sh
    └── ...
```

---

## 3. 输入文件规范

`sample_info.csv` 至少包含以下列（大小写建议保持一致）：

```csv
sample_id,condition,file_r1,file_r2
S1,WT,S1_R1.fastq.gz,S1_R2.fastq.gz
S2,KO,S2_R1.fastq.gz,S2_R2.fastq.gz
```

说明：
- `file_r1/file_r2` 默认相对于 `02_projects/<project>/RawData`（质控步骤）或 `CleanData`（定量步骤）。
- `02_Hisat2StringTie.sh` 支持 `.csv` 和 `.tsv`。但建议统一使用 CSV，避免分隔符混用。

---

## 4. 依赖环境

### 4.1 命令行工具
- `fastqc`
- `trim_galore`
- `multiqc`
- `hisat2`
- `samtools`
- `stringtie`
- `gffcompare`（若 novel 分析流程需要）
- `salmon`
- `python`（运行 `prepDE.py`）

### 4.2 R 包
- `DESeq2`
- `tximport`
- `edgeR`
- `ggplot2`
- `pheatmap`
- `VennDiagram`
- `fgsea`
- `decoupleR`

---

## 5. 运行流程（推荐顺序）

> 所有命令请在仓库根目录执行。

### Step 1：质控

```bash
bash 01_QualityControl.sh raw <project>
# 或者从已有 clean 数据开始
bash 01_QualityControl.sh clean <project>
```

### Step 2A：HISAT2 + StringTie

```bash
bash 02_Hisat2StringTie.sh <project> <genome_key> known -p 8
# novel 模式
bash 02_Hisat2StringTie.sh <project> <genome_key> novel -p 8
```

### Step 2B：Salmon

```bash
bash 02_Salmon.sh <project> <genome_key>
```

### Step 3A：DESeq2（Salmon）

```bash
bash 03_DESeq2_Salmon.sh <project> <genome_key> <TREATMENT> <REFERENCE> --q 0.05 --fc 1
```

### Step 3B：edgeR（StringTie）

```bash
bash 03_edgeR_StringTie.sh <project> <genome_key> <TREATMENT> <REFERENCE> known --q 0.05 --fc 1
```

### Step 4：扩展分析

```bash
bash 04_Extras.sh <project> <genome_key> <TREATMENT> <REFERENCE> --q 0.05 --fc 1
```

---

## 6. 主要输出位置

- 质控：`02_projects/<project>/QC/`
- Salmon：`02_projects/<project>/Results/Salmon/`
- HISAT2/StringTie：`02_projects/<project>/Results/Hisat2/`
- DESeq2：`02_projects/<project>/Results/DESeq2/`
- edgeR：`02_projects/<project>/Results/edgeR/`
- Extras：`02_projects/<project>/Results/Extras/`
- 日志：`02_projects/<project>/Results/logs/`

---

## 7. 对现有脚本的可优化建议（检查结论）

以下是对当前仓库脚本的简要优化建议：

1. **统一严格模式**
   - `02_Hisat2StringTie.sh`、`03_DESeq2_Salmon.sh`、`04_Extras.sh` 已使用 `set -Eeuo pipefail`。
   - 建议其余脚本也统一严格模式（已对 `01_QualityControl.sh`补齐）。

2. **路径基准统一为“脚本所在目录”**
   - 统一通过 `SCRIPT_DIR/ROOT_DIR` 构造相对路径，减少“从不同目录执行时找不到文件”的问题。

3. **CSV 解析鲁棒性**
   - 若样本名或路径可能包含逗号，建议改成 TSV 并统一解析逻辑。

4. **命令执行安全性**
   - `02_Salmon.sh` 当前使用字符串拼接 + `eval`，建议改为 bash 数组执行，降低转义风险。

5. **日志一致性**
   - 建议所有主脚本输出到 `Results/logs/<step>.log`，便于排障。

6. **参数校验增强**
   - 对 `--q`、`--fc` 增加数值合法性检查（0~1、>0），提前失败更友好。

---

## 8. 常见问题（Troubleshooting）

- `sample_info.csv not found`：确认路径 `02_projects/<project>/sample_info.csv`。
- `R script not found`：确认 R 脚本与 Bash 脚本在同一仓库内且文件名一致。
- `Salmon index not found`：检查 `01_reference/references.conf` 的 `salmon_index` 配置。
- `Package not found`（R）：在本地 R 环境安装缺失包。

---

## 9. 一条命令看帮助

```bash
bash 01_QualityControl.sh --help
bash 02_Hisat2StringTie.sh --help
bash 03_DESeq2_Salmon.sh --help
bash 04_Extras.sh --help
```

> `02_Salmon.sh` 当前未提供 `--help`，建议后续补充。
