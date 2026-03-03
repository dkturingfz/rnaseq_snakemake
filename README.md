
# RNA-seq Pipeline (Run Bash; R Called Internally)

> 你只需要运行 **Bash** 脚本；差异分析与所有可视化由脚本**调用外部 R** 完成（PDF 矢量）。

## 亮点
- **严格 Bash**：`set -Eeuo pipefail` + 每步日志（`Results/logs/*.log`）
- **只跑 Bash**：03/04 步自动 `Rscript xxx.R ...`，无需手动跑 R
- **阈值统一**：`--q`（默认 0.05）、`--fc`（默认 1）贯穿 03/04
- **可追溯**：R 端写 `run_meta.txt`（含参数与 `sessionInfo()`）；统一 PDF（`cairo_pdf`）输出

## 目录结构（关键）
```
PROJECT_ROOT/
├── 00_scripts/
│   ├── 01_QualityControl.sh
│   ├── 02_Hisat2StringTie.sh
│   ├── 02_Salmon.sh
│   ├── 03_DESeq2_Salmon.sh           # 调用 Rscript deseq2_analysis.R
│   ├── 03_edgeR_StringTie.sh         # 调用 Rscript edgeR_known/novel_analysis.R
│   ├── 04_Extras.sh                  # 调用 Rscript 04_visualization_and_enrichment.R
│   ├── deseq2_analysis.R
│   ├── edgeR_known_analysis.R
│   ├── edgeR_novel_analysis.R
│   ├── 04_visualization_and_enrichment.R
│   └── prepDE.py
├── 01_reference/
│   ├── references.conf
│   └── <genome_key>/
│       ├── salmon_index/
│       ├── grch38_tran/
│       ├── gencode.v49.annotation.gtf
│       ├── salmon_tx2gene.txt
│       ├── salmon_gene2symbol.txt
│       └── genesets/
│           ├── hallmark.gmt
│           ├── kegg.gmt
│           ├── go_bp.gmt
│           ├── go_cc.gmt
│           └── go_mf.gmt
└── 02_projects/
    └── <project>/
        ├── sample_info.csv
        ├── CleanData/ QC/ Results/
        └── ...
```

## 依赖
- CLI：`fastqc`, `trim_galore`, `multiqc`, `hisat2`, `samtools`, `stringtie`, `gffcompare`, `salmon`
- R：`DESeq2`, `tximport`, `edgeR`, `ggplot2`, `pheatmap`, `VennDiagram`, `fgsea`, `decoupleR`

## 快速开始
```bash
# 3) DESeq2
bash 00_scripts/03_DESeq2_Salmon.sh <project> [genome_key] <TREATMENT> <REFERENCE> [--q 0.05] [--fc 1]

# 4) edgeR
bash 00_scripts/03_edgeR_StringTie.sh <project> [genome_key] <TREATMENT> <REFERENCE> [known|novel] [--q 0.05] [--fc 1]

# 5) Extras
bash 00_scripts/04_Extras.sh <project> [genome_key] <TREATMENT> <REFERENCE> [--q 0.05] [--fc 1]
```

## 输出（示例）
- DESeq2：`Results/DESeq2/…_all_results_padj<q>_fc<fc>.csv`、`PCA_plot*.pdf`、`Volcano_DESeq2*.pdf`、`Sample_distance_heatmap*.pdf`、`Top_genes_heatmap*.pdf`、`run_meta.txt`
- edgeR：`Results/edgeR/…_edgeR_results_q<q>_fc<fc>.csv`、`Volcano_edgeR_*.pdf`、`MDS_edgeR_*.pdf`、`run_meta.txt`
- Extras：`Venn_DESeq2_edgeR.pdf`、`Overlap_genes.txt`、`Hallmark/KEGG/GO_*_fgsea.csv` + 对应 PDF、`decoupleR_wmean_scores.csv`、`run_meta.txt`

## 基因集与 ID 体系
- **Hallmark/KEGG/GO**（`fgsea`）：统一使用 **gene symbol（HGNC/MGI）** 的 GMT，与 `gene_symbol` 列一致。
- decoupleR：同样走本地表达矩阵（VST） + 本地 Hallmark 集合，不联网。

## Troubleshooting
- `R script not found` → 确保 4 个 R 文件位于 `00_scripts/`。
- `Package not found` → 本地安装相应 R 包（脚本自身不联网）。
- `tx2gene` / `gene2symbol` 缺失 → 放到 `01_reference/<genome>/`。
- GMT 缺失 → 放到 `01_reference/<genome>/genesets/`。

## License
MIT（示例）
