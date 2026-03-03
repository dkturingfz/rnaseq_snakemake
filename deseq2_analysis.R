#!/usr/bin/env Rscript
# deseq2_analysis.R — Salmon+tximport+DESeq2；PDF绘图；写入 run_meta.txt
suppressPackageStartupMessages({
  library(DESeq2); library(tximport); library(readr); library(dplyr)
  library(ggplot2); library(pheatmap); library(RColorBrewer); library(grDevices)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript deseq2_analysis.R <project_dir> <genome_key> <TREATMENT> <REFERENCE> [--q 0.05] [--fc 1]")
project_dir <- args[1]; genome_key <- args[2]; treatment <- args[3]; reference <- args[4]
project_root <- normalizePath(file.path(project_dir, "..", ".."))
annotation_dir <- file.path(project_root, "01_reference", genome_key)
padj_cutoff <- 0.05; fc_cutoff <- 1
if (length(args) > 4) {
  i <- 5
  while (i <= length(args)) {
    if (args[i] == "--q"  && i+1 <= length(args)) { padj_cutoff <- as.numeric(args[i+1]); i <- i+2; next }
    if (args[i] == "--fc" && i+1 <= length(args)) { fc_cutoff  <- as.numeric(args[i+1]); i <- i+2; next }
    i <- i + 1
  }
}
param_suffix <- paste0("_padj", padj_cutoff, "_fc", fc_cutoff)

salmon_dir <- file.path(project_dir, "Results", "Salmon")
output_dir <- file.path(project_dir, "Results", "DESeq2"); dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

sample_info <- read.csv(file.path(project_dir, "sample_info.csv"), stringsAsFactors = FALSE)
sample_info$condition <- factor(sample_info$condition, levels = c(reference, treatment))
files <- file.path(salmon_dir, paste0(sample_info$sample_id, "_quant.sf")); names(files) <- sample_info$sample_id

tx2gene <- read.table(file.path(annotation_dir, "salmon_tx2gene.txt"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
gene2sym <- read.table(file.path(annotation_dir, "salmon_gene2symbol.txt"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)

txi <- tximport(files, type = "salmon", tx2gene = tx2gene)

gene_ids <- rownames(txi$counts)
gene_idx <- match(gene_ids, gene2sym$ENSEMBL)
gene_symbols <- gene2sym$SYMBOL[gene_idx]
gene_symbols[is.na(gene_symbols)] <- gene_ids[is.na(gene_symbols)]
gene_symbols <- make.unique(gene_symbols)

dds <- DESeqDataSetFromTximport(txi, colData = sample_info, design = ~ condition)
rowData(dds)$gene_symbol <- gene_symbols
rowData(dds)$gene_id <- gene_ids
keep <- rowSums(counts(dds)) >= 10; dds <- dds[keep,]

dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", treatment, reference), alpha = padj_cutoff)
res_ordered <- res[order(res$pvalue),]
res_annotated <- as.data.frame(res_ordered)
res_annotated$gene_id <- rownames(res_annotated)
res_annotated$gene_symbol <- rowData(dds[rownames(res_annotated),])$gene_symbol

res_annotated$regulation <- "Not significant"
res_annotated$regulation[res_annotated$padj < padj_cutoff & res_annotated$log2FoldChange >  fc_cutoff] <- "Upregulated"
res_annotated$regulation[res_annotated$padj < padj_cutoff & res_annotated$log2FoldChange < -fc_cutoff] <- "Downregulated"
res_annotated$regulation[res_annotated$padj < padj_cutoff & abs(res_annotated$log2FoldChange) <= fc_cutoff] <- "Significant"

res_annotated <- res_annotated[, c("gene_id","gene_symbol","regulation","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj")]
sig_genes <- subset(res_annotated, padj < padj_cutoff)

write.csv(res_annotated, file.path(output_dir, paste0(treatment,"_vs_",reference,"_all_results",param_suffix,".csv")), row.names = FALSE)
write.csv(sig_genes,     file.path(output_dir, paste0(treatment,"_vs_",reference,"_significant",param_suffix,".csv")), row.names = FALSE)

# 可视化（PDF 矢量）
vsd <- vst(dds, blind=FALSE)

# PCA
pca_data <- prcomp(t(assay(vsd))); percentVar <- round(100 * pca_data$sdev^2 / sum(pca_data$sdev^2))
pca_df <- data.frame(PC1=pca_data$x[,1], PC2=pca_data$x[,2], condition=sample_info$condition, sample_id=sample_info$sample_id)
cairo_pdf(file.path(output_dir, paste0("PCA_plot",param_suffix,".pdf")), width=10, height=8)
print(ggplot(pca_df, aes(PC1, PC2, color=condition)) + geom_point(size=3) +
      xlab(paste0("PC1: ", percentVar[1], "%")) + ylab(paste0("PC2: ", percentVar[2], "%")) +
      theme_minimal())
dev.off()

# Volcano
volcano_data <- na.omit(res_annotated[, c("log2FoldChange","padj","regulation")])
volcano_data$neg_log10_padj <- -log10(volcano_data$padj)
cairo_pdf(file.path(output_dir, paste0("Volcano_DESeq2",param_suffix,".pdf")), width=12, height=10)
print(ggplot(volcano_data, aes(x=log2FoldChange, y=neg_log10_padj, color=regulation)) +
      geom_point(size=0.9, alpha=0.6) +
      geom_vline(xintercept=c(-fc_cutoff, fc_cutoff), linetype="dashed") +
      geom_hline(yintercept=-log10(padj_cutoff), linetype="dashed") +
      labs(title=paste(treatment,"vs",reference), x="log2 fold change", y="-log10 adjusted P") +
      theme_minimal())
dev.off()

# 样本距离热图
sampleDists <- dist(t(assay(vsd))); sampleDistMatrix <- as.matrix(sampleDists)
cairo_pdf(file.path(output_dir, paste0("Sample_distance_heatmap",param_suffix,".pdf")), width=10, height=8)
pheatmap(sampleDistMatrix, clustering_distance_rows=sampleDists, clustering_distance_cols=sampleDists,
         main="Sample Distance Heatmap", color=colorRampPalette(rev(brewer.pal(9,"Blues")))(255))
dev.off()

# Top genes heatmap（Top50）
if (nrow(sig_genes) > 0) {
  top_genes <- head(sig_genes[order(sig_genes$padj),], 50)
  top_gene_ids <- top_genes$gene_id
  if (length(top_gene_ids) > 1) {
    norm_counts <- assay(vsd)[top_gene_ids, ]
    rownames(norm_counts) <- make.unique(top_genes$gene_symbol[match(rownames(norm_counts), top_genes$gene_id)])
    norm_counts_scaled <- t(scale(t(norm_counts)))
    cairo_pdf(file.path(output_dir, paste0("Top_genes_heatmap",param_suffix,".pdf")), width=12, height=10)
    pheatmap(norm_counts_scaled, clustering_distance_rows="euclidean", clustering_distance_cols="euclidean",
             main=paste0("Top 50 DEGs (padj<",padj_cutoff,", |FC|>",2^fc_cutoff,")"), fontsize_row=8, fontsize_col=10)
    dev.off()
  }
}

# run_meta 记录
meta_file <- file.path(output_dir, "run_meta.txt")
write(paste("timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), file=meta_file)
write(paste("genome_key:", genome_key), file=meta_file, append=TRUE)
write(paste("treatment:", treatment, "reference:", reference), file=meta_file, append=TRUE)
write(paste("q:", padj_cutoff, "|log2FC|:", fc_cutoff), file=meta_file, append=TRUE)
write("\n# sessionInfo()", file=meta_file, append=TRUE)
write.capture <- function(x) { zz <- file(meta_file, open="a"); sink(zz); on.exit({sink(); close(zz)}, add=TRUE); print(x) }
write.capture(sessionInfo())


# --- run_meta.txt ---
run_meta_path <- file.path(output_dir, "run_meta.txt")
con <- file(run_meta_path, open="a")
writeLines(c(
  "----- RUN META -----",
  paste("step:", "DESeq2"),
  paste("timestamp_utc:", "2025-09-22T15:30:35.067651Z"),
  paste("project_dir:", project_dir),
  paste("treatment:", treatment),
  paste("reference:", reference),
  paste("q_cutoff:", padj_cutoff),
  paste("log2FC_cutoff:", fc_cutoff),
  "R sessionInfo():"
), con)
sink(con, append=TRUE); print(utils::sessionInfo()); sink(); close(con)

cat("DESeq2 done. Outputs in: ", output_dir, "\n")
