#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(edgeR); library(data.table); library(ggplot2); library(grDevices)
})

# --------- CLI ---------
args <- commandArgs(trailingOnly = TRUE)
kv <- list(project=NULL, genome="hg38", treat=NULL, ref=NULL, mode="known", q="0.05", fc="1")
for (i in seq(1, length(args), by=2)) {
  k <- gsub("^--","", args[i]); v <- args[i+1]; kv[[k]] <- v
}
project_dir <- kv$project; genome_key <- kv$genome
treat <- kv$treat; ref <- kv$ref; mode <- kv$mode  # not used further here
padj_cutoff <- as.numeric(kv$q); fc_cutoff <- as.numeric(kv$fc)

if (is.null(project_dir) || is.null(treat) || is.null(ref)) {
  stop("Usage: Rscript edgeR_known_analysis.R --project <dir> --genome <hg38> --treat <T> --ref <R> --mode novel --q 0.05 --fc 1")
}

# --------- paths & inputs ---------
stringtie_dir <- file.path(project_dir, "Results","Hisat2","StringTie")
count_csv <- file.path(stringtie_dir, "gene_count_matrix.csv")
sample_csv <- file.path(project_dir, "sample_info.csv")
out_dir <- file.path(project_dir, "Results", "edgeR"); dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# read sample_info (fixed header as user specified)
si <- fread(sample_csv)
if (!all(c("sample_id","condition","file_r1","file_r2") %in% names(si))) {
  stop("sample_info.csv 必须包含列: sample_id, condition, file_r1, file_r2")
}

# read count matrix
mat <- fread(count_csv)

# --- Robust split: handle the case that first col is already named 'gene_id' ---
first_name <- names(mat)[1]
first_vals <- as.character(mat[[1]])
if (ncol(mat) > 1 && any(grepl("\\|", first_vals, useBytes=TRUE))) {
  # create temp columns to avoid clobbering
  gs <- tstrsplit(first_vals, "\\|")
  mat[, gene_id_tmp := gs[[1]]]
  mat[, gene_symbol := gs[[2]]]
  # drop the ORIGINAL first column
  mat[, (first_name) := NULL]
  # rename tmp -> gene_id
  setnames(mat, "gene_id_tmp", "gene_id")
  setcolorder(mat, c("gene_id","gene_symbol", setdiff(names(mat), c("gene_id","gene_symbol"))))
} else {
  setnames(mat, 1, "gene_id")
}

# ensure numeric counts and order columns to sample order in sample_info
samples <- si$sample_id
if (!all(samples %in% names(mat))) {
  missing <- setdiff(samples, names(mat))
  stop(paste("count matrix 缺少列:", paste(missing, collapse=", ")))
}
cnt <- as.matrix(mat[, ..samples]); storage.mode(cnt) <- "numeric"; rownames(cnt) <- mat$gene_id

# --------- edgeR pipeline ---------
group <- factor(si$condition, levels = c(ref, treat))
dge <- DGEList(counts = cnt, group = group)
keep <- filterByExpr(dge, group = group)
dge <- dge[keep, , keep.lib.sizes=FALSE]
dge <- calcNormFactors(dge, method = "TMM")

design <- model.matrix(~ group)
dge <- estimateDisp(dge, design)
fit <- glmQLFit(dge, design)
qlf <- glmQLFTest(fit, coef=2)  # treat vs ref

tt <- topTags(qlf, n = Inf)$table
tt$gene_id <- rownames(tt)
setDT(tt)
setcolorder(tt, c("gene_id", setdiff(names(tt), "gene_id")))

# attach gene_symbol if we had it
if ("gene_symbol" %in% names(mat)) {
  tt <- merge(tt, unique(mat[, .(gene_id, gene_symbol)]), by="gene_id", all.x=TRUE)
  setcolorder(tt, c("gene_id","gene_symbol", setdiff(names(tt), c("gene_id","gene_symbol"))))
}

# --------- outputs (CSV) ---------
sig <- tt[!is.na(FDR) & FDR < padj_cutoff & abs(logFC) >= fc_cutoff]
all_csv <- file.path(out_dir, sprintf("%s_vs_%s_all_results_q%g_fc%g.csv", treat, ref, padj_cutoff, fc_cutoff))
sig_csv <- file.path(out_dir, sprintf("%s_vs_%s_edgeR_results_q%g_fc%g.csv", treat, ref, padj_cutoff, fc_cutoff))
fwrite(tt, all_csv)
fwrite(sig, sig_csv)

# --------- plots ---------
# Volcano
vol_pdf <- file.path(out_dir, sprintf("Volcano_edgeR_%s_vs_%s_q%g_fc%g.pdf", treat, ref, padj_cutoff, fc_cutoff))
grDevices::cairo_pdf(vol_pdf, width=8, height=6)
dfv <- copy(tt); dfv$neglog10p <- -log10(pmax(dfv$FDR, 1e-300))
g <- ggplot(dfv, aes(x=logFC, y=neglog10p)) +
     geom_point(alpha=0.6, size=1) +
     geom_vline(xintercept=c(-fc_cutoff, fc_cutoff), linetype="dashed") +
     geom_hline(yintercept=-log10(padj_cutoff), linetype="dashed") +
     labs(title=sprintf("Volcano (edgeR) %s vs %s", treat, ref), x="log2FC", y="-log10(FDR)") +
     theme_minimal()
print(g); dev.off()

# MDS plot on logCPM
mds_pdf <- file.path(out_dir, sprintf("PCA_plot_padj%g_fc%g.pdf", padj_cutoff, fc_cutoff))
grDevices::cairo_pdf(mds_pdf, width=7, height=6)
plotMDS(cpm(dge, log=TRUE), labels = si$sample_id, col = as.integer(group))
title(main=sprintf("MDS (edgeR) %s vs %s", treat, ref))
dev.off()

# Sample distance heatmap (Pearson corr on logCPM)
logcpm <- cpm(dge, log=TRUE)
cr <- cor(logcpm, method="pearson")
hm_pdf <- file.path(out_dir, sprintf("Sample_distance_heatmap_padj%g_fc%g.pdf", padj_cutoff, fc_cutoff))
grDevices::cairo_pdf(hm_pdf, width=7, height=6)
dfm <- as.data.frame(as.table(cr)); names(dfm) <- c("Var1","Var2","value")
gg <- ggplot(dfm, aes(Var1, Var2, fill=value)) + geom_tile() + 
      scale_fill_gradient(low="white", high="black") +
      theme_minimal() + theme(axis.text.x=element_text(angle=45,hjust=1)) +
      labs(title=sprintf("Sample correlation (edgeR) %s vs %s", treat, ref), x="", y="", fill="corr")
print(gg); dev.off()

# Top genes heatmap (z-score by gene)
sig_order <- sig[order(FDR)]
topN <- head(sig_order$gene_id, 30)
if (length(topN) >= 2) {
  z <- t(scale(t(logcpm[topN,,drop=FALSE])))
  z[is.na(z)] <- 0
  long <- as.data.frame(as.table(z)); names(long) <- c("gene","sample","z")
  tg_pdf <- file.path(out_dir, sprintf("Top_genes_heatmap_padj%g_fc%g.pdf", padj_cutoff, fc_cutoff))
  grDevices::cairo_pdf(tg_pdf, width=7, height=8)
  gg <- ggplot(long, aes(sample, gene, fill=z)) + geom_tile() +
        scale_fill_gradient2(low="#2166ac", mid="white", high="#b2182b", midpoint=0) +
        theme_minimal() + theme(axis.text.x=element_text(angle=45,hjust=1)) +
        labs(title=sprintf("Top genes (edgeR) %s vs %s", treat, ref), x="", y="", fill="z")
  print(gg); dev.off()
}

# meta
meta <- file.path(out_dir, "run_meta.txt")
con <- file(meta, open="a")
writeLines(c(
  paste("project_dir:", project_dir),
  paste("genome:", genome_key),
  paste("treat:", treat),
  paste("ref:", ref),
  paste("q:", padj_cutoff),
  paste("fc:", fc_cutoff)
), con)
sink(con, append=TRUE); print(sessionInfo()); sink(); close(con)
