#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(fgsea)
  library(decoupleR); library(grDevices); library(stats); library(pheatmap)
})

# ============ Paper-style theme (falls back if no R_theme.R) ============
use_cairo <- function(path, w=7, h=6) grDevices::cairo_pdf(filename=path, width=w, height=h)
theme_paper <- function(base_size=11, base_family="Helvetica"){
  th <- theme_minimal(base_size=base_size, base_family=base_family) +
    theme(
      plot.title=element_text(face="bold", hjust=0, size=base_size+1),
      axis.title=element_text(face="bold"),
      axis.text=element_text(color="#333333"),
      panel.grid.major=element_line(size=0.3, colour="#E9E9E9"),
      panel.grid.minor=element_blank(),
      legend.position="right",
      legend.title=element_text(face="bold")
    )
  th
}
if (file.exists("R_theme.R")) {
  # 允许你自定义；若未定义 theme_paper 则使用内置
  try(source("R_theme.R"), silent=TRUE)
}
if (!exists("theme_paper")) theme_paper <- get("theme_paper", inherits=FALSE)

# 一致的配色（Up/Down/NS）
col_up   <- "#D8573B"
col_down <- "#3B78B2"
col_ns   <- "#BDBDBD"

# ============ CLI ============
raw <- commandArgs(trailingOnly=TRUE)
message("[CLI] raw args: ", paste(raw, collapse=" | "))

kv <- list(project=NULL, genome="hg38", treat=NULL, ref=NULL, q="0.05", fc="1")
positional <- character(0); i <- 1; n <- length(raw); known <- c("project","genome","treat","ref","q","fc")
while (i <= n) {
  tok <- raw[i]; if (tok == "--") { i <- i + 1; next }
  keytok <- sub("^--", "", tok)
  if (grepl("=", keytok, fixed=TRUE)) { sp <- strsplit(keytok, "=", fixed=TRUE)[[1]]; if (length(sp)==2 && nzchar(sp[1])) kv[[sp[1]]] <- sp[2]; i <- i + 1; next }
  if (keytok %in% known) { if (i < n) { nxt <- raw[i+1]; if (nxt != "--") { kv[[keytok]] <- nxt; i <- i + 1 } } } else positional <- c(positional, tok)
  i <- i + 1
}
if (is.null(kv$project) && length(positional)>=1) kv$project <- positional[1]
if (is.null(kv$genome)  && length(positional)>=2) kv$genome  <- positional[2]
if (is.null(kv$treat)   && length(positional)>=3) kv$treat   <- positional[3]
if (is.null(kv$ref)     && length(positional)>=4) kv$ref     <- positional[4]

stop_if_missing <- function(x,msg){ if (is.null(x) || is.na(x) || x=="") stop(msg, call.=FALSE) }
stop_if_missing(kv$project, "Required: project")
stop_if_missing(kv$treat,   "Required: treat")
stop_if_missing(kv$ref,     "Required: ref")

# ============ Paths (relative to 00_scripts/) ============
ROOT <- ".."
PROJECT_DIR <- file.path(ROOT, "02_projects", kv$project)
GENOME <- kv$genome; TREAT <- kv$treat; REF <- kv$ref
q_cut <- as.numeric(kv$q); fc_cut <- as.numeric(kv$fc)

EXTRAS_DIR <- file.path(PROJECT_DIR, "Results", "Extras")
DESEQ_DIR  <- file.path(PROJECT_DIR, "Results", "DESeq2")
EDGER_DIR  <- file.path(PROJECT_DIR, "Results", "edgeR")
dir.create(EXTRAS_DIR, showWarnings=FALSE, recursive=TRUE)

GENESET_DIR <- file.path(ROOT, "01_reference", GENOME, "genesets")
DEC_DIR     <- file.path(GENESET_DIR, "decoupler")

# ============ IO helpers ============
exists_log <- function(label, p) { if (file.exists(p)) { message("  ✓ ", label, ": ", p); TRUE } else { message("  ✗ ", label, " MISSING: ", p); FALSE } }

# ============ Input CSVs ============
ds_csv <- file.path(DESEQ_DIR, sprintf("%s_vs_%s_DESeq2_results_q%g_fc%g.csv", TREAT, REF, q_cut, fc_cut))
er_csv <- file.path(EDGER_DIR, sprintf("%s_vs_%s_edgeR_results_q%g_fc%g.csv", TREAT, REF, q_cut, fc_cut))

cat("============================================\n")
cat("🧩 Visualization & Enrichment (fgsea + decoupleR)\n")
cat("============================================\n")
cat(sprintf("Project: %s\nGenome: %s\nTreatment: %s\nReference: %s\nq (FDR cutoff): %g\nlog2FC cutoff: %g\n\n",
            basename(PROJECT_DIR), GENOME, TREAT, REF, q_cut, fc_cut))
cat(sprintf("📁 DESeq2 CSV: %s\n", ds_csv))
cat(sprintf("📁 edgeR  CSV: %s\n\n", er_csv))

ds <- if (file.exists(ds_csv)) fread(ds_csv) else NULL
er <- if (file.exists(er_csv)) fread(er_csv) else NULL

theme_set(theme_paper())

# ============ Volcano (统一风格) ============
plot_volcano <- function(dt, method=c("DESeq2","edgeR")) {
  method <- match.arg(method)
  if (method=="DESeq2") {
    req <- c("log2FoldChange","padj","gene_symbol"); if (!all(req %in% names(dt))) return(invisible())
    df <- copy(dt)
    df[, sig := fifelse(padj < q_cut & abs(log2FoldChange) >= fc_cut,
                        fifelse(log2FoldChange>=fc_cut, "Up","Down"), "NS")]
    df[, neglog10p := -log10(pmax(padj, 1e-300))]
    out <- file.path(DESEQ_DIR, sprintf("Volcano_DESeq2_%s_vs_%s_q%g_fc%g.pdf", TREAT, REF, q_cut, fc_cut))
    xcol <- "log2FoldChange"; ycol <- "neglog10p"
  } else {
    req <- c("logFC","FDR","gene_symbol"); if (!all(req %in% names(dt))) return(invisible())
    df <- copy(dt)
    df[, sig := fifelse(FDR < q_cut & abs(logFC) >= fc_cut,
                        fifelse(logFC>=fc_cut, "Up","Down"), "NS")]
    df[, neglog10p := -log10(pmax(FDR, 1e-300))]
    out <- file.path(EDGER_DIR, sprintf("Volcano_edgeR_%s_vs_%s_q%g_fc%g.pdf", TREAT, REF, q_cut, fc_cut))
    xcol <- "logFC"; ycol <- "neglog10p"
  }
  cols <- c(Down=col_down, Up=col_up, NS=col_ns)
  use_cairo(out, 8, 6)
  g <- ggplot(df, aes(x=.data[[xcol]], y=.data[[ycol]], color=sig)) +
       geom_point(alpha=0.7, size=1) +
       scale_color_manual(values=cols) +
       geom_vline(xintercept=c(-fc_cut, fc_cut), linetype="dashed") +
       geom_hline(yintercept=-log10(q_cut), linetype="dashed") +
       labs(x="log2FC", y="-log10(FDR)", color="Status") + guides(color=guide_legend(override.aes=list(size=3)))
  print(g); dev.off()
}
if (!is.null(ds)) plot_volcano(ds, "DESeq2")
if (!is.null(er)) plot_volcano(er, "edgeR")

# ============ edgeR parity outputs + MA plot（统一风格） ============
if (!is.null(er)) {
  all_csv <- file.path(EDGER_DIR, sprintf("%s_vs_%s_all_results_FDR%g_fc%g.csv", TREAT, REF, q_cut, fc_cut)); fwrite(er, all_csv)
  if (all(c("FDR","logFC") %in% names(er))) {
    sig <- er[FDR < q_cut & abs(logFC) >= fc_cut]
    sig_csv <- file.path(EDGER_DIR, sprintf("%s_vs_%s_significant_FDR%g_fc%g.csv", TREAT, REF, q_cut, fc_cut)); fwrite(sig, sig_csv)
  }
  if (all(c("logCPM","logFC") %in% names(er))) {
    out <- file.path(EDGER_DIR, sprintf("MA_edgeR_%s_vs_%s_q%g_fc%g.pdf", TREAT, REF, q_cut, fc_cut))
    use_cairo(out, 6, 5)
    g <- ggplot(er, aes(x=logCPM, y=logFC)) + geom_point(alpha=.6, size=.8, color="#5C6F7B") +
         geom_hline(yintercept=c(-fc_cut, fc_cut), linetype="dashed") +
         labs(x="logCPM", y="log2FC")
    print(g); dev.off()
  }
}

# ============ Venn-like intersection CSV（五列） ============
if (!is.null(ds) && !is.null(er)) {
  ok_ds <- all(c("gene_symbol","padj","log2FoldChange") %in% names(ds))
  ok_er <- all(c("gene_symbol","FDR","logFC") %in% names(er))
  if (ok_ds && ok_er) {
    ds_sig <- ds[padj < q_cut & abs(log2FoldChange) >= fc_cut, .(gene_symbol, log2FoldChange, padj)]
    er_sig <- er[FDR  < q_cut & abs(logFC)          >= fc_cut, .(gene_symbol, logFC, FDR)]
    inter <- merge(ds_sig, er_sig, by="gene_symbol", all=FALSE)
    out_inter <- file.path(EXTRAS_DIR, sprintf("CommonGenes_DESeq2_edgeR_%s_vs_%s_q%g_fc%g.csv", TREAT, REF, q_cut, fc_cut))
    fwrite(inter, out_inter); message("[Venn] intersection n=", nrow(inter), " -> ", out_inter)
  }
}

# ============ fgsea（保持不变，主题统一） ============
rank_from <- function(dt, method) {
  if (method=="DESeq2" && all(c("log2FoldChange","padj","gene_symbol") %in% names(dt))) {
    dt <- dt[!is.na(gene_symbol)]
    r <- dt[, setNames(sign(log2FoldChange) * -log10(pmax(padj,1e-300)), gene_symbol)]
    return(sort(r, decreasing=TRUE))
  }
  if (method=="edgeR" && all(c("logFC","FDR","gene_symbol") %in% names(dt))) {
    dt <- dt[!is.na(gene_symbol)]
    r <- dt[, setNames(sign(logFC) * -log10(pmax(FDR,1e-300)), gene_symbol)]
    return(sort(r, decreasing=TRUE))
  }
  NULL
}
ranks <- if (!is.null(ds)) rank_from(ds, "DESeq2") else if (!is.null(er)) rank_from(er, "edgeR") else NULL

run_fgsea <- function(ranks, gmt_file, tag) {
  message("[fgsea] ", tag)
  if (is.null(ranks)) { message("  - ranks NULL; skip"); return(NULL) }
  if (!exists_log("GMT", gmt_file)) return(NULL)
  pathways <- gmtPathways(gmt_file)
  res <- fgseaMultilevel(pathways=pathways, stats=ranks, minSize=10, maxSize=2000)
  setDT(res); setorder(res, padj)
  csv <- file.path(EXTRAS_DIR, sprintf("fgsea_%s_%s_vs_%s.csv", tag, TREAT, REF))
  pdf <- file.path(EXTRAS_DIR, sprintf("fgsea_%s_top20_%s_vs_%s.pdf", tag, TREAT, REF))
  fwrite(res, csv)
  use_cairo(pdf, 8, 10)
  topn <- head(res[order(padj)], 20)[, .(pathway, NES, padj)]
  g <- ggplot(topn, aes(NES, reorder(pathway, NES))) + geom_point(size=2) +
       labs(title=paste0("fgsea top20: ", tag), x="NES", y="") + theme_paper()
  print(g); dev.off()
  message("  - wrote: ", csv, " & ", pdf)
  res
}
if (!is.null(ranks)) {
  run_fgsea(ranks, file.path(GENESET_DIR, "h.all.v2025.1.Hs.symbols.gmt"), "Hallmark")
  run_fgsea(ranks, file.path(GENESET_DIR, "c2.cp.kegg_medicus.v2025.1.Hs.symbols.gmt"), "KEGG")
  run_fgsea(ranks, file.path(GENESET_DIR, "c5.go.bp.v2025.1.Hs.symbols.gmt"), "GO_BP")
  run_fgsea(ranks, file.path(GENESET_DIR, "c5.go.cc.v2025.1.Hs.symbols.gmt"), "GO_CC")
  run_fgsea(ranks, file.path(GENESET_DIR, "c5.go.mf.v2025.1.Hs.symbols.gmt"), "GO_MF")
}

# ============ decoupleR（CSV + 统一美学的条形图/热图） ============
load_regulon <- function(tsv_path) {
  message("[decoupleR] reading ", tsv_path)
  if (!exists_log("regulon", tsv_path)) return(NULL)
  net <- tryCatch(fread(tsv_path, sep="\t", header=TRUE, data.table=TRUE, quote="\""),
                  error=function(e) NULL)
  if (is.null(net)) net <- fread(tsv_path)
  nms <- names(net)
  if (all(c("gene","pathway","weight") %in% nms)) {
    message("[decoupleR] detected PROGENy columns: ", paste(nms, collapse=","))
    return(net[, .(source=pathway, target=gene, weight=weight)])
  }
  if (all(c("tf","target") %in% nms)) {
    message("[decoupleR] detected DoRothEA columns: ", paste(nms, collapse=","))
    if ("confidence" %in% nms) {
      wmap <- c(A=1, B=0.8, C=0.6, D=0.4, E=0.2); net[, weight := wmap[as.character(confidence)]]; net[is.na(weight), weight := 0.2]
    } else if (!"weight" %in% nms) { net[, weight := 1] }
    if (!"mor" %in% nms) net[, mor := NA_real_]
    return(net[, .(source=tf, target=target, weight=weight, mor=mor)])
  }
  message("[decoupleR] unknown columns: ", paste(nms, collapse=",")); NULL
}
dec_run <- function(de_dt, tsv, label) {
  if (is.null(de_dt)) { message("[decoupleR] de_dt NULL; skip ", label); return(NULL) }
  if (!all(c("gene_symbol","log2FoldChange","padj") %in% names(de_dt))) { message("[decoupleR] columns missing; skip ", label); return(NULL) }
  exp <- data.frame(stat = de_dt$log2FoldChange, row.names = de_dt$gene_symbol, check.names = FALSE)
  mat <- as.matrix(exp)   # rows = genes, 1-column
  net <- load_regulon(tsv); if (is.null(net) || nrow(net)==0) return(NULL)
  df_net <- as.data.frame(net)
  message("[decoupleR] network size: ", nrow(df_net), " edges, ", length(unique(df_net$source)), " regulators")
  if ("mor" %in% colnames(df_net)) {
    res <- decoupleR::run_wmean(mat = mat, net = df_net, .source="source", .target="target", .mor="mor", times=100, minsize=5)
  } else {
    res <- decoupleR::run_wmean(mat = mat, net = df_net, .source="source", .target="target", times=100, minsize=5)
  }
  res$label <- label; res
}

progeny_tsv  <- file.path(DEC_DIR, "progeny_human_weights.tsv")
dorothea_tsv <- file.path(DEC_DIR, "dorothea_hs.tsv")
pr <- dec_run(ds, progeny_tsv,  "PROGENy")
ct <- dec_run(ds, dorothea_tsv, "DoRothEA")
if (!is.null(pr)) fwrite(pr, file.path(EXTRAS_DIR, sprintf("decoupler_PROGENy_%s_vs_%s.csv", TREAT, REF)))
if (!is.null(ct)) fwrite(ct, file.path(EXTRAS_DIR, sprintf("decoupler_DoRothEA_%s_vs_%s.csv", TREAT, REF)))

plot_dec_rank <- function(df, label, topn=15) {
  if (is.null(df)) return()
  nm <- names(df)
  score_col <- if ("score" %in% nm) "score" else if ("activity" %in% nm) "activity" else if ("norm" %in% nm) "norm" else if ("stat" %in% nm) "stat" else nm[which(nm %in% c("estimate","value"))[1]]
  if (is.na(score_col) || is.null(score_col)) return()
  setDT(df)
  df_plot <- df[, .(source, score=get(score_col))][!is.na(score)]
  setorder(df_plot, -score); up <- head(df_plot, topn)
  setorder(df_plot,  score); down <- head(df_plot, topn)
  out_up   <- file.path(EXTRAS_DIR, sprintf("decoupler_%s_top%d_up_%s_vs_%s.pdf", label, topn, TREAT, REF))
  out_down <- file.path(EXTRAS_DIR, sprintf("decoupler_%s_top%d_down_%s_vs_%s.pdf", label, topn, TREAT, REF))
  use_cairo(out_up, 7, 6)
  print(ggplot(up, aes(x=score, y=reorder(source, score))) + geom_col(fill=col_up) +
        labs(title=paste0(label, " top+", topn), x="activity", y="regulator"))
  dev.off()
  use_cairo(out_down, 7, 6)
  print(ggplot(down, aes(x=score, y=reorder(source, score))) + geom_col(fill=col_down) +
        labs(title=paste0(label, " top-", topn), x="activity", y="regulator"))
  dev.off()
}
heatmap_dec <- function(df, label, topn=50) {
  if (is.null(df)) return()
  nm <- names(df)
  score_col <- if ("score" %in% nm) "score" else if ("activity" %in% nm) "activity" else if ("norm" %in% nm) "norm" else if ("stat" %in% nm) "stat" else nm[which(nm %in% c("estimate","value"))[1]]
  if (is.na(score_col) || is.null(score_col)) return()
  setDT(df)
  dfp <- unique(df[, .(source, score=get(score_col))])[!is.na(score)]
  dfp[, abs_score := abs(score)]; setorder(dfp, -abs_score)
  dfp <- head(dfp, topn)
  mat <- matrix(dfp$score, nrow=length(dfp$score), dimnames=list(dfp$source, "activity"))
  out <- file.path(EXTRAS_DIR, sprintf("decoupler_%s_top%d_heatmap_%s_vs_%s.pdf", label, topn, TREAT, REF))
  use_cairo(out, 6, 8)
  pheatmap::pheatmap(mat, cluster_rows=TRUE, cluster_cols=FALSE, main=paste0(label, " activity"),
                     color=colorRampPalette(c("#3B78B2","#F0F0F0","#D8573B"))(255), fontsize=10, border_color=NA)
  dev.off()
}
plot_dec_rank(pr, "PROGENy", topn=15); plot_dec_rank(ct, "DoRothEA", topn=15)
heatmap_dec(pr, "PROGENy", topn=50);   heatmap_dec(ct, "DoRothEA", topn=50)

cat("✅ Extras completed. Outputs in: ", EXTRAS_DIR, "\n")
