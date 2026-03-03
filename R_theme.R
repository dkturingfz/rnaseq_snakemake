
# 统一的发表级可视化主题（无中文字符；注释可中文）
suppressPackageStartupMessages({ library(ggplot2) })

theme_paper <- function(base_size = 12, base_family = "Arial") {
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      panel.grid = element_blank(),
      axis.title = element_text(size = base_size*1.1),
      axis.text  = element_text(size = base_size*0.9, color = "black"),
      plot.title = element_text(size = base_size*1.3, face = "bold", hjust = 0.5),
      legend.position = "right",
      legend.title = element_text(size = base_size*1.0),
      legend.text  = element_text(size = base_size*0.9)
    )
}

# 两套简单调色板：vibrant（默认，美观）与 cb_safe（色盲友好）。
palette_vibrant <- c("#2E86AB","#F6C85F","#6FB07F","#9A5FAB","#FF6F61","#4E79A7","#59A14F","#EDC948")
palette_cb_safe <- c("#0072B2","#E69F00","#009E73","#D55E00","#CC79A7","#56B4E9","#F0E442","#999999")

palette_discrete <- function(n, scheme = c("vibrant","cb_safe")[1]) {
  pal <- if (scheme[1] == "cb_safe") palette_cb_safe else palette_vibrant
  if (n <= length(pal)) pal[1:n] else rep(pal, length.out = n)
}

scale_color_paper <- function(n = 8, scheme = c("vibrant","cb_safe")[1], ...) {
  scale_color_manual(values = palette_discrete(n, scheme), ...)
}
scale_fill_paper  <- function(n = 8, scheme = c("vibrant","cb_safe")[1], ...) {
  scale_fill_manual(values = palette_discrete(n, scheme), ...)
}
