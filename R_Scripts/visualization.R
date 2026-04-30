# =============================================================================
# TCGA-BRCA RNA-seq Analysis Pipeline
# Step 6: Visualization — Volcano Plot & DEG Heatmap
# =============================================================================
# Outputs:
#   figures/volcano_plot.png
#   figures/DEG_heatmap.png
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
  library(tidyverse)
  library(here)
})

# -----------------------------------------------------------------------------
# 6.1  Load data
# -----------------------------------------------------------------------------

cat(" Loading annotated results...\n")
res_df    <- readRDS(here("results", "deseq2_results_annotated.rds"))
sig_genes <- readRDS(here("results", "significant_DEGs.rds"))
vsd       <- readRDS(here("data",    "vsd.rds"))

# =============================================================================
# VISUALIZATION 1 — Volcano Plot
# =============================================================================

cat(" Building volcano plot...\n")

# Color scheme
sig_colors <- c(
  "Up in Tumor"     = "#D6604D",
  "Down in Tumor"   = "#2166AC",
  "Not Significant" = "grey70",
  "Excluded"        = "grey90"
)

# Identify top genes to label (top 15 up + top 15 down by |LFC|)
top_labels <- sig_genes %>%
  filter(!is.na(symbol)) %>%
  group_by(significance) %>%
  slice_max(order_by = abs(log2FoldChange), n = 15) %>%
  ungroup()

# Build plot
volcano_plot <- res_df %>%
  filter(!is.na(padj)) %>%
  ggplot(aes(
    x     = log2FoldChange,
    y     = -log10(padj),
    color = significance
  )) +
  
  # All points
  geom_point(size = 1, alpha = 0.5) +
  
  # Threshold lines
  geom_hline(yintercept = -log10(0.05), linetype = "dashed",
             color = "black", linewidth = 0.5) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed",
             color = "black", linewidth = 0.5) +
  
  # Gene labels (non-overlapping)
  geom_text_repel(
    data          = top_labels,
    aes(label     = symbol),
    size          = 2.8,
    max.overlaps  = 20,
    segment.color = "grey50",
    segment.size  = 0.3,
    show.legend   = FALSE
  ) +
  
  # Colors
  scale_color_manual(
    values = sig_colors,
    name   = "Regulation"
  ) +
  
  # Axis limits
  xlim(c(-10, 10)) +
  
  # Labels
  labs(
    title    = "Volcano Plot — TCGA-BRCA Tumor vs Normal",
    subtitle = sprintf(
      "%d up-regulated | %d down-regulated  (padj < 0.05, |LFC| > 1)",
      sum(sig_genes$significance == "Up in Tumor"),
      sum(sig_genes$significance == "Down in Tumor")
    ),
    x = expression(log[2]~"Fold Change  (Tumor / Normal)"),
    y = expression(-log[10]~"Adjusted p-value")
  ) +
  
  # Annotation boxes in corners
  annotate("text", x =  8, y = max(-log10(res_df$padj), na.rm = TRUE) * 0.95,
           label = paste0("Up: ", sum(sig_genes$significance == "Up in Tumor")),
           color = "#D6604D", fontface = "bold", size = 4) +
  annotate("text", x = -8, y = max(-log10(res_df$padj), na.rm = TRUE) * 0.95,
           label = paste0("Down: ", sum(sig_genes$significance == "Down in Tumor")),
           color = "#2166AC", fontface = "bold", size = 4) +
  
  theme_classic(base_size = 13) +
  theme(
    plot.title    = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10, color = "grey40"),
    legend.position = "right"
  )

ggsave(
  here("figures", "volcano_plot.png"),
  plot   = volcano_plot,
  width  = 10,
  height = 7,
  dpi    = 300
)

cat("   ✅ Saved: figures/volcano_plot.png\n")

# =============================================================================
# VISUALIZATION 2 — DEG Heatmap (Top 50 DEGs)
# =============================================================================

cat(" Building DEG heatmap...\n")

# Take top 50 DEGs by adjusted p-value
top50 <- sig_genes %>%
  filter(!is.na(symbol)) %>%
  slice_head(n = 50) %>%
  pull(ensembl_id)

# Extract VST counts for these genes
heatmap_mat <- assay(vsd)[top50, ]

# Replace Ensembl IDs with gene symbols as row names
gene_symbols <- sig_genes %>%
  filter(ensembl_id %in% top50) %>%
  dplyr::select(ensembl_id, symbol) %>%
  deframe()

rownames(heatmap_mat) <- gene_symbols[rownames(heatmap_mat)]

# Z-score scale each gene across samples
heatmap_scaled <- t(scale(t(heatmap_mat)))

# Annotation bar on top of heatmap
annotation_col <- data.frame(
  Condition = vsd$condition,
  row.names = colnames(vsd)
)

annotation_colors <- list(
  Condition = c("Normal" = "#2166AC", "Tumor" = "#D6604D")
)

# Color gradient
heat_colors <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)

png(
  here("figures", "DEG_heatmap.png"),
  width  = 14,
  height = 10,
  units  = "in",
  res    = 300
)

pheatmap(
  heatmap_scaled,
  color              = heat_colors,
  annotation_col     = annotation_col,
  annotation_colors  = annotation_colors,
  cluster_rows       = TRUE,
  cluster_cols       = TRUE,
  show_colnames      = FALSE,
  show_rownames      = TRUE,
  fontsize_row       = 8,
  border_color       = NA,
  main               = "Top 50 DEGs — TCGA-BRCA Tumor vs Normal\n(Z-scored VST counts)",
  treeheight_row     = 30,
  treeheight_col     = 20
)

dev.off()

cat("   ✅ Saved: figures/DEG_heatmap.png\n")
cat("\n✅ All visualizations complete.\n")
