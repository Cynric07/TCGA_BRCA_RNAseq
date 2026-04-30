# =============================================================================
# TCGA-BRCA RNA-seq Analysis Pipeline
# Step 4: Rigorous Quality Control
# =============================================================================
# Outputs:
#   figures/QC_dispersion.png
#   figures/QC_MA_plot.png
#   figures/QC_PCA.png
#   figures/QC_sample_distances.png
#   figures/QC_mean_sd.png
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(vsn)
  library(pheatmap)
  library(RColorBrewer)
  library(ggplot2)
  library(tidyverse)
  library(here)
})

dir.create(here("figures"), showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 4.1  Load fitted DESeq2 object
# -----------------------------------------------------------------------------

cat("📂 Loading fitted DESeq2 object...\n")
dds <- readRDS(here("data", "dds_fitted.rds"))

# Color palette for condition
condition_colors <- c("Normal" = "#2166AC", "Tumor" = "#D6604D")

# =============================================================================
# QC PLOT 1 — Dispersion Estimates
# =============================================================================

cat(" Plotting dispersion estimates...\n")

png(here("figures", "QC_dispersion.png"),
    width = 8, height = 6, units = "in", res = 300)

plotDispEsts(dds,
             main = "TCGA-BRCA: Gene-wise Dispersion Estimates",
             cex  = 0.4)

dev.off()
cat("   ✅ Saved: figures/QC_dispersion.png\n")

# =============================================================================
# QC PLOT 2 — MA Plot (before and after LFC shrinkage)
# =============================================================================

cat(" Plotting MA plots...\n")

res_raw <- results(dds, contrast = c("condition", "Tumor", "Normal"), alpha = 0.05)

res_shrunk <- lfcShrink(
  dds,
  coef = "condition_Tumor_vs_Normal",
  type = "apeglm"
)

png(here("figures", "QC_MA_plot.png"),
    width = 14, height = 6, units = "in", res = 300)

par(mfrow = c(1, 2))

plotMA(res_raw, ylim = c(-5, 5),
       main = "MA Plot — Before LFC Shrinkage", cex = 0.4)
abline(h = c(-1, 1), col = "red", lwd = 1.5, lty = 2)

plotMA(res_shrunk, ylim = c(-5, 5),
       main = "MA Plot — After LFC Shrinkage (apeglm)", cex = 0.4)
abline(h = c(-1, 1), col = "red", lwd = 1.5, lty = 2)

par(mfrow = c(1, 1))
dev.off()

cat("   ✅ Saved: figures/QC_MA_plot.png\n")

# =============================================================================
# QC PLOT 3 — PCA Plot
# =============================================================================

cat(" Plotting PCA...\n")

# VST normalization (blind=FALSE uses the model, better for large datasets)
vsd <- vst(dds, blind = FALSE)

# Extract PCA data
pca_data    <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"), 1)

pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, color = condition)) +
  geom_point(size = 2, alpha = 0.7) +
  scale_color_manual(values = condition_colors) +
  labs(
    title    = "PCA — TCGA-BRCA Tumor vs Normal",
    subtitle = sprintf("VST-normalized counts | n = %d samples", ncol(dds)),
    x        = sprintf("PC1: %s%% variance", percent_var[1]),
    y        = sprintf("PC2: %s%% variance", percent_var[2]),
    color    = "Condition"
  ) +
  stat_ellipse(aes(color = condition), level = 0.95, linetype = 2) +
  theme_classic(base_size = 13) +
  theme(
    plot.title    = element_text(face = "bold", size = 14),
    legend.position = "right"
  )

ggsave(here("figures", "QC_PCA.png"),
       plot = pca_plot, width = 8, height = 6, dpi = 300)

cat("   ✅ Saved: figures/QC_PCA.png\n")

# =============================================================================
# QC PLOT 4 — Sample Distance Heatmap
# =============================================================================

cat(" Plotting sample distance heatmap...\n")

# Compute pairwise Euclidean distances between samples
sample_dists   <- dist(t(assay(vsd)))
dist_matrix    <- as.matrix(sample_dists)

# Annotation for heatmap
annotation_col <- data.frame(
  Condition = vsd$condition,
  row.names = colnames(vsd)
)

annotation_colors <- list(Condition = condition_colors)

colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

png(here("figures", "QC_sample_distances.png"),
    width = 12, height = 10, units = "in", res = 300)

pheatmap(
  dist_matrix,
  clustering_distance_rows = sample_dists,
  clustering_distance_cols = sample_dists,
  annotation_col           = annotation_col,
  annotation_colors        = annotation_colors,
  col                      = colors,
  show_rownames            = FALSE,
  show_colnames            = FALSE,
  main                     = "Sample-to-Sample Distances (VST)",
  fontsize                 = 10
)

dev.off()
cat("   ✅ Saved: figures/QC_sample_distances.png\n")

# =============================================================================
# QC PLOT 5 — Mean-SD Plot (check variance stabilization)
# =============================================================================

cat(" Plotting mean-SD...\n")

png(here("figures", "QC_mean_sd.png"),
    width = 8, height = 6, units = "in", res = 300)

meanSdPlot(assay(vsd), ranks = TRUE,
           main = "Mean-SD Plot (VST normalized)")

dev.off()
cat("   ✅ Saved: figures/QC_mean_sd.png\n")

# Save VST object for downstream use
saveRDS(vsd, here("data", "vsd.rds"))

cat("\n✅ All QC plots complete.\n")
