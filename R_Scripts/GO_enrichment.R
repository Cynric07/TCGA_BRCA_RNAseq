# =============================================================================
# TCGA-BRCA RNA-seq Analysis Pipeline
# Step 7: Gene Ontology (GO) Enrichment Analysis
# =============================================================================
# Outputs:
#   results/GO_enrichment_results.csv
#   figures/GO_barplot.png
#   figures/GO_dotplot.png
#   figures/GO_emapplot.png
#   figures/GO_cnetplot.png
# =============================================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(tidyverse)
  library(here)
})

# -----------------------------------------------------------------------------
# 7.1  Load significant DEGs
# -----------------------------------------------------------------------------

cat("📂 Loading significant DEGs...\n")
sig_genes <- readRDS(here("results", "significant_DEGs.rds"))
gene_list <- readRDS(here("results", "ranked_gene_list_entrez.rds"))

# Entrez IDs of significant DEGs only
sig_entrez <- sig_genes %>%
  filter(!is.na(entrez)) %>%
  pull(entrez) %>%
  unique()

# Background: all tested genes with Entrez IDs
res_df     <- readRDS(here("results", "deseq2_results_annotated.rds"))
universe   <- res_df %>%
  filter(!is.na(entrez)) %>%
  pull(entrez) %>%
  unique()

cat(sprintf("   Significant genes (with Entrez) : %d\n", length(sig_entrez)))
cat(sprintf("   Background universe             : %d\n", length(universe)))

# =============================================================================
# 7.2  Over-Representation Analysis (ORA) — enrichGO
# =============================================================================

cat("\n🔬 Running GO Over-Representation Analysis (all ontologies)...\n")

go_ora <- enrichGO(
  gene          = sig_entrez,
  universe      = universe,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "ALL",        # BP + MF + CC
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.10,
  readable      = TRUE          # convert IDs → symbols in output
)

cat(sprintf("   GO terms enriched: %d\n", nrow(go_ora)))

# Simplify redundant GO terms
go_ora_simplified <- simplify(
  go_ora,
  cutoff         = 0.6,
  by             = "p.adjust",
  select_fun     = min
)
cat(sprintf("   After simplification: %d terms\n", nrow(go_ora_simplified)))

# Save results
write_csv(
  as.data.frame(go_ora_simplified),
  here("results", "GO_enrichment_results.csv")
)

# =============================================================================
# 7.3  GO Barplot
# =============================================================================

cat("📊 Plotting GO barplot...\n")

go_bar <- barplot(
  go_ora_simplified,
  showCategory = 20,
  title        = "GO Enrichment — Top 20 Terms\nTCGA-BRCA Tumor vs Normal",
  font.size    = 10
) + theme(plot.title = element_text(face = "bold"))

ggsave(here("figures", "GO_barplot.png"),
       plot = go_bar, width = 10, height = 8, dpi = 300)
cat("   ✅ Saved: figures/GO_barplot.png\n")

# =============================================================================
# 7.4  GO Dotplot
# =============================================================================

cat("📊 Plotting GO dotplot...\n")

go_dot <- dotplot(
  go_ora_simplified,
  showCategory = 20,
  title        = "GO Enrichment Dotplot — TCGA-BRCA",
  font.size    = 10,
  color        = "p.adjust"
) + theme(plot.title = element_text(face = "bold"))

ggsave(here("figures", "GO_dotplot.png"),
       plot = go_dot, width = 10, height = 8, dpi = 300)
cat("   ✅ Saved: figures/GO_dotplot.png\n")

# =============================================================================
# 7.5  Enrichment Map (emapplot) — clusters related GO terms
# =============================================================================

cat("📊 Plotting enrichment map...\n")

go_pairwise <- pairwise_termsim(go_ora_simplified)

go_emap <- emapplot(
  go_pairwise,
  showCategory = 30
) +
  labs(title = "GO Enrichment Map — TCGA-BRCA") +
  theme(plot.title = element_text(face = "bold"))

ggsave(
  here("figures", "GO_emapplot.png"),
  go_emap,
  width = 10,
  height = 8,
  dpi = 300
)

cat("   ✅ Saved: figures/\GO_emapplot.pngn")
# =============================================================================
# 7.6  Gene-Concept Network (cnetplot)
# =============================================================================

cat("📊 Plotting gene-concept network...\n")

# Use fold changes to color genes in the network
fc_vector <- sig_genes$log2FoldChange
names(fc_vector) <- sig_genes$symbol

go_cnet <- cnetplot(
  go_ora_simplified,
  showCategory = 10,
  foldChange = fc_vector
) +
  scale_color_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#D6604D",
    midpoint = 0,
    name = "log2FC"
  ) +
  labs(title = "Gene-Concept Network — Top 10 GO Terms") +
  theme(plot.title = element_text(face = "bold"))

ggsave(
  here("figures", "GO_cnetplot.png"),
  plot = go_cnet,
  width = 14,
  height = 12,
  dpi = 300
)

cat("   ✅ Saved: figures/GO_cnetplot.png\n")

# Save GO object for downstream use
saveRDS(go_ora_simplified, here("results", "GO_ora_object.rds"))

cat("\n✅ GO Enrichment Analysis complete.\n")