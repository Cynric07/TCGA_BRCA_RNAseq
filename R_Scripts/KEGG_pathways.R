# =============================================================================
# TCGA-BRCA RNA-seq Analysis Pipeline
# Step 8: KEGG Pathway Analysis
# =============================================================================
# Outputs:
#   results/KEGG_enrichment_results.csv
#   figures/KEGG_barplot.png
#   figures/KEGG_dotplot.png
#   figures/KEGG_emapplot.png
#   figures/KEGG_pathview_*.png  (one per top pathway)
# =============================================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(pathview)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(tidyverse)
  library(here)
})

# -----------------------------------------------------------------------------
# 8.1  Load data
# -----------------------------------------------------------------------------

cat(" Loading gene lists...\n")
sig_genes <- readRDS(here("results", "significant_DEGs.rds"))
gene_list <- readRDS(here("results", "ranked_gene_list_entrez.rds"))
res_df    <- readRDS(here("results", "deseq2_results_annotated.rds"))

# Significant gene Entrez IDs
sig_entrez <- sig_genes %>%
  filter(!is.na(entrez)) %>%
  pull(entrez) %>%
  unique()

# Background universe
universe <- res_df %>%
  filter(!is.na(entrez)) %>%
  pull(entrez) %>%
  unique()

# =============================================================================
# 8.2  KEGG Over-Representation Analysis
# =============================================================================

cat(" Running KEGG enrichment analysis...\n")

kegg_ora <- enrichKEGG(
  gene          = sig_entrez,
  universe      = universe,
  organism      = "hsa",            # hsa = Homo sapiens
  keyType       = "ncbi-geneid",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.10
)

cat(sprintf("   KEGG pathways enriched: %d\n", nrow(kegg_ora)))

# Convert gene IDs to symbols for readability
kegg_ora <- setReadable(kegg_ora, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

# Save results
write_csv(
  as.data.frame(kegg_ora),
  here("results", "KEGG_enrichment_results.csv")
)

# =============================================================================
# 8.3  KEGG Barplot
# =============================================================================

cat(" Plotting KEGG barplot...\n")

kegg_bar <- barplot(
  kegg_ora,
  showCategory = 20,
  title        = "KEGG Pathway Enrichment — Top 20 Pathways\nTCGA-BRCA Tumor vs Normal",
  font.size    = 10
) + theme(plot.title = element_text(face = "bold"))

ggsave(here("figures", "KEGG_barplot.png"),
       plot = kegg_bar, width = 10, height = 8, dpi = 300)
cat("   ✅ Saved: figures/KEGG_barplot.png\n")

# =============================================================================
# 8.4  KEGG Dotplot
# =============================================================================

cat(" Plotting KEGG dotplot...\n")

kegg_dot <- dotplot(
  kegg_ora,
  showCategory = 20,
  title        = "KEGG Pathway Dotplot — TCGA-BRCA",
  font.size    = 10,
  color        = "p.adjust"
) + theme(plot.title = element_text(face = "bold"))

ggsave(here("figures", "KEGG_dotplot.png"),
       plot = kegg_dot, width = 10, height = 8, dpi = 300)
cat("   ✅ Saved: figures/KEGG_dotplot.png\n")

# =============================================================================
# 8.5  KEGG Enrichment Map
# =============================================================================

cat(" Plotting KEGG enrichment map...\n")

kegg_pairwise <- pairwise_termsim(kegg_ora)

kegg_emap <- emapplot(
  kegg_pairwise,
  showCategory        = 20
) +
  labs(title = "KEGG Enrichment Map — TCGA-BRCA") +
  theme(plot.title = element_text(face = "bold"))

ggsave(here("figures", "KEGG_emapplot.png"),
       plot = kegg_emap, width = 12, height = 10, dpi = 300)
cat("   ✅ Saved: figures/KEGG_emapplot.png\n")

# =============================================================================
# 8.6  pathview — Paint fold changes onto KEGG pathway diagrams
# =============================================================================

cat("️  Generating pathview diagrams for top 5 KEGG pathways...\n")

# Top 5 enriched pathways
top_pathways <- as.data.frame(kegg_ora) %>%
  arrange(p.adjust) %>%
  head(5) %>%
  pull(ID)

cat(sprintf("   Top pathways: %s\n", paste(top_pathways, collapse = ", ")))

# Named vector of fold changes (Entrez → LFC)
fc_entrez           <- res_df$log2FoldChange
names(fc_entrez)    <- res_df$entrez
fc_entrez           <- fc_entrez[!is.na(names(fc_entrez))]

# Output pathview PNGs to figures/
for (pathway_id in top_pathways) {
  tryCatch({
    pathview(
      gene.data   = fc_entrez,
      pathway.id  = pathway_id,
      species     = "hsa",
      out.suffix  = "TCGA_BRCA",
      kegg.dir    = here("figures"),
      gene.idtype = "entrez",
      limit       = list(gene = 3, cpd = 1)
    )
    
    # Move generated file to figures folder
    generated <- list.files(".", pattern = paste0(pathway_id, ".*\\.png"), full.names = TRUE)
    if (length(generated) > 0) {
      file.copy(generated, here("figures", basename(generated)), overwrite = TRUE)
      file.remove(generated)
    }
    
    cat(sprintf("   ✅ Pathview saved for %s\n", pathway_id))
  }, error = function(e) {
    cat(sprintf("   ⚠️  Skipped %s: %s\n", pathway_id, e$message))
  })
}

# Save KEGG object
saveRDS(kegg_ora, here("results", "KEGG_ora_object.rds"))

cat("\n✅ KEGG Pathway Analysis complete.\n")
cat("\n Full pipeline complete! All results in results/ and figures/\n")