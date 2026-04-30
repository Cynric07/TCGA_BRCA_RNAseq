# =============================================================================
# TCGA-BRCA RNA-seq Analysis Pipeline
# Step 5: ID Translation & Significant Gene Extraction
# =============================================================================
# Converts Ensembl IDs → Gene Symbols + Entrez IDs
# Extracts significant DEGs for visualization and enrichment
# =============================================================================

suppressPackageStartupMessages({
  library(org.Hs.eg.db)
  library(clusterProfiler)
  library(tidyverse)
  library(here)
})

# -----------------------------------------------------------------------------
# 5.1  Load DESeq2 results
# -----------------------------------------------------------------------------

cat(" Loading DESeq2 results...\n")
res_df <- readRDS(here("results", "deseq2_results_full.rds"))

cat(sprintf("   Total genes in results : %d\n", nrow(res_df)))

# -----------------------------------------------------------------------------
# 5.2  Map Ensembl IDs → Gene Symbols and Entrez IDs
# -----------------------------------------------------------------------------

cat(" Translating gene IDs...\n")

# Map to gene symbol
res_df$symbol <- mapIds(
  org.Hs.eg.db,
  keys      = res_df$ensembl_id,
  column    = "SYMBOL",
  keytype   = "ENSEMBL",
  multiVals = "first"
)

# Map to Entrez ID (needed for KEGG)
res_df$entrez <- mapIds(
  org.Hs.eg.db,
  keys      = res_df$ensembl_id,
  column    = "ENTREZID",
  keytype   = "ENSEMBL",
  multiVals = "first"
)

# Map to gene full name/description
res_df$description <- mapIds(
  org.Hs.eg.db,
  keys      = res_df$ensembl_id,
  column    = "GENENAME",
  keytype   = "ENSEMBL",
  multiVals = "first"
)

cat(sprintf("   Genes mapped to Symbol : %d / %d\n",
            sum(!is.na(res_df$symbol)), nrow(res_df)))
cat(sprintf("   Genes mapped to Entrez : %d / %d\n",
            sum(!is.na(res_df$entrez)), nrow(res_df)))

# -----------------------------------------------------------------------------
# 5.3  Extract significant DEGs
#      Threshold: padj < 0.05 AND |log2FoldChange| > 1
# -----------------------------------------------------------------------------

sig_genes <- res_df %>%
  filter(
    !is.na(padj),
    padj            < 0.05,
    abs(log2FoldChange) > 1
  ) %>%
  arrange(padj)

cat(sprintf("\n🎯 Significant DEGs (padj < 0.05, |LFC| > 1): %d\n", nrow(sig_genes)))
cat(sprintf("   Up-regulated in Tumor  : %d\n", sum(sig_genes$log2FoldChange > 0)))
cat(sprintf("   Down-regulated in Tumor: %d\n", sum(sig_genes$log2FoldChange < 0)))

# Top 20 by adjusted p-value
cat("\n🔝 Top 20 most significant DEGs:\n")
sig_genes %>%
  dplyr::select(ensembl_id, symbol, log2FoldChange, padj, significance) %>%
  head(20) %>%
  print()

# -----------------------------------------------------------------------------
# 5.4  Build ranked gene list for GSEA (all genes, sorted by LFC)
# -----------------------------------------------------------------------------

# Use all genes with valid Entrez IDs and LFC values
ranked_genes <- res_df %>%
  filter(!is.na(entrez), !is.na(log2FoldChange)) %>%
  arrange(desc(log2FoldChange))

# Named numeric vector: Entrez ID → log2FoldChange
gene_list <- ranked_genes$log2FoldChange
names(gene_list) <- ranked_genes$entrez

cat(sprintf("\n📋 Ranked gene list for GSEA: %d genes\n", length(gene_list)))

# -----------------------------------------------------------------------------
# 5.5  Save all outputs
# -----------------------------------------------------------------------------

# Full annotated results
saveRDS(res_df,     here("results", "deseq2_results_annotated.rds"))
write_csv(res_df,   here("results", "deseq2_results_annotated.csv"))

# Significant DEGs only
saveRDS(sig_genes,  here("results", "significant_DEGs.rds"))
write_csv(sig_genes, here("results", "significant_DEGs.csv"))

# Ranked gene list
saveRDS(gene_list,  here("results", "ranked_gene_list_entrez.rds"))

cat("\n✅ Saved:\n")
cat("   results/deseq2_results_annotated.csv\n")
cat("   results/significant_DEGs.csv\n")
cat("   results/ranked_gene_list_entrez.rds\n")