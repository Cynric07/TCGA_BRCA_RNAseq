# =============================================================================
# TCGA-BRCA RNA-seq Analysis Pipeline
# Step 3: Statistical Modeling with DESeq2
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(tidyverse)
  library(here)
})

dir.create(here("results"), showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 3.1  Load cleaned data
# -----------------------------------------------------------------------------

cat(" Loading cleaned count matrix and metadata...\n")
count_matrix <- readRDS(here("data", "count_matrix_clean.rds"))
meta         <- readRDS(here("data", "metadata_clean.rds"))

# -----------------------------------------------------------------------------
# 3.2  Build DESeqDataSet
# -----------------------------------------------------------------------------

cat(" Building DESeqDataSet...\n")

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData   = meta,
  design    = ~ condition      # Tumor vs Normal
)

# Confirm reference level
dds$condition <- relevel(dds$condition, ref = "Normal")

cat(sprintf("   Reference level : %s\n", levels(dds$condition)[1]))
cat(sprintf("   Test level      : %s\n", levels(dds$condition)[2]))

# -----------------------------------------------------------------------------
# 3.3  Pre-filter (fast DESeq2 run — already filtered but good practice)
# -----------------------------------------------------------------------------

keep <- rowSums(counts(dds)) >= 10
dds  <- dds[keep, ]
cat(sprintf("✅ Genes in model: %d\n", nrow(dds)))

# -----------------------------------------------------------------------------
# 3.4  Run DESeq2
#      Internally performs:
#      1. estimateSizeFactors()  — normalize for sequencing depth
#      2. estimateDispersions()  — gene-wise + shrunken dispersions
#      3. nbinomWaldTest()       — Wald test for each gene
# -----------------------------------------------------------------------------

cat("\n Running DESeq2 (this may take a few minutes)...\n")
dds <- DESeq(dds, parallel = TRUE)   # parallel=TRUE speeds up large datasets

cat("✅ DESeq2 modeling complete.\n")

# -----------------------------------------------------------------------------
# 3.5  Extract results (before shrinkage — for reference)
# -----------------------------------------------------------------------------

res_raw <- results(
  dds,
  contrast  = c("condition", "Tumor", "Normal"),
  alpha     = 0.05
)

cat("\n Raw results summary (alpha = 0.05):\n")
summary(res_raw)

# -----------------------------------------------------------------------------
# 3.6  LFC Shrinkage with apeglm
#      Shrinks noisy fold-change estimates for low-count genes
#      → more reliable rankings for downstream analysis
# -----------------------------------------------------------------------------

cat("\n🔧 Applying apeglm LFC shrinkage...\n")

res_shrunk <- lfcShrink(
  dds,
  coef = "condition_Tumor_vs_Normal",
  type = "apeglm"
)

cat("✅ LFC shrinkage applied.\n")
cat("\n Shrunk results summary:\n")
summary(res_shrunk, alpha = 0.05)

# -----------------------------------------------------------------------------
# 3.7  Convert to tidy data frame and annotate significance
# -----------------------------------------------------------------------------

res_df <- as.data.frame(res_shrunk) %>%
  rownames_to_column(var = "ensembl_id") %>%
  as_tibble() %>%
  mutate(
    significance = case_when(
      is.na(padj)                              ~ "Excluded",
      padj < 0.05 & log2FoldChange >  1        ~ "Up in Tumor",
      padj < 0.05 & log2FoldChange < -1        ~ "Down in Tumor",
      TRUE                                     ~ "Not Significant"
    ),
    significance = factor(significance,
                          levels = c("Up in Tumor", "Down in Tumor",
                                     "Not Significant", "Excluded"))
  ) %>%
  arrange(padj)

# Count DEGs
cat("\n Differentially Expressed Genes (padj < 0.05, |LFC| > 1):\n")
cat(sprintf("   Up in Tumor   : %d\n", sum(res_df$significance == "Up in Tumor",   na.rm = TRUE)))
cat(sprintf("   Down in Tumor : %d\n", sum(res_df$significance == "Down in Tumor", na.rm = TRUE)))

# -----------------------------------------------------------------------------
# 3.8  Save outputs
# -----------------------------------------------------------------------------

saveRDS(dds,    here("data",    "dds_fitted.rds"))
saveRDS(res_df, here("results", "deseq2_results_full.rds"))
write_csv(res_df, here("results", "deseq2_results_full.csv"))

cat("\n✅ Saved:\n")
cat("   data/dds_fitted.rds\n")
cat("   results/deseq2_results_full.rds\n")
cat("   results/deseq2_results_full.csv\n")