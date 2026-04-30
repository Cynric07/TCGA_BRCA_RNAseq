# =============================================================================
# TCGA-BRCA RNA-seq Analysis Pipeline
# Step 2: Data Cleaning & Preprocessing
# =============================================================================

suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(DESeq2)
  library(tidyverse)
  library(here)
})

# -----------------------------------------------------------------------------
# 2.1  Load raw data
# -----------------------------------------------------------------------------

cat(" Loading raw SummarizedExperiment...\n")
se <- readRDS(here("data", "TCGA_BRCA_SE_raw.rds"))

cat(sprintf("   Genes before filtering   : %d\n", nrow(se)))
cat(sprintf("   Samples before filtering : %d\n", ncol(se)))

# -----------------------------------------------------------------------------
# 2.2  Extract and clean metadata (colData)
# -----------------------------------------------------------------------------

meta <- as.data.frame(colData(se)) %>%
  dplyr::select(
    sample_type,
    gender,
    race,
    age_at_index,
    ajcc_pathologic_stage,
    paper_BRCA_Subtype_PAM50
  ) %>%
  dplyr::rename(
    condition   = sample_type,
    tumor_stage = ajcc_pathologic_stage,
    subtype     = paper_BRCA_Subtype_PAM50
  ) %>%
  dplyr::mutate(
    condition = dplyr::case_when(
      condition == "Primary Tumor"       ~ "Tumor",
      condition == "Solid Tissue Normal" ~ "Normal",
      TRUE                               ~ condition
    ),
    condition = factor(condition, levels = c("Normal", "Tumor"))
  )

cat("\n Sample distribution:\n")
print(table(meta$condition))

# Attach cleaned metadata back
colData(se) <- DataFrame(meta)

# -----------------------------------------------------------------------------
# 2.3  Extract raw count matrix (unstranded counts from STAR)
# -----------------------------------------------------------------------------

# TCGA STAR output has multiple count columns — use "unstranded"
count_matrix <- assay(se, "unstranded")

cat(sprintf("\n✅ Count matrix dimensions: %d genes x %d samples\n",
            nrow(count_matrix), ncol(count_matrix)))

# -----------------------------------------------------------------------------
# 2.4  Remove low-quality samples
# -----------------------------------------------------------------------------

# Remove any sample with fewer than 1 million total counts (likely failed)
sample_totals <- colSums(count_matrix)
keep_samples  <- sample_totals >= 1e6

cat(sprintf(" Samples removed (low total counts): %d\n",
            sum(!keep_samples)))

count_matrix <- count_matrix[, keep_samples]
meta         <- meta[keep_samples, ]

# -----------------------------------------------------------------------------
# 2.5  Remove lowly expressed genes
# -----------------------------------------------------------------------------

# Keep genes with at least 10 counts in at least 10 samples
# (conservative threshold suitable for 1000+ sample dataset)
keep_genes <- rowSums(count_matrix >= 10) >= 10

cat(sprintf(" Genes removed (low expression): %d\n", sum(!keep_genes)))
cat(sprintf("✅ Genes retained                : %d\n", sum(keep_genes)))

count_matrix <- count_matrix[keep_genes, ]

# -----------------------------------------------------------------------------
# 2.6  Strip Ensembl version numbers from gene IDs
#      e.g. ENSG00000123456.7 → ENSG00000123456
# -----------------------------------------------------------------------------

rownames(count_matrix) <- sub("\\..*", "", rownames(count_matrix))

# Check for any duplicates after stripping
if (any(duplicated(rownames(count_matrix)))) {
  count_matrix <- count_matrix[!duplicated(rownames(count_matrix)), ]
  cat("⚠️  Duplicate gene IDs removed after version stripping.\n")
}

# -----------------------------------------------------------------------------
# 2.7  Final alignment check — samples must match between matrix and metadata
# -----------------------------------------------------------------------------

stopifnot(all(colnames(count_matrix) == rownames(meta)))
cat("✅ Sample alignment check passed.\n")

# -----------------------------------------------------------------------------
# 2.8  Save cleaned objects
# -----------------------------------------------------------------------------

saveRDS(count_matrix, here("data", "count_matrix_clean.rds"))
saveRDS(meta,         here("data", "metadata_clean.rds"))

cat("\n✅ Cleaned data saved:\n")
cat(sprintf("   count_matrix_clean.rds : %d genes x %d samples\n",
            nrow(count_matrix), ncol(count_matrix)))
cat(sprintf("   metadata_clean.rds     : %d samples, %d variables\n",
            nrow(meta), ncol(meta)))