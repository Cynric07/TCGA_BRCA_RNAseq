# =============================================================================
# TCGA-BRCA RNA-seq Analysis Pipeline
# Step 1: Package Installation & Data Download
# =============================================================================
# Dataset   : TCGA-BRCA (Breast Invasive Carcinoma)
# Comparison: Primary Tumor vs Solid Tissue Normal
# Source    : NCI GDC via TCGAbiolinks (Open Access)
# =============================================================================

# -----------------------------------------------------------------------------
# 1.1  Install all required packages (run once)
# -----------------------------------------------------------------------------

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

cran_packages <- c(
  "tidyverse",   # data wrangling + ggplot2
  "ggrepel",     # non-overlapping volcano labels
  "pheatmap",    # heatmaps
  "RColorBrewer",# color palettes
  "cowplot",     # multi-panel plots
  "here"         # reproducible file paths
)

bioc_packages <- c(
  "TCGAbiolinks",        # TCGA data download
  "SummarizedExperiment",# data container
  "DESeq2",              # differential expression
  "apeglm",              # LFC shrinkage
  "org.Hs.eg.db",        # human gene ID mapping
  "clusterProfiler",     # GO + KEGG enrichment
  "enrichplot",          # enrichment visualizations
  "pathview",            # KEGG pathway diagrams
  "vsn"                  # variance stabilization QC
)

# Install CRAN packages
for (pkg in cran_packages) {
  if (!require(pkg, character.only = TRUE))
    install.packages(pkg)
}

# Install Bioconductor packages
for (pkg in bioc_packages) {
  if (!require(pkg, character.only = TRUE))
    BiocManager::install(pkg, update = FALSE)
}

cat("✅ All packages installed successfully.\n")

# -----------------------------------------------------------------------------
# 1.2  Load libraries
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(DESeq2)
  library(tidyverse)
  library(here)
})

# -----------------------------------------------------------------------------
# 1.3  Query TCGA-BRCA RNA-seq data (STAR raw counts, Open Access)
# -----------------------------------------------------------------------------

cat(" Querying TCGA-BRCA data from GDC...\n")

query <- GDCquery(
  project          = "TCGA-BRCA",
  data.category    = "Transcriptome Profiling",
  data.type        = "Gene Expression Quantification",
  workflow.type    = "STAR - Counts",
  sample.type      = c("Primary Tumor", "Solid Tissue Normal")
)

# Check what we found
query_results <- getResults(query)
cat(sprintf("   Total files found : %d\n", nrow(query_results)))
cat(sprintf("   Tumor samples     : %d\n", sum(query_results$sample_type == "Primary Tumor")))
cat(sprintf("   Normal samples    : %d\n", sum(query_results$sample_type == "Solid Tissue Normal")))

# -----------------------------------------------------------------------------
# 1.4  Download data (downloads to GDCdata/ folder)
# -----------------------------------------------------------------------------

cat("  Downloading data (this may take 10–20 minutes on first run)...\n")
GDCdownload(query, method = "api", files.per.chunk = 10)

# -----------------------------------------------------------------------------
# 1.5  Prepare (load into R as SummarizedExperiment)
# -----------------------------------------------------------------------------

cat(" Preparing SummarizedExperiment object...\n")

se <- GDCprepare(query)

# Save raw SE object so you never need to re-download
dir.create(here("data"), showWarnings = FALSE)
saveRDS(se, file = here("data", "TCGA_BRCA_SE_raw.rds"))

cat("✅ Raw SummarizedExperiment saved to data/TCGA_BRCA_SE_raw.rds\n")
cat(sprintf("   Genes   : %d\n", nrow(se)))
cat(sprintf("   Samples : %d\n", ncol(se)))