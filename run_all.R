# =============================================================================
# TCGA-BRCA RNA-seq Analysis Pipeline
# run_all.R — Master Script (runs all steps in order)
# =============================================================================
# Usage:
#   Rscript run_all.R
# Or source step by step inside RStudio
# =============================================================================

cat("=============================================================\n")
cat("  TCGA-BRCA Differential Expression Analysis Pipeline\n")
cat("  Tumor vs Solid Tissue Normal\n")
cat("=============================================================\n\n")

steps <- list(
  list(script = "R_Scripts/data_download.R",   name = "Data Download"),
  list(script = "R_Scripts/data_cleaning.R",   name = "Data Cleaning"),
  list(script = "R_Scripts/deseq2_modeling.R", name = "DESeq2 Modeling"),
  list(script = "R_Scripts/quality_control.R", name = "Quality Control"),
  list(script = "R_Scripts/id_translation.R",  name = "ID Translation"),
  list(script = "R_Scripts/visualization.R",   name = "Visualization"),
  list(script = "R_Scripts/GO_enrichment.R",   name = "GO Enrichment"),
  list(script = "R_Scripts/KEGG_pathways.R",   name = "KEGG Pathways")
)

start_time <- Sys.time()

for (i in seq_along(steps)) {
  step   <- steps[[i]]
  cat(sprintf("\n[%d/%d] ▶  %s\n", i, length(steps), step$name))
  cat(rep("-", 50), "\n", sep = "")
  
  tryCatch(
    source(step$script),
    error = function(e) {
      cat(sprintf("\n❌ ERROR in %s:\n   %s\n", step$script, e$message))
      cat("   Fix the error above and re-run from this step.\n")
      stop(e)
    }
  )
  
  cat(sprintf("\n✅ Step %d complete: %s\n", i, step$name))
}

total_time <- round(difftime(Sys.time(), start_time, units = "mins"), 1)
cat(sprintf("\n🎉 Pipeline complete in %.1f minutes.\n", total_time))
cat("\nOutputs:\n")
cat("   data/      — RDS objects (count matrix, dds, vsd)\n")
cat("   results/   — CSV tables (DEGs, GO, KEGG)\n")
cat("   figures/   — All plots (PNG)\n")