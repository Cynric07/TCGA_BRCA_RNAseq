#  TCGA-BRCA RNA-seq Differential Expression Analysis

A complete, reproducible RNA-seq analysis pipeline comparing **breast
tumor vs. normal tissue** using publicly available TCGA data. Built
entirely in R following bioinformatics best practices.

------------------------------------------------------------------------

##  Project Summary

|  |  |
|------------------------------------|------------------------------------|
| **Dataset** | TCGA-BRCA (The Cancer Genome Atlas — Breast Invasive Carcinoma) |
| **Data type** | RNA-seq raw counts (STAR-aligned) |
| **Comparison** | Primary Tumor vs Solid Tissue Normal |
| **Sample size** | \~1,100 tumor + \~113 normal (\~1,200+ total) |
| **Organism** | *Homo sapiens* (hg38) |
| **Data access** | Open Access — NCI GDC Portal |

------------------------------------------------------------------------

##  Pipeline Overview

```         
Raw TCGA counts
      │
      ▼
01  Data Download & Setup       (TCGAbiolinks)
      │
      ▼
02  Data Cleaning               (low-count filter, ID cleaning)
      │
      ▼
03  DESeq2 Statistical Modeling (normalization, Wald test, LFC shrinkage)
      │
      ▼
04  Quality Control             (PCA, sample distances, dispersion, MA)
      │
      ▼
05  ID Translation              (Ensembl → Symbol + Entrez)
      │
      ▼
06  Visualization               (Volcano plot, DEG heatmap)
      │
      ▼
07  GO Enrichment               (ORA, dotplot, emapplot, cnetplot)
      │
      ▼
08  KEGG Pathway Analysis       (enrichment + pathview diagrams)
```

------------------------------------------------------------------------

## 📁 Repository Structure

```         
TCGA_BRCA_RNAseq/
│
├── R/
│   ├── data_download.R        # Download TCGA-BRCA via TCGAbiolinks
│   ├── data_cleaning.R        # Filter, clean, align count matrix
│   ├── deseq2_modeling.R      # DESeq2 + apeglm LFC shrinkage
│   ├── quality_control.R      # PCA, heatmap, dispersion, MA plots
│   ├── id_translation.R       # Ensembl → Symbol / Entrez mapping
│   ├── visualization.R        # Volcano plot + DEG heatmap
│   ├── GO_enrichment.R        # GO ORA + network visualizations
│   └── KEGG_pathways.R        # KEGG enrichment + pathview
│
├── data/                         # (auto-created, gitignored — large files)
├── results/                      # CSV outputs (DEGs, GO, KEGG tables)
├── figures/                      # All plots (300 DPI PNG)
│
├── run_all.R                     # Master script — run everything
└── README.md
```

------------------------------------------------------------------------

##  How to Reproduce

### Prerequisites

-   R ≥ 4.3
-   RStudio (recommended)

### Step 1 — Clone the repository

``` bash
git clone https://github.com/YOUR_USERNAME/TCGA_BRCA_RNAseq.git
cd TCGA_BRCA_RNAseq
```

### Step 2 — Install all packages

Run the installation block at the top of `R/data_download.R` once.

### Step 3 — Run the full pipeline

``` r
source("run_all.R")
```

Or run each script individually in order inside RStudio.

> ⚠️ **First run note:** Step 01 downloads \~5GB of data from GDC. This
> takes 15–30 minutes depending on your connection. All subsequent runs
> load from saved `.rds` files and are fast.

------------------------------------------------------------------------

## 📈 Key Results

### Differentially Expressed Genes

| Direction               | Count                              |
|-------------------------|------------------------------------|
| Up-regulated in Tumor   | *see results/significant_DEGs.csv* |
| Down-regulated in Tumor | *see results/significant_DEGs.csv* |
| Threshold               | padj \< 0.05, \|log2FC\| \> 1      |

### Output Files

| File | Description |
|------------------------------------|------------------------------------|
| `results/deseq2_results_annotated.csv` | Full DESeq2 results for all genes |
| `results/significant_DEGs.csv` | Filtered significant DEGs with symbols |
| `results/GO_enrichment_results.csv` | GO enrichment terms |
| `results/KEGG_enrichment_results.csv` | KEGG pathway enrichment |
| `figures/volcano_plot.png` | Volcano plot with gene labels |
| `figures/DEG_heatmap.png` | Heatmap of top 50 DEGs |
| `figures/QC_PCA.png` | PCA of all samples |
| `figures/GO_cnetplot.png` | Gene-concept network |
| `figures/KEGG_pathview_*.png` | KEGG pathway diagrams |

------------------------------------------------------------------------

## ️ Tools & Packages

| Package               | Version  | Purpose                  |
|-----------------------|----------|--------------------------|
| `TCGAbiolinks`        | ≥ 2.28   | TCGA data download       |
| `DESeq2`              | ≥ 1.40   | Differential expression  |
| `apeglm`              | ≥ 1.22   | LFC shrinkage            |
| `clusterProfiler`     | ≥ 4.8    | GO + KEGG enrichment     |
| `enrichplot`          | ≥ 1.20   | Enrichment visualization |
| `pathview`            | ≥ 1.40   | KEGG pathway diagrams    |
| `org.Hs.eg.db`        | ≥ 3.17   | Human gene annotation    |
| `vsn`                 | ≥ 3.68   | Variance stabilization   |
| `pheatmap`            | ≥ 1.0.12 | Heatmaps                 |
| `ggplot2` + `ggrepel` | ≥ 3.4    | Volcano plots            |

------------------------------------------------------------------------

##  Data Citation

> Data used in this project was obtained from The Cancer Genome Atlas
> (TCGA), accessed via the NCI Genomic Data Commons (GDC) Data Portal.
> TCGA-BRCA open access RNA-seq data used under TCGA data use policy.
> <https://www.cancer.gov/tcga>

------------------------------------------------------------------------

##  License

This analysis code is released under the MIT License. TCGA data is
subject to the [TCGA Data Use
Policy](https://www.cancer.gov/about-nci/organization/ccg/research/structural-genomics/tcga/using-tcga/citing-tcga).

------------------------------------------------------------------------

##  Author

Cynric Joshua Muller - GitHub:
[Cynric07](https://github.com/Cynric07) - Feel free to open
an issue for questions or suggestions.
