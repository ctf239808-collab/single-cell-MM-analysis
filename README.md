# single-cell-MM-analysis
Code for single-cell RNA-seq analysis in multiple myeloma study

This directory contains the R scripts used to generate the main and supplementary figures for:

> **Single-cell analysis reveals favorable responses of tumor-associated monocytes to bortezomib-based treatment in multiple myeloma**

The study integrates single-cell RNA sequencing of healthy-donor and multiple-myeloma bone-marrow samples with pathway, cell–cell communication, pseudotime, bulk RNA-seq and survival analyses. The central analysis identifies the TAMO_IL1B monocyte subpopulation and evaluates its association with response to bortezomib-based treatment.

## Contents

| Script | Main analysis/figure |
|---|---|
| `Fig.1.R` | Global bone-marrow single-cell landscape, UMAPs, marker expression and cell-type composition |
| `Fig.2.R` | Cell-density analysis and 3D PCA of selected cell types |
| `Fig.3.R` | Plasma-cell subclusters, high-risk cytogenetic signatures and composition |
| `Fig.4.R` | Monocyte subclusters, marker expression and composition |
| `Fig.5.R` | GSVA and pathway-activity analyses in monocyte populations |
| `Fig.6.R` | CellChat analysis and THBS1–SDC1 communication analysis |
| `Fig.7.R` | Monocyte pseudotime, differential expression, marker expression and survival analysis |
| `Fig.S1.R` | Supplementary marker/feature plots for the global atlas |
| `Fig.S2.R` | Logistic regression and ROC analysis of TAMO_IL1B abundance and treatment response |
| `Fig.S5.R` | CytoTRACE and diffusion-map analysis of monocytes |
| `Fig.S6.R` | MuSiC deconvolution, clinical association and survival analyses |

The figure numbers refer to the manuscript and its supplementary information. Supplementary Figures S3 and S4 are represented by analyses embedded in the main-figure scripts and/or source data rather than by separate scripts in this directory.

## Data and external resources

The scripts do not include the large expression matrices or Seurat objects. The following resources are required, as applicable to each script:

- Single-cell RNA-seq datasets: GEO accessions **GSE120221** and **GSE189460**.
- Bulk RNA-seq dataset: GEO accession **GSE136324**.
- MMRF CoMMpass expression and survival data: available through the UCSC Xena browser.
- Figure source data: [Zenodo record 14789523](https://zenodo.org/records/14789523) and [Zenodo record 17424485](https://zenodo.org/records/17424485).
- Code repository listed in the manuscript: [ctf239808-collab/single-cell-MM-analysis](https://github.com/ctf239808-collab/single-cell-MM-analysis).

The local scripts expect processed objects with names such as:

```text
scRNA_harmony_HM28.anno.rds
scRNA_harmony_HM28.anno.new.rds
HM28.P.harmony.rds
HM28_scRNA_harmony_monocytes.anno.rds
cellchat_OR.MoP.rds
cellchat_SOR.MoP.rds
```

These files are not included in this directory. `Fig.S6.R` additionally expects an in-memory bulk-expression matrix named `expr_BeforeTreatment` and a clinical data frame named `clinical_BeforeTreatment.merge`; these objects must be loaded or constructed before running that script.

## Software requirements

The analyses were performed mainly with **R 4.2.1**. The pseudotime workflow was performed with **R 4.1.3**. The scripts use packages from CRAN and Bioconductor, including:

```r
# CRAN packages used across the scripts
install.packages(c(
  "cowplot", "data.table", "destiny", "dplyr", "ggplot2", "ggpubr",
  "ggrepel", "ggsignif", "ggraph", "igraph", "patchwork", "pROC",
  "RColorBrewer", "reshape2", "scatterplot3d", "stringr", "survival",
  "survminer", "tidyverse", "viridis"
))

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c(
  "AUCell", "Biobase", "ComplexHeatmap", "DESeq2", "GSVA", "limma",
  "MuSiC", "SingleCellExperiment", "Seurat"
))
```

Additional script-specific dependencies include `CellChat`, `CytoTRACE`, `monocle`/`monocle2`, `Nebulosa`, `pheatmap`, `rgl`, `GEOquery`, `broom`, `forestplot`, and `survival`. Package versions can affect clustering, pathway scores, CellChat results and pseudotime coordinates; for exact reproduction, use the versions recorded in the manuscript where available and retain the original analysis environment.

## Running the scripts

Each script is organized by figure panel and is intended to be run independently after its input objects have been prepared.

1. Obtain the public datasets and processed objects listed above.
2. Put the required objects, gene-set files and clinical data in a project directory.
3. Update the `setwd()` calls and all input paths at the beginning of each script. The submitted scripts currently contain legacy Windows paths such as `E:\\MM\\WBM\\HM28`.
4. Ensure that the working directory contains any helper files referenced by a script. `Fig.2.R` and `Fig.S5.R` call `source("3D.plot.R")`; this helper is not included in the present directory and must be supplied separately.
5. Run the relevant script from R or RStudio, for example:

```r
source("Fig.1.R")
source("Fig.4.R")
source("Fig.6.R")
source("Fig.7.R")
```

Most scripts write TIFF or PDF figures to the current working directory. Several scripts also create subdirectories, including `HM28_boxplots`, `HM28_MM.boxplots`, `HM28_mono.boxplots` and `survival_plots`.

## Important reproducibility notes

- The scripts are figure-generation scripts rather than a complete raw-data preprocessing pipeline. Quality control, integration, annotation and some upstream objects were performed before these scripts were run.
- Several scripts contain absolute paths and should be edited before execution on another computer.
- `Fig.S2.R` includes a hard-coded clinical table for the multivariable logistic-regression analysis. It first computes an abundance table from a Seurat object, then replaces it with the explicitly entered analysis table.
- `Fig.S6.R` contains analysis blocks that depend on objects from an external bulk-expression/clinical workflow and on MuSiC-compatible single-cell annotations. Those objects are not generated by the other scripts in this directory.
- Some scripts contain exploratory plotting commands and intermediate objects that are not saved as final figure files. The final panel assembly may therefore require the original figure-layout workflow or the source-data files.

## Interpretation and data-use statement

The code supports the analyses reported in the manuscript, including the observation that TAMO_IL1B abundance and activity are associated with favorable response groups and that THBS1–SDC1 communication differs between response groups. These are computational associations; the manuscript notes that functional validation is required before therapeutic conclusions are drawn.

All data use should follow the terms of the original GEO, UCSC Xena, MMRF and Zenodo resources. The study used anonymized public datasets and was approved by the Ethics Committee of Shanghai Tenth People's Hospital (Approval No. SHSY-IEC-6.0/25K27/P01), as described in the manuscript.

## Citation

If you use these scripts, please cite the associated manuscript and the original datasets and software packages used in the analysis.
