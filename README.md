# Manuscript analysis code

This repository contains the R scripts used for the downstream single-cell RNA-seq and V(D)J analyses reported in the manuscript. The workflow starts from curated Seurat objects containing processed gene-expression data, sample metadata, V(D)J annotations, dimensional reductions and cell-type annotations.

The scripts reproduce the main downstream analyses, including overall cell-type summaries, B-cell and T-cell subset analyses, BCR/TCR repertoire analyses, pathway analyses, module-score analyses, CellChat analyses and figure-level outputs.

## Directory structure

```text
.
├── README.md
├── run_analysis.R
└── R/
    ├── 00_config.R
    ├── utils_repertoire.R
    ├── utils_enrichment.R
    ├── 01_overall_scRNA_FigS3.R
    ├── 02_B_cell_Fig5_S3_S4.R
    ├── 03_BCR_clone_Fig5_S4.R
    ├── 04_T_cell_Fig6_S3_S4_S5.R
    ├── 05_TCR_clone_Fig6_S5.R
    ├── 06_GSVA_FigS6.R
    ├── 07_module_scores_FigS6.R
    └── 08_cellchat_FigS6.R
```

## Required input objects

The main workflow uses three curated Seurat objects:

```text
scRNA_curated.rds
Bcell_curated.rds
Tcell_curated.rds
```

These objects should contain the expression matrix, sample metadata, V(D)J annotation fields and curated cell-type annotations used in the manuscript analysis. The B-cell object is expected to include `sequence_alignment` and `germline_alignment` in the metadata for somatic hypermutation analysis.

By default, the scripts look for these objects under the `objects/` directory. Custom paths can be supplied through environment variables:

```r
Sys.setenv(SC_OBJECT = "path/to/scRNA_curated.rds")
Sys.setenv(B_CELL_OBJECT = "path/to/Bcell_curated.rds")
Sys.setenv(T_CELL_OBJECT = "path/to/Tcell_curated.rds")
```

## Additional input files

Pathway analyses require GMT files. The default paths are defined in `R/00_config.R` and can be changed using:

```r
Sys.setenv(GMT_DIR = "path/to/gmt_files")
Sys.setenv(GO_BP_GMT_FILE = "path/to/go_bp.gmt")
Sys.setenv(KEGG_GMT_FILE = "path/to/kegg.gmt")
```

## How to run

From the project directory, run:

```r
source("run_analysis.R")
```

Output files are written to:

```text
results/figures
results/tables
```

The output directory can be changed using:

```r
Sys.setenv(RESULTS_DIR = "path/to/results")
```

## Analysis overview

The scripts are organized by analysis module:

- `01_overall_scRNA_FigS3.R`: overall cell-type UMAPs, sample-level visualization and cell-type proportions.
- `02_B_cell_Fig5_S3_S4.R`: B-cell subset visualization, marker expression, proportions and pathway analyses.
- `03_BCR_clone_Fig5_S4.R`: BCR clonotype annotation, clonal expansion, diversity, overlap, isotype and somatic hypermutation analyses.
- `04_T_cell_Fig6_S3_S4_S5.R`: T-cell subset visualization, marker expression, proportions, module scores and pathway analyses.
- `05_TCR_clone_Fig6_S5.R`: TCR clonotype annotation, clonal expansion, diversity, TRBV usage and fate-transition visualization.
- `06_GSVA_FigS6.R`: GSVA analyses for selected non-lymphoid immune cell compartments.
- `07_module_scores_FigS6.R`: module-score analyses for inflammatory and cytokine-receptor signatures.
- `08_cellchat_FigS6.R`: CellChat analysis comparing pre- and post-treatment cell-cell communication.

Figures are generated as PDF files. Final multi-panel figure assembly was performed separately.
