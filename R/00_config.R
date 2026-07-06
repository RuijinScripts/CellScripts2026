# Shared settings for downstream analysis scripts

options(stringsAsFactors = FALSE)

project_root_default <- if (exists("PROJECT_ROOT", inherits = FALSE)) PROJECT_ROOT else getwd()
PROJECT_ROOT <- normalizePath(Sys.getenv("PROJECT_ROOT", project_root_default), winslash = "/", mustWork = FALSE)
OBJECT_DIR <- normalizePath(Sys.getenv("OBJECT_DIR", file.path(PROJECT_ROOT, "objects")), winslash = "/", mustWork = FALSE)
RESULTS_DIR <- normalizePath(Sys.getenv("RESULTS_DIR", file.path(PROJECT_ROOT, "results")), winslash = "/", mustWork = FALSE)
FIGURE_DIR <- file.path(RESULTS_DIR, "figures")
TABLE_DIR <- file.path(RESULTS_DIR, "tables")
GMT_DIR <- normalizePath(Sys.getenv("GMT_DIR", file.path(PROJECT_ROOT, "gmt")), winslash = "/", mustWork = FALSE)

# Curated Seurat objects are expected to be supplied locally; they are not included in the code repository.
SC_OBJECT <- Sys.getenv("SC_OBJECT", file.path(OBJECT_DIR, "scRNA_curated.rds"))
B_CELL_OBJECT <- Sys.getenv("B_CELL_OBJECT", file.path(OBJECT_DIR, "Bcell_curated.rds"))
T_CELL_OBJECT <- Sys.getenv("T_CELL_OBJECT", file.path(OBJECT_DIR, "Tcell_curated.rds"))

GO_BP_GMT_FILE <- Sys.getenv("GO_BP_GMT_FILE", file.path(GMT_DIR, "c5.go.bp.v2025.1.Hs.symbols.gmt"))
KEGG_GMT_FILE <- Sys.getenv("KEGG_GMT_FILE", file.path(GMT_DIR, "c2.cp.kegg_legacy.v2025.1.Hs.symbols.gmt"))
FUTURE_WORKERS <- as.integer(Sys.getenv("FUTURE_WORKERS", "4"))
if (is.na(FUTURE_WORKERS) || FUTURE_WORKERS < 1) FUTURE_WORKERS <- 1

invisible(lapply(c(RESULTS_DIR, FIGURE_DIR, TABLE_DIR), dir.create, recursive = TRUE, showWarnings = FALSE))

required_packages <- c(
  "Seurat", "dplyr", "tidyr", "tibble", "stringr", "purrr","forcats", "Matrix", "openxlsx",
  "ggplot2", "patchwork", "ggh4x", "ggridges", "ggalluvial", "ggplotify",
  "grid", "gridExtra", "scales", "clusterProfiler", "org.Hs.eg.db",
  "GSEABase", "enrichR", "DESeq2", "edgeR", "fgsea", "GSVA",
  "pheatmap", "UpSetR", "shazam", "CellChat", "future", "rlang", "apeglm"
)

missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Missing required R package(s): ", paste(missing_packages, collapse = ", "), call. = FALSE)
}
suppressPackageStartupMessages(invisible(lapply(required_packages, library, character.only = TRUE)))

selected_idents_overall <- c(
  "ITP1_BLOOD_3m", "ITP1_BLOOD_4m", "ITP1_BLOOD_6m",
  "ITP2_BM_BL", "ITP2_BM_2m",
  "ITP2_BLOOD_BL", "ITP2_BLOOD_2m", "ITP2_BLOOD_3m", "ITP2_BLOOD_4m", "ITP2_BLOOD_5m",
  "ITP3_BLOOD_BL", "ITP3_BLOOD_1m", "ITP3_BLOOD_3m", "ITP3_BLOOD_4m",
  "ITP3_BM_BL", "ITP3_BM_3m"
)

selected_idents_bcell <- c(
  "ITP1_BLOOD_4m", "ITP1_BLOOD_6m",
  "ITP2_BM_BL", "ITP2_BM_2m", "ITP2_BLOOD_BL", "ITP2_BLOOD_5m",
  "ITP3_BM_BL", "ITP3_BM_3m", "ITP3_BLOOD_BL", "ITP3_BLOOD_1m", "ITP3_BLOOD_4m"
)

selected_idents_tcr <- c(
  "ITP1_BLOOD_3m", "ITP1_BLOOD_4m", "ITP1_BLOOD_6m",
  "ITP2_BM_BL", "ITP2_BM_2m",
  "ITP2_BLOOD_BL", "ITP2_BLOOD_2m", "ITP2_BLOOD_3m", "ITP2_BLOOD_4m", "ITP2_BLOOD_5m",
  "ITP3_BM_BL", "ITP3_BM_3m",
  "ITP3_BLOOD_BL", "ITP3_BLOOD_1m", "ITP3_BLOOD_3m", "ITP3_BLOOD_4m"
)

read_object <- function(path) {
  if (!file.exists(path)) stop("Object not found: ", path, call. = FALSE)
  readRDS(path)
}

source(file.path(PROJECT_ROOT, "R", "utils_repertoire.R"))
source(file.path(PROJECT_ROOT, "R", "utils_enrichment.R"))
