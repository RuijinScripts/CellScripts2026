# GSVA analysis
if (!exists("RESULTS_DIR")) source(file.path("R", "00_config.R"))

scRNA <- read_object(SC_OBJECT)
if ("celltype" %in% colnames(scRNA@meta.data)) Idents(scRNA) <- scRNA$celltype

run_gsva_subset <- function(scRNA, idents_use, output_file, figure_label) {
  subset_obj <- subset(scRNA, idents = idents_use)
  time_levels <- c("BL", "1m", "2m", "3m", "4m", "5m", "6m")
  if (!"treatment" %in% colnames(subset_obj@meta.data) && "group" %in% colnames(subset_obj@meta.data)) {
    subset_obj$treatment <- subset_obj$group
  }

  meta <- subset_obj@meta.data
  stopifnot(all(c("orig.ident", "sample", "tissue", "treatment") %in% colnames(meta)))

  if (!"percent.mt" %in% colnames(meta)) {
    mito_features <- grep("^MT-", rownames(subset_obj), value = TRUE, ignore.case = TRUE)
    if (length(mito_features) > 0) {
      subset_obj <- PercentageFeatureSet(subset_obj, pattern = "^MT-", col.name = "percent.mt")
      meta <- subset_obj@meta.data
    }
  }

  meta$sample_id <- meta$orig.ident
  sample_ids <- unique(meta$sample_id)

  subset_obj <- JoinLayers(subset_obj)
  counts <- GetAssayData(subset_obj, assay = "RNA", layer = "counts")
  pseudobulk_mat <- sapply(sample_ids, function(s) {
    cells <- rownames(meta)[meta$sample_id == s]
    rowSums(counts[, cells, drop = FALSE])
  })
  colnames(pseudobulk_mat) <- sample_ids

  sample_meta <- meta %>%
    distinct(sample_id, .keep_all = TRUE) %>%
    dplyr::select(sample_id, tissue, treatment, percent.mt, nFeature_RNA, nCount_RNA) %>%
    arrange(sample_id)
  rownames(sample_meta) <- sample_meta$sample_id

  sample_meta$patient <- gsub("_.*", "", rownames(sample_meta))
  sample_meta$tissue <- gsub("^[^_]+_([^_]+)_.*", "\\1", rownames(sample_meta))
  sample_meta$time <- gsub(".*_", "", rownames(sample_meta))

  sample_meta$time <- factor(sample_meta$time, levels = time_levels)

  cell_qc <- meta[, c("sample_id", "percent.mt", "nFeature_RNA", "nCount_RNA")]
  sample_qc <- cell_qc %>%
    group_by(sample_id) %>%
    summarise(
      mean_percent_mt = mean(percent.mt, na.rm = TRUE),
      mean_nFeature = mean(nFeature_RNA, na.rm = TRUE),
      mean_nCount = mean(nCount_RNA, na.rm = TRUE),
      .groups = "drop"
    )
  sample_meta <- left_join(sample_meta, sample_qc, by = "sample_id")
  rownames(sample_meta) <- sample_meta$sample_id

  dge <- DGEList(counts = pseudobulk_mat)
  keep <- filterByExpr(dge, group = sample_meta$treatment)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge)
  logCPM <- cpm(dge, log = TRUE, prior.count = 1)

  hallmark_gmt <- getGmt(GO_BP_GMT_FILE)
  pathways <- geneIds(hallmark_gmt)

  common_genes <- intersect(rownames(logCPM), unique(unlist(pathways)))
  if (length(common_genes) < 50) {
    warning("Few genes overlap the GSVA gene sets; check gene identifiers.")
  }

  param <- gsvaParam(expr = logCPM, geneSets = pathways)
  gsva_res <- gsva(param)

  keywords <- c("hematopoiesis", "megakaryocyte", "platelet")
  hema_paths <- grep(paste(keywords, collapse = "|"), rownames(gsva_res), ignore.case = TRUE, value = TRUE)
  gsva_hema <- gsva_res[hema_paths, , drop = FALSE]

  tissues <- unique(sample_meta$tissue)
  avg_list <- list()
  for (tis in tissues) {
    idx_tis <- which(sample_meta$tissue == tis)
    if (length(idx_tis) == 0) next
    avg_tis <- sapply(time_levels, function(tp) {
      idx_tp <- idx_tis[sample_meta$time[idx_tis] == tp]
      if (length(idx_tp) > 0) {
        rowMeans(gsva_hema[, idx_tp, drop = FALSE], na.rm = TRUE)
      } else {
        rep(NA, nrow(gsva_hema))
      }
    })
    colnames(avg_tis) <- paste0(tis, "_", time_levels)
    avg_list[[tis]] <- avg_tis
  }

  avg_combined <- do.call(cbind, avg_list)
  avg_combined <- avg_combined[, colSums(!is.na(avg_combined)) > 0, drop = FALSE]

  col_df <- data.frame(
    col = colnames(avg_combined),
    tissue = gsub("_.*", "", colnames(avg_combined)),
    time = gsub(".*_", "", colnames(avg_combined))
  )
  col_df$time <- factor(col_df$time, levels = time_levels)
  col_df <- col_df[order(col_df$tissue, col_df$time), ]
  avg_combined <- avg_combined[, col_df$col, drop = FALSE]

  col_anno <- data.frame(
    tissue = gsub("_.*", "", colnames(avg_combined)),
    time = gsub(".*_", "", colnames(avg_combined))
  )
  rownames(col_anno) <- colnames(avg_combined)
  col_anno$time <- factor(col_anno$time, levels = time_levels)

  sample_counts <- sample_meta %>%
    group_by(tissue, time) %>%
    summarise(n = n(), .groups = "drop") %>%
    mutate(col = paste0(tissue, "_", time))
  count_vec <- setNames(sample_counts$n, sample_counts$col)
  col_anno$n_samples <- count_vec[rownames(col_anno)]

  anno_colors <- list(
    tissue = c(BM = "#d2edf2", BLOOD = "#fde3c3"),
    time = c("BL" = "#8dc2f6", "1m" = "#FFE6EA", "2m" = "#FFB3BC", "3m" = "#FB767B", "4m" = "#F43F44", "5m" = "#E31A1C", "6m" = "#C80000")
  )

  rownames(avg_combined) <- gsub("^GOBP_", "", rownames(avg_combined))
  rownames(avg_combined) <- tolower(rownames(avg_combined))
  rownames(avg_combined) <- gsub("_", " ", rownames(avg_combined))

  p <- pheatmap(
    avg_combined,
    scale = "row",
    annotation_col = col_anno[, c("tissue", "time", "n_samples")],
    annotation_colors = anno_colors,
    cluster_cols = FALSE,
    cluster_rows = TRUE,
    show_colnames = TRUE,
    main = paste0("Hematopoiesis/Platelet pathways (", figure_label, ")"),
    na_col = "grey",
    fontsize_row = 10,
    fontsize_col = 7,
    cellwidth = 20,
    cellheight = 13,
    angle_col = 45,
    annotation_names_col = FALSE
  )

  ggsave(file.path(FIGURE_DIR, output_file), plot = p, width = 10, height = 6)
  invisible(p)
}

run_gsva_subset(scRNA, c("NK cell"), "NKGSVA.pdf", "Figure S6E")
run_gsva_subset(scRNA, c("Myeloid_Mid", "Myeloid_Early", "Neutrophil", "Basophil/Mast"), "MyeloidGSVA.pdf", "Figure S6F")
run_gsva_subset(scRNA, c("CM", "nCM", "pDC", "cDC"), "MonoDCGSVA.pdf", "Figure S6G")
run_gsva_subset(scRNA, c("Megakaryocyte/Platelets"), "PltGSVA.pdf", "Figure S6H")
