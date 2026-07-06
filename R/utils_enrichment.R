# Pseudobulk and enrichment functions

run_pseudobulk_DE <- function(object, tissue_use, group_var = "treat2", ref_level = "BL", out_prefix, min_cells = 20) {
  object <- subset(object, tissue == tissue_use)
  object <- JoinLayers(object)
  counts <- GetAssayData(object, assay = "RNA", layer = "counts")
  meta <- object@meta.data %>%
    dplyr::select(orig.ident, sample, !!rlang::sym(group_var)) %>%
    dplyr::mutate(cell = rownames(.))
  meta <- meta[colnames(counts), ]
  colnames(meta)[3] <- "group"

  cell_stat <- meta %>% dplyr::count(orig.ident, name = "n_cells")
  keep_ids <- cell_stat$orig.ident[cell_stat$n_cells >= min_cells]
  message(tissue_use, ": keep ", length(keep_ids), " samples (min_cells=", min_cells, ")")

  meta <- meta %>% dplyr::filter(orig.ident %in% keep_ids)
  counts <- counts[, meta$cell]
  meta$group <- factor(meta$group, levels = c(ref_level, setdiff(unique(meta$group), ref_level)))

  pb_counts <- sapply(keep_ids, function(id) Matrix::rowSums(counts[, meta$orig.ident == id, drop = FALSE]))
  colnames(pb_counts) <- keep_ids

  sample_info <- meta %>%
    dplyr::select(orig.ident, group, sample) %>%
    dplyr::distinct() %>%
    dplyr::arrange(match(orig.ident, keep_ids)) %>%
    as.data.frame()
  rownames(sample_info) <- sample_info$orig.ident

  dds <- DESeq2::DESeqDataSetFromMatrix(round(pb_counts), sample_info, design = ~group)
  dds <- dds[DESeq2::counts(dds) %>% rowSums() > 10, ]
  dds <- DESeq2::DESeq(dds)

  coef_name <- paste0("group_", levels(sample_info$group)[2], "_vs_", ref_level)
  res <- DESeq2::lfcShrink(dds, coef = coef_name, type = "apeglm")
  deg <- as.data.frame(res)
  deg <- deg[!is.na(deg$padj), ]
  deg <- deg[order(deg$padj), ]
  deg
}

run_enrichr <- function(deg, outdir, label, p_cut = 0.05) {
  up <- rownames(deg)[deg$pvalue < p_cut & deg$log2FoldChange > 0]
  down <- rownames(deg)[deg$pvalue < p_cut & deg$log2FoldChange < 0]
  dbs <- c("GO_Biological_Process_2025", "Reactome_Pathways_2024")

  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  res_list <- list()
  for (set in c("Up", "Down")) {
    genes <- if (set == "Up") up else down
    if (length(genes) < 10) next
    for (db in dbs) {
      enr <- enrichR::enrichr(genes, db)[[db]]
      if (is.null(enr)) next
      enr <- enr[enr$P.value < p_cut, ]
      if (nrow(enr) == 0) next
      enr$Count <- as.numeric(sub("/.*", "", enr$Overlap))
      enr$LogP <- -log10(enr$P.value)
      enr$Set <- set
      enr$DB <- db
      enr <- enr[order(enr$P.value), ]
      write.csv(enr, file.path(outdir, paste0(label, "_", set, "_", db, ".csv")), row.names = FALSE)
      res_list[[paste(set, db, sep = "_")]] <- enr
    }
  }

  res_list
}

prepare_enrich_df <- function(res, up_key, down_key, tissue, top_n, clean_fun) {
  dplyr::bind_rows(
    res[[up_key]] %>%
      dplyr::arrange(P.value) %>%
      dplyr::slice_head(n = top_n) %>%
      dplyr::mutate(Direction = "Up", Tissue = tissue, LogP = -log10(P.value), Term_clean = clean_fun(Term)),
    res[[down_key]] %>%
      dplyr::arrange(P.value) %>%
      dplyr::slice_head(n = top_n) %>%
      dplyr::mutate(Direction = "Down", Tissue = tissue, LogP = log10(P.value), Term_clean = clean_fun(Term))
  )
}

clean_go_term <- function(x) {
  gsub("\\s*\\(GO:[^)]+\\)", "", x)
}

clean_reactome_term <- function(x) {
  gsub("\\s*\\(REACTOME\\)", "", x)
}

get_geneset_list <- function(genesets, term_use, name_use = NULL) {
  selected_geneset <- subset(genesets, term == term_use)
  if (nrow(selected_geneset) == 0) {
    stop(paste0("Cannot find geneset: ", term_use), call. = FALSE)
  }
  list(unique(selected_geneset$gene))
}
