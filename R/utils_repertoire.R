# BCR/TCR helper functions

trim_receptor_column <- function(x) {
  trimws(as.character(x))
}

assign_clone_group <- function(clone_size, breaks, labels, include.lowest = TRUE, right = TRUE) {
  factor(
    cut(
      clone_size,
      breaks = breaks,
      labels = labels,
      include.lowest = include.lowest,
      right = right
    ),
    levels = labels
  )
}

calculate_gini <- function(sizes) {
  sizes <- sizes[!is.na(sizes)]
  n <- length(sizes)
  total_size <- sum(sizes)
  if (n <= 1 || total_size == 0) return(NA_real_)
  sorted_sizes <- sort(sizes)
  gini <- (2 * sum(seq_len(n) * sorted_sizes) - (n + 1) * total_size) / (n * total_size)
  max(0, gini)
}

calculate_diversity_indices <- function(sizes) {
  sizes <- as.numeric(sizes)
  sizes <- sizes[!is.na(sizes)]
  total_size <- sum(sizes)
  if (length(sizes) < 1 || total_size == 0) {
    return(tibble::tibble(
      total_clones = length(sizes),
      total_cells = total_size,
      gini_index = NA_real_,
      shannon_index = NA_real_,
      inv_simpson = NA_real_
    ))
  }

  freq <- sizes / total_size
  tibble::tibble(
    total_clones = length(sizes),
    total_cells = total_size,
    gini_index = calculate_gini(sizes),
    shannon_index = -sum(freq * log(freq + 1e-10)),
    inv_simpson = 1 / sum(freq^2)
  )
}

summarise_clone_diversity <- function(clone_df, group_cols, size_col = "size") {
  clone_df %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) %>%
    dplyr::summarise(
      total_clones = dplyr::n(),
      total_cells = sum(.data[[size_col]], na.rm = TRUE),
      gini_index = calculate_gini(.data[[size_col]]),
      freq_vec = list(.data[[size_col]] / sum(.data[[size_col]], na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      shannon_index = {
        f <- unlist(freq_vec)
        if (length(f) < 1) NA_real_ else -sum(f * log(f + 1e-10))
      },
      inv_simpson = {
        f <- unlist(freq_vec)
        if (length(f) < 1) NA_real_ else 1 / sum(f^2)
      }
    ) %>%
    dplyr::ungroup() %>%
    dplyr::select(-freq_vec)
}

annotate_bcr_clonotypes <- function(meta, sample_col = "sample", cdr3_col = "IGH_cdr3_aa") {
  meta[[cdr3_col]] <- trim_receptor_column(meta[[cdr3_col]])
  meta$has_cdr3 <- !is.na(meta[[cdr3_col]]) & meta[[cdr3_col]] != ""

  meta$global_clonotype <- NA_character_
  meta$patient_clonotype <- NA_character_
  meta$clone_size_global <- NA_real_
  meta$clone_size_patient <- NA_real_

  if (any(meta$has_cdr3)) {
    global_counts <- table(meta[[cdr3_col]][meta$has_cdr3])
    meta$global_clonotype[meta$has_cdr3] <- meta[[cdr3_col]][meta$has_cdr3]
    meta$clone_size_global[meta$has_cdr3] <- as.numeric(global_counts[meta[[cdr3_col]][meta$has_cdr3]])

    patient_cdr3 <- paste(meta[[sample_col]][meta$has_cdr3], meta[[cdr3_col]][meta$has_cdr3], sep = "_")
    patient_counts <- table(patient_cdr3)
    meta$patient_clonotype[meta$has_cdr3] <- patient_cdr3
    meta$clone_size_patient[meta$has_cdr3] <- as.numeric(patient_counts[patient_cdr3])
  }

  meta
}

annotate_tcr_clonotypes <- function(
  meta,
  sample_col = "sample",
  trb_col = "TRB_cdr3_aa",
  trd_col = "TRD_cdr3_aa"
) {
  meta[[trb_col]] <- trim_receptor_column(meta[[trb_col]])
  meta[[trd_col]] <- trim_receptor_column(meta[[trd_col]])

  meta$has_cdr3 <- (!is.na(meta[[trb_col]]) & meta[[trb_col]] != "") |
    (!is.na(meta[[trd_col]]) & meta[[trd_col]] != "")

  # This intentionally preserves the original prioritization logic: TRB is used
  # whenever present, otherwise TRD is used.
  meta$clonotype <- dplyr::case_when(
    !is.na(meta[[trb_col]]) ~ paste(meta[[sample_col]], meta[[trb_col]], sep = "_"),
    is.na(meta[[trb_col]]) & !is.na(meta[[trd_col]]) ~ paste(meta[[sample_col]], meta[[trd_col]], sep = "_"),
    TRUE ~ NA_character_
  )

  meta$receptor_type <- dplyr::case_when(
    !is.na(meta[[trb_col]]) ~ "TRB",
    is.na(meta[[trb_col]]) & !is.na(meta[[trd_col]]) ~ "TRD",
    TRUE ~ NA_character_
  )

  meta$global_clonotype <- NA_character_
  meta$patient_clonotype <- NA_character_
  meta$clone_size_global <- NA_real_
  meta$clone_size_patient <- NA_real_

  if (any(meta$has_cdr3)) {
    global_counts <- table(meta$clonotype[meta$has_cdr3])
    meta$global_clonotype[meta$has_cdr3] <- meta$clonotype[meta$has_cdr3]
    meta$clone_size_global[meta$has_cdr3] <- as.numeric(global_counts[meta$clonotype[meta$has_cdr3]])

    patient_cdr3 <- paste(meta[[sample_col]][meta$has_cdr3], meta$clonotype[meta$has_cdr3], sep = "_")
    patient_counts <- table(patient_cdr3)
    meta$patient_clonotype[meta$has_cdr3] <- patient_cdr3
    meta$clone_size_patient[meta$has_cdr3] <- as.numeric(patient_counts[patient_cdr3])
  }

  meta
}
