# TCR repertoire analysis
if (!exists("RESULTS_DIR")) source(file.path("R", "00_config.R"))

tcell <- read_object(T_CELL_OBJECT)
Idents(tcell) <- "celltype"


meta <- tcell@meta.data %>% rownames_to_column("cell")
write.xlsx(meta, file = file.path(TABLE_DIR, "Tcell_metadata.xlsx"), rowNames = FALSE)

meta <- annotate_tcr_clonotypes(
  meta,
  sample_col = "sample",
  trb_col = "TRB_cdr3_aa",
  trd_col = "TRD_cdr3_aa"
)

tcell@meta.data <- meta %>% column_to_rownames("cell")

tcr_clone_group_labels <- c("Singleton", "2", "3-5", "6-10", "11-50", "51-100", "101+")
tcell$clone_group_patient <- assign_clone_group(
  tcell$clone_size_patient,
  breaks = c(0, 1, 2, 5, 10, 50, 100, Inf),
  labels = tcr_clone_group_labels,
  include.lowest = TRUE,
  right = TRUE
)
clone_colors_umap <- c(
  "Singleton" = "#FDD49D",
  "2" = "#FCAE7F",
  "3-5" = "#FC8E5A",
  "6-10" = "#F57C4B",
  "11-50" = "#EF6546",
  "51-100" = "#D72F1F",
  "101+" =  "#980000"
)

cells_with_cdr3 <- which(!is.na(tcell$clone_group_patient))
p <- DimPlot(tcell[, cells_with_cdr3], reduction = "umap",
             group.by = "clone_group_patient", pt.size = 1.2, raster = FALSE) +
  scale_color_manual(values = clone_colors_umap) +
  ggtitle("Clonal expansion on UMAP") +
  guides(color = guide_legend(title = "Clone size", override.aes = list(size = 3)))
ggsave(file.path(FIGURE_DIR, "Tclonalexpansionumap.pdf"), p, width = 7.26, height = 5.97)

umap_df <- Embeddings(tcell[, cells_with_cdr3], "umap") %>%
  as.data.frame() %>%
  cbind(tcell@meta.data[cells_with_cdr3, c("clone_group_patient", "orig.ident")])
selected_idents <- selected_idents_tcr
umap_df <- umap_df %>%
  filter(orig.ident %in% selected_idents) %>%
  mutate(orig.ident = factor(orig.ident, levels = selected_idents))
p <- ggplot(umap_df, aes(x = umap_1, y = umap_2, color = clone_group_patient)) +
  geom_point(size = 1, alpha = 0.8) +
  scale_color_manual(values = clone_colors_umap, name = "Clone size") +
  facet_wrap(~orig.ident, ncol = 4) +
  theme_classic() +
  theme(
    axis.title = element_blank(),
    axis.text  = element_blank(),
    axis.ticks = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    strip.background = element_blank(),
    strip.text = element_blank()
  ) +
  ggtitle("Clonal expansion by sample") +

  geom_text(
    aes(x = max(umap_1, na.rm = TRUE), y = max(umap_2, na.rm = TRUE), label = orig.ident),
    inherit.aes = FALSE, hjust = 1, vjust = 1, size = 4, fontface = "plain"
  ) +
  guides(color = guide_legend(override.aes = list(size = 3)))
ggsave(file.path(FIGURE_DIR, "Torigidentclonalexpansionumap.pdf"), p, width = 10, height = 9)

df <- tcell@meta.data %>%
  dplyr::select(sample,orig.ident, celltype, clone_group_patient) %>%
  filter(!is.na(clone_group_patient))
plot_df <- df %>%
  group_by(celltype, clone_group_patient) %>%
  summarise(n = n(), .groups = "drop_last") %>%
  mutate(freq = n / sum(n))
plot_df$clone_group_patient <- factor(plot_df$clone_group_patient,
                              levels = rev(c("Singleton", "2", "3-5", "6-10", "11-50", "51-100", "101+")))

p <- ggplot(plot_df, aes(x = celltype, y = freq, fill = clone_group_patient)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7, color = NA, size = 0.8) +
  coord_flip() +
  scale_fill_manual(values = clone_colors_umap, name = "Clonal size",breaks = rev(levels(plot_df$clone_group_patient)) ) +
  labs(x = NULL, y = "Occupied Repertoire Space") +
  theme_classic(base_size = 14) +
  theme(
    axis.text.y = element_text(size = 12, color = "black"),
    axis.text.x = element_text(size = 12, color = "black"),
    legend.position = "right"
  ) +
  scale_x_discrete(limits = rev(levels(plot_df$celltype))) +
  scale_y_continuous(expand = c(0, 0))
ggsave(file.path(FIGURE_DIR, "Tcloneproportion.pdf"), plot = p, width = 6.55, height = 3.62)

plot_df <- df %>%
  group_by(orig.ident, celltype, clone_group_patient) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(orig.ident, celltype) %>%
  mutate(freq = n / sum(n)) %>%
  ungroup()

plot_df$clone_group_patient <- factor(plot_df$clone_group_patient,
                              levels = rev(c("Singleton", "2", "3-5", "6-10", "11-50", "51-100", "101+")))

plot_df <- plot_df %>%
  filter(orig.ident %in% selected_idents) %>%
  mutate(orig.ident = factor(orig.ident, levels = selected_idents))
p <- ggplot(plot_df, aes(x = celltype, y = freq, fill = clone_group_patient)) +
  geom_bar(stat = "identity", position = "stack", width = 0.83, color = NA, size = 0.8) +
  coord_flip() +
  scale_fill_manual(values = clone_colors_umap, name = "Clonal Size",breaks = rev(levels(plot_df$clone_group_patient)) ) +
  labs(x = NULL, y = "Occupied Repertoire Space") +
  theme_classic(base_size = 14) +
  theme(
    axis.text.y = element_text(size = 10, color = "black"),
    axis.text.x = element_text(size = 10, color = "black"),
    legend.position = "right",
    panel.border = element_blank()
  ) +
  scale_x_discrete(limits = rev(levels(plot_df$celltype))) +
  scale_y_continuous(
    expand = c(0, 0),
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    labels = c("0", "0.25", "0.5", "0.75", "1")
  ) +
  facet_wrap(~orig.ident, ncol = 4)
ggsave(file.path(FIGURE_DIR, "Torigidentcloneproportion.pdf"), plot=p, width=12, height=11)

plot_single_multiple_all_treatments <- function(tcell) {

  meta_df <- as.data.frame(tcell@meta.data)

  tcell_filtered <- tcell[,
                                !is.na(meta_df$clone_size_patient) & meta_df$clone_size_patient > 0
  ]
  meta_df <- as.data.frame(tcell_filtered@meta.data)

  celltype_multiple_counts <- meta_df %>%
    dplyr::filter(!is.na(celltype), clone_size_patient > 1) %>%
    dplyr::count(celltype, name = "total_multiple")

  valid_celltypes <- celltype_multiple_counts %>%
    dplyr::filter(total_multiple > 10) %>%
    dplyr::pull(celltype)

  treatment_levels <- c("BL", "1m", "2m", "3m", "4m", "5m","6m")

  df_state <- meta_df %>%
    dplyr::filter(
      celltype %in% valid_celltypes,
      treatment %in% treatment_levels
    ) %>%
    dplyr::mutate(
      clone_state = ifelse(clone_size_patient == 1, "Single", "Multiple"),
      treatment = factor(treatment, levels = treatment_levels)
    ) %>%
    dplyr::group_by(celltype, treatment, clone_state) %>%
    dplyr::summarise(n = dplyr::n(), .groups = "drop_last") %>%
    dplyr::mutate(freq = n / sum(n)) %>%
    dplyr::ungroup()

  celltypes <- unique(df_state$celltype)
  n_treat <- length(treatment_levels)

  df_state <- df_state %>%
    dplyr::mutate(
      celltype_id = match(celltype, celltypes),
      treat_id = as.numeric(treatment),
      x = celltype_id - 0.5 + (treat_id - 0.5) / n_treat
    )

  frame_df <- data.frame(
    celltype_id = seq_along(celltypes),
    celltype = celltypes
  )

  label_df <- frame_df

  p <- ggplot(df_state, aes(x = x, y = freq, fill = clone_state)) +

    geom_bar(
      stat = "identity",
      width = 1 / n_treat * 0.95,
      position = position_stack(reverse = TRUE)
    ) +

    scale_fill_manual(
      values = c("Single" = "#FDD49D", "Multiple" = "#D72F1F"),
      name = "Clone state"
    ) +

    geom_rect(
      data = frame_df,
      aes(
        xmin = celltype_id - 0.5,
        xmax = celltype_id + 0.5,
        ymin = 0,
        ymax = 1
      ),
      fill = NA,
      color = "black",
      linewidth = 0.6,
      inherit.aes = FALSE
    ) +

    geom_text(
      data = label_df,
      aes(x = celltype_id, y = 1.01, label = celltype),
      angle = 45,
      hjust = 0,
      vjust = 0.5,
      size = 3.5,
      inherit.aes = FALSE
    ) +

    geom_text(
      data = df_state %>% distinct(celltype_id, treatment, x),
      aes(x = x, y = -0.03, label = treatment),
      angle = 90,
      size = 3,
      inherit.aes = FALSE
    ) +

    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(limits = c(-0.05, 1.25), expand = c(0, 0)) +

    theme_void() +
    theme(
      legend.position = "right",
      legend.title = element_text(size = 9),
      legend.text = element_text(size = 8),
      plot.margin = margin(2, 2, 2, 2)
    ) +
    coord_cartesian(clip = "off")

  return(p)
}

p_H <- plot_single_multiple_all_treatments(tcell)
ggsave(file.path(FIGURE_DIR, "T_singlevsmultiplecelltype.pdf"), p_H, width = 13, height = 6)

meta <- tcell@meta.data %>%
  filter(!is.na(TRB_v_call), TRB_v_call != "") %>%
  mutate(TRBV = str_extract(TRB_v_call, "TRBV[0-9]+(-[0-9]+)?")) %>%
  filter(!is.na(TRBV))

top5_TRBV_per_sample <- meta %>%
  group_by(orig.ident, TRBV) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(orig.ident) %>%
  mutate(percent = 100 * count / sum(count)) %>%
  arrange(orig.ident, desc(percent)) %>%
  slice_head(n = 5)

unique_trbv <- sort(unique(top5_TRBV_per_sample$TRBV))
trbv_colors <-c("#F1E2C9","#F9DA65","#FDBF6F","#A3504F","#E7B962","#F1A0A1","#F39B74","#ebf0b5","#b3e19b","#50aa4b","#cf9f88","#AFAF69","#CCEA9C",
              "#A58DB3","#ff9d9f","#C390BA")

if (length(unique_trbv) > length(trbv_colors)) {
  trbv_colors <- rep(trbv_colors, length.out = length(unique_trbv))
}

top5_TRBV_per_sample <- top5_TRBV_per_sample %>%
  filter(orig.ident %in% selected_idents) %>%
  mutate(orig.ident = factor(orig.ident, levels = selected_idents))

p_trbv <- ggplot(top5_TRBV_per_sample,
                 aes(x = reorder(TRBV, -percent), y = percent, fill = TRBV)) +
  geom_col(width = 0.9, show.legend = TRUE) +
  facet_wrap(~ orig.ident, scales = "free_x", nrow = 2) +
  scale_fill_manual(values = setNames(trbv_colors, unique_trbv)) +
  labs(x = "TRBV gene", y = "Percent of cells (%)",
       title = "Top 5 TRBV usage per sample") +
  theme_bw() +
  theme(
    strip.text = element_text(size = 9, face = "bold"),
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 10),
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "white", color = "black", size = 0.7),
    panel.border = element_rect(color = "black", size = 0.7)
  )
ggsave(file.path(FIGURE_DIR, "T_TRBV.pdf"), p_trbv, width = 12, height = 4)

clone_df_T <- tcell@meta.data %>%
  dplyr::select(sample,treatment,tissue,celltype,patient_clonotype,clone_size_patient) %>%
  filter(!is.na(patient_clonotype), patient_clonotype!="") %>%
  group_by(sample,treatment,tissue,celltype,patient_clonotype) %>%
  summarise(size=sum(as.numeric(clone_size_patient),na.rm=TRUE),.groups="drop") %>%
  mutate(sample=factor(sample,levels=c("ITP1","ITP2","ITP3")),
         treatment=factor(treatment,levels=c("BL","1m","2m","3m","4m","5m","6m")),
         Compartment=factor(tissue,levels=c("BM","BLOOD")),
         celltype=factor(celltype))

diversity_stats_T <- summarise_clone_diversity(
  clone_df_T,
  group_cols = c("sample", "treatment", "Compartment", "celltype"),
  size_col = "size"
)

df_plot_T <- diversity_stats_T %>%
  pivot_longer(c(gini_index,shannon_index,inv_simpson),
               names_to="metric",values_to="value") %>%
  mutate(metric_label=case_when(
    metric=="gini_index"~"Gini Index",
    metric=="shannon_index"~"Shannon Index",
    metric=="inv_simpson"~"Inverse Simpson (log10)"),
    value_plot=ifelse(metric=="inv_simpson",log10(value+1e-8),value))

plot_diversity_box <- function(df, metric_name, compartment_name, show_x=TRUE, y_lim=NULL){
  df_sub <- df %>% filter(metric_label==metric_name, Compartment==compartment_name)
  celltype_levels <- levels(factor(df_sub$celltype))
  n_celltypes <- length(celltype_levels)
  y_lab <- metric_name
  dodge_width <- 0.95
  box_width <- 0.8

  p <- ggplot(df_sub, aes(x=celltype, y=value_plot, fill=treatment, color=treatment)) +

    geom_boxplot(position=position_dodge(width=dodge_width),
                 width=box_width, outlier.shape=NA, linewidth=0.3, fatten=0.5) +

    geom_point(aes(shape=sample, group=treatment),
               position=position_dodge(width=dodge_width),
               size=1.5, stroke=0.8, fill="white") +

    scale_fill_manual(values=c("BL"="#8dc2f6","1m"="#FFE6EA", "2m"="#FFB3BC", "3m"="#FB767B", "4m"="#F43F44", "5m"="#E31A1C","6m"="#C80000")) +
    scale_color_manual(values=c("BL"="#1a5c80","1m"="#cc9ea3","2m"="#d66b6e","3m"="#b33c42","4m"="#8b1c1f","5m"="#7A0C0E","6m"="#600000"))+
    scale_shape_manual(values=c("ITP1"=17,"ITP2"=16,"ITP3"=15)) +
    labs(x=NULL, y=y_lab) +
    theme_minimal(base_size=12) +
    theme(panel.background=element_rect(fill="gray92", color=NA),
          panel.grid.major.x=element_line(color="white", linewidth=0.3),
          panel.grid.minor.x=element_blank(),
          panel.grid.major.y=element_line(color="white", linewidth=0.3),
          axis.text.x=if(show_x) element_text(angle=45, hjust=1, size=8) else element_blank(),
          axis.ticks.x=if(show_x) element_line() else element_blank(),
          legend.position="right",
          legend.title=element_blank(),
          plot.background=element_blank(),
          plot.margin=unit(c(5,5,ifelse(show_x,15,5),5),"pt")) +

    annotate("rect", xmin=-Inf, xmax=Inf, ymin=-Inf, ymax=Inf,
             color="black", fill=NA, linewidth=0.8) +
    scale_x_discrete(limits=celltype_levels) +
    {if(!is.null(y_lim)) coord_cartesian(ylim=y_lim) else NULL}

  if(n_celltypes > 1) {
    p <- p + geom_vline(xintercept = seq(1.5, n_celltypes - 0.5, 1),
                        color="black", linewidth=0.4)
  }

  return(p)
}

p_BM <- plot_diversity_box(df_plot_T, "Gini Index", "BM", FALSE) /
  plot_diversity_box(df_plot_T, "Shannon Index", "BM", FALSE) /
  plot_diversity_box(df_plot_T, "Inverse Simpson (log10)", "BM", TRUE) +
  plot_layout(guides="collect", heights=c(1,1,1.1)) &
  theme(legend.position="right")

ggsave(file.path(FIGURE_DIR, "BM_clonediversity_box_time.pdf"), p_BM, width=7.5, height=6.6)

p_BLOOD <- plot_diversity_box(df_plot_T, "Gini Index", "BLOOD", FALSE) /
  plot_diversity_box(df_plot_T, "Shannon Index", "BLOOD", FALSE) /
  plot_diversity_box(df_plot_T, "Inverse Simpson (log10)", "BLOOD", TRUE) +
  plot_layout(guides="collect", heights=c(1,1,1.1)) &
  theme(legend.position="right")

ggsave(file.path(FIGURE_DIR, "BLOOD_clonediversity_box_time.pdf"), p_BLOOD, width=13.8, height=6.6)

last_post_time <- tcell@meta.data %>%
  filter(treatment != "BL") %>%
  group_by(sample, tissue) %>%
  summarise(post_time = max(treatment), .groups = "drop")

paired_pairs <- tcell@meta.data %>%
  filter(!is.na(clonotype), clonotype != "") %>%
  distinct(patient = sample, tissue, treatment) %>%
  mutate(
    time_num = case_when(
      treatment == "BL" ~ 0,
      str_detect(treatment, "^\\d+m$") ~ as.numeric(str_remove(treatment, "m")),
      TRUE ~ NA_real_
    ),
    is_pre  = treatment == "BL",
    is_post = treatment != "BL" & !is.na(time_num)
  ) %>%
  group_by(patient, tissue) %>%
  summarise(
    has_pre  = any(is_pre),
    has_post = any(is_post),
    last_post = treatment[which.max(time_num)],
    .groups = "drop"
  ) %>%
  filter(has_pre & has_post)

ct <- tcell@meta.data %>%
  filter(!is.na(clonotype), clonotype != "") %>%
  inner_join(paired_pairs, by = c("sample" = "patient", "tissue")) %>%
  group_by(patient = sample, tissue, treatment, clonotype) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  group_by(patient, tissue, treatment) %>%
  mutate(freq = n_cells / sum(n_cells)) %>%
  ungroup()

freq2 <- ct %>%
  left_join(paired_pairs %>% dplyr::select(patient, tissue, last_post), by = c("patient", "tissue")) %>%
  mutate(
    treatment2 = ifelse(treatment == "BL", "pre",
                        ifelse(treatment == last_post, "post", NA))
  ) %>%
  filter(!is.na(treatment2))

track <- freq2 %>%
  dplyr::select(patient, tissue, clonotype, treatment2, n_cells, freq) %>%
  complete(patient, tissue, clonotype, treatment2 = c("pre","post"), fill = list(n_cells=0, freq=0)) %>%
  pivot_wider(
    id_cols = c(patient, tissue, clonotype),
    names_from = treatment2,
    values_from = c(n_cells, freq),
    values_fill = 0
  ) %>%
  mutate(
    fold_change = (freq_post + 1e-6)/(freq_pre + 1e-6),
    status = case_when(
      n_cells_pre > 0 & n_cells_post == 0 ~ "Disappeared",
      n_cells_pre == 0 & n_cells_post > 0 ~ "Emerged",
      fold_change > 1.5 ~ "Expanded",
      fold_change < 0.67 ~ "Contracted",
      TRUE ~ "Stable"
    ),
    status = factor(status, levels = c("Emerged","Expanded","Stable","Contracted","Disappeared"))
  )

meta_pair <- tcell@meta.data %>%
  dplyr::select(sample, tissue, clonotype, celltype) %>%
  dplyr::distinct() %>%
  dplyr::rename(patient = sample)
track_with_celltype <- meta_pair %>%
  dplyr::select(clonotype, celltype, patient, tissue) %>%
  distinct() %>%
  inner_join(track, by = c("clonotype", "patient", "tissue")) %>%
  filter(!is.na(status), !is.na(celltype)) %>%
  mutate(
    status = as.character(status),
    celltype = as.character(celltype)
  )

plot_one_minimal <- function(p, t){
  df <- track_with_celltype %>% filter(patient == p, tissue == t)

  if(nrow(df) == 0){
    warning(paste0("No data for patient ", p, " tissue ", t))
    return(NULL)
  }

  celltype_order <- c(
    "CD4_Tn", "CD4_Tcm", "CD4_Tem", "CD4_Teff", "CD4_Treg",
    "CD8_Tn", "CD8_Tem", "CD8_Teff_GZMK", "CD8_Teff_GZMKGZMB",
    "CD8_Teff_GZMB", "CD8_Tpex", "CD8_prolif", "gdT"
  )

  df <- df %>%
    mutate(
      celltype = factor(celltype, levels = celltype_order),
      status = factor(status, levels = c("Emerged","Expanded","Stable","Contracted","Disappeared"))
    )

  plot_data <- df %>% dplyr::count(status, celltype)

  celltype_colors <- c(
    "#FFD6A5", "#A0C4FF", "#B9FBC0", "#F8C9C9", "#FAD2E1",
    "#D0E6A5", "#FFADAD", "#C9E4DE", "#FCE2DB", "#E2F0CB",
    "#FFC8DD", "#CDB4DB", "#BDE0FE", "#A2D2FF"
  )
  celltype_color_map <- setNames(celltype_colors[1:length(celltype_order)], celltype_order)

  status_colors <- c(
    "Emerged"     = "#80b1d2",
    "Expanded"    = "#b3d46b",
    "Stable"      = "#faf5b5",
    "Contracted"  = "#f18072",
    "Disappeared" = "#8cd0c3"
  )

  ggplot(plot_data, aes(axis1 = status, axis2 = celltype, y = n)) +
    geom_flow(aes(fill = status), width = 0.3, alpha = 0.7) +
    geom_stratum(aes(fill = after_stat(stratum)), width = 0.25, alpha = 0.9, color = "white", size = 0) +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3, fontface = "bold") +
    scale_fill_manual(values = c(status_colors, celltype_color_map), guide = "none") +
    labs(title = paste0(" ", p, " - ", t), x = NULL, y = "Clone Count") +
    theme_void() +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    )
}

plots_list <- lapply(1:nrow(paired_pairs), function(i){
  plot_one_minimal(paired_pairs$patient[i], paired_pairs$tissue[i])
}) %>% compact()

combined_plot <- patchwork::wrap_plots(plots_list, ncol = 4)
ggsave(file.path(FIGURE_DIR, "Tgrape.pdf"), combined_plot, width = 25, height = 14)
