# BCR repertoire analysis
if (!exists("RESULTS_DIR")) source(file.path("R", "00_config.R"))

bcell <- read_object(B_CELL_OBJECT)
Idents(bcell) <- "celltype"


meta <- bcell@meta.data %>% rownames_to_column("cell")
write.xlsx(meta, file = file.path(TABLE_DIR, "Bcell_metadata.xlsx"), rowNames = FALSE)

meta <- annotate_bcr_clonotypes(meta, sample_col = "sample", cdr3_col = "IGH_cdr3_aa")

bcell@meta.data <- meta %>% column_to_rownames("cell")

bcr_clone_group_labels <- c("Singleton", "2", "3-5", "6-10", "11+")
bcell$clone_group_patient <- assign_clone_group(
  bcell$clone_size_patient,
  breaks = c(0, 1, 2, 5, 10, Inf),
  labels = bcr_clone_group_labels,
  include.lowest = TRUE
)

clone_colors_umap <- c(
  "Singleton" = "#FDD49D",
  "2" = "#FC8E5A",
  "3-5" = "#EF6546",
  "6-10" = "#D72F1F",
  "11+" =  "#980000"
)

cells_with_cdr3 <- which(!is.na(bcell$clone_group_patient))
p <- DimPlot(bcell[, cells_with_cdr3], reduction = "umap",
             group.by = "clone_group_patient", pt.size = 1.2, raster = FALSE) +
  scale_color_manual(values = clone_colors_umap) +
  ggtitle("Clonal expansion on UMAP") +
  guides(color = guide_legend(title = "Clone size", override.aes = list(size = 3)))
ggsave(file.path(FIGURE_DIR, "Bclonalexpansionumap.pdf"), p, width = 7.29, height = 5.97)

umap_df <- Embeddings(bcell[, cells_with_cdr3], "umap") %>%
  as.data.frame() %>%
  cbind(bcell@meta.data[cells_with_cdr3, c("clone_group_patient", "orig.ident")])
selected_idents <- selected_idents_bcell
umap_df <- umap_df %>%
  filter(orig.ident %in% selected_idents) %>%
  mutate(orig.ident = factor(orig.ident, levels = selected_idents))
cell_counts_plot <- umap_df %>%
  group_by(orig.ident) %>%
  summarise(N = n(), .groups = "drop")
p <- ggplot(umap_df, aes(x = umap_1, y = umap_2, color = clone_group_patient)) +
  geom_point(size = 1, alpha = 0.8) +
  scale_color_manual(values = clone_colors_umap, name = "Clone size") +
  facet_wrap(~orig.ident, ncol = 6) +
  theme_classic() +
  theme(
    axis.title = element_blank(), axis.text  = element_blank(),  axis.ticks = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    strip.background = element_blank(), strip.text = element_blank()
  ) +
  ggtitle("Clonal expansion by sample") +

  geom_text(
    data = cell_counts_plot, aes(x = Inf, y = Inf, label = orig.ident),
    inherit.aes = FALSE, hjust = 1.1, vjust = 1.1, size = 4
  ) +

  geom_text(
    data = cell_counts_plot, aes(x = Inf, y = -Inf, label = paste0("N=", N)),
    inherit.aes = FALSE, hjust = 1.1, vjust = -0.5, size = 4
  ) +
  guides(color = guide_legend(override.aes = list(size = 3)))
ggsave(file.path(FIGURE_DIR, "Borigidentclonalexpansionumap.pdf"), p, width = 17, height = 5.6)

df <- bcell@meta.data %>%
  dplyr::select(sample,orig.ident, celltype, clone_group_patient) %>%
  filter(!is.na(clone_group_patient))
plot_df <- df %>%
  group_by(celltype, clone_group_patient) %>%
  summarise(n = n(), .groups = "drop_last") %>%
  mutate(freq = n / sum(n))
plot_df$clone_group_patient <- factor(plot_df$clone_group_patient,
                              levels = rev(c("Singleton", "2", "3-5", "6-10", "11+")))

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
ggsave(file.path(FIGURE_DIR, "Bcloneproportion.pdf"), plot=p, width=6.55, height=3.08)

plot_df <- df %>%
  group_by(orig.ident, celltype, clone_group_patient) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(orig.ident, celltype) %>%
  mutate(freq = n / sum(n)) %>%
  ungroup()

plot_df$clone_group_patient <- factor(plot_df$clone_group_patient,
                              levels = rev(c("Singleton", "2", "3-5", "6-10", "11+")))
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
ggsave(file.path(FIGURE_DIR, "Borigidentcloneproportion.pdf"), plot=p, width=8.7, height=5.6)

bcr_heavy <- bcell@meta.data %>%
  filter(!is.na(IGH_c_call)& trimws(IGH_c_call) != "") %>%
  dplyr::select(orig.ident, IGH_c_call) %>%
  mutate(isotype = IGH_c_call)
isotype_summary <- bcr_heavy %>%
  group_by(orig.ident, isotype) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(orig.ident) %>%
  mutate(freq = count / sum(count)) %>%
  ungroup()
isotype_order <- c("IGHA1", "IGHA2", "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHD", "IGHM")
isotype_summary$isotype <- factor(isotype_summary$isotype, levels = isotype_order)
isotype_summary$orig.ident <- factor(isotype_summary$orig.ident,levels = selected_idents)
plot_colors <- c("#a2d2e7","#67a8cd","#FFF7C1","#ffc17f","#f5a65b","#e64532","#b3e19b","#6fb3a8")
p <- ggplot(isotype_summary, aes(x = orig.ident, y = freq, fill = isotype)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  scale_fill_manual(values = plot_colors) +
  labs(y = "Proportion", x = "Patient", fill = "BCR Isotype") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10, color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    legend.position = "right",
    legend.title = element_text(size = 11),
    panel.border = element_rect(color = "black", fill = NA, size = 1)
  )
ggsave(file.path(FIGURE_DIR, "B_IGH.pdf"), p, width = 5.4, height = 6.2)

clone_df <- bcell@meta.data %>%
  dplyr::select(sample, treatment, tissue, patient_clonotype, clone_size_patient) %>%
  filter(!is.na(patient_clonotype), patient_clonotype != "") %>%
  group_by(sample, treatment, tissue, patient_clonotype) %>%
  summarise(size = sum(as.numeric(clone_size_patient), na.rm = TRUE), .groups = "drop") %>%
  mutate(

    sample = factor(sample, levels = c("ITP1","ITP2","ITP3")),
    treatment = ifelse(treatment == "BL", "pre", "post"),
    Compartment = factor(tissue, levels = c("BM","BLOOD"))
  )

diversity_stats <- summarise_clone_diversity(
  clone_df,
  group_cols = c("sample", "treatment", "Compartment"),
  size_col = "size"
)

df_plot <- diversity_stats %>%
  mutate(

    sample_treatment = paste(sample, treatment),

    sample_treatment = factor(sample_treatment,
                              levels = c("ITP1 pre","ITP1 post","ITP2 pre","ITP2 post", "ITP3 pre","ITP3 post"))
  ) %>%
  pivot_longer(
    cols = c(gini_index, shannon_index, inv_simpson),
    names_to = "metric", values_to = "value"
  ) %>%
  mutate(

    value = ifelse(metric == "inv_simpson", log10(value + 1e-8), value),

    Compartment = factor(Compartment, levels = c("BM","BLOOD"))
  ) %>%

  filter(!is.na(sample_treatment))

plot_diversity_point_line <- function(df,point_size = 3.5, line_size = 1,delta = 0.35) {

  df$metric <- factor(
    df$metric,
    levels = c("gini_index", "shannon_index", "inv_simpson"),
    labels = c("Gini~Index",  "Shannon~Index", "Inverse~Simpson~(log[10])")
  )

  df$treat_num <- ifelse(df$treatment == "pre", 1, 1 + delta)

  col_pre_fill  <- "#d2edf2"
  col_pre_edge  <- "#1d7080"
  col_post_fill <- "#fde3c3"
  col_post_edge <- "#d38728"

  ggplot(df, aes(x = treat_num, y = value)) +

    geom_line(
      aes(group = interaction(sample, Compartment)),
      color = "#7A7A7A", size  = line_size, alpha = 0.9
    ) +

    geom_point(
      aes(fill = treatment, color = treatment),
      size   = point_size, shape  = 21, stroke = 1
    ) +

    facet_grid(
      rows  = vars(metric), cols  = vars(Compartment),
      scales = "free_y",  switch = "y",
      labeller = labeller(metric = label_parsed)
    ) +

    scale_x_continuous(
      breaks = c(1, 1 + delta), labels = c("pre", "post"),
      expand = expansion(mult = c(0.25, 0.25))
    ) +

    scale_fill_manual(values = c("pre" = col_pre_fill, "post" = col_post_fill)) +
    scale_color_manual(values = c("pre" = col_pre_edge, "post" = col_post_edge)) +
    theme_classic(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),

      strip.background.x = element_rect(color = "black", fill = "white"),

      strip.background.y = element_blank(),
      strip.text.y.left  = element_text(size = 12, face = "bold",angle = 90, vjust = 0.5),

      strip.placement = "outside", panel.spacing = unit(0.6, "lines"),
      legend.position = "none"
    ) +

    labs( x = "Treatment", y = NULL)
}
p1 <- plot_diversity_point_line(df_plot)
ggsave(file.path(FIGURE_DIR, "B_clonediversity.pdf"), p1,width = 4.33, height = 6.61)

sample_colors <- c(
  "ITP1" = "#A3504F",
  "ITP2" = "#E7B962",
  "ITP3" = "#50aa4b"
)

clone_df <- bcell@meta.data %>%
  dplyr::select(orig.ident, global_clonotype) %>%
  dplyr::filter(!is.na(global_clonotype), global_clonotype != "")

ordered_groups <- rev(selected_idents)

data_list <- lapply(ordered_groups, function(id) {
  if (id %in% clone_df$orig.ident) {
    unique(clone_df$global_clonotype[clone_df$orig.ident == id])
  } else {
    character(0)
  }
})
names(data_list) <- ordered_groups

sample_names <- str_extract(ordered_groups, "^[^_]+") %>% str_trim()
color_set <- sample_colors[sample_names]
names(color_set) <- ordered_groups
set_bar_colors <- unname(color_set)

queries_list <- list()
for (group in ordered_groups) {
  queries_list[[length(queries_list) + 1]] <- list(
    query = elements,
    params = list(group),
    color = unname(color_set[group]),
    active = TRUE
  )
}

p <- upset(
  fromList(data_list),
  nsets = length(data_list),
  nintersects = 20,
  sets = ordered_groups,
  keep.order = TRUE,
  number.angles = 0,
  point.size = 3,
  line.size = 0.8,
  mainbar.y.label = "Intersection Size",
  main.bar.color = "grey10",
  matrix.color = "grey30",
  sets.x.label = "Set Size",
  sets.bar.color = set_bar_colors,
  mb.ratio = c(0.6, 0.4),
  order.by = "freq",
  text.scale = c(1.3, 1.3, 1, 1, 1.3, 1.3),
  shade.color = "gray90",
  queries = queries_list
)

pdf(file.path(FIGURE_DIR, "Bupset.pdf"), width = 4.8, height = 4.94)
print(p)
dev.off()
# SHM analysis from sequence/germline alignment fields stored in the curated B-cell object.
airr_input <- bcell@meta.data %>%
  rownames_to_column("sequence_id") %>%
  filter(
    !is.na(sequence_alignment), sequence_alignment != "",
    !is.na(germline_alignment), germline_alignment != ""
  ) %>%
  transmute(
    sequence_id,
    sequence_alignment = as.character(sequence_alignment),
    germline_alignment = as.character(germline_alignment)
  )

mutations <- observedMutations(
  airr_input,
  sequenceColumn = "sequence_alignment",
  germlineColumn = "germline_alignment",
  regionDefinition = IMGT_V,
  frequency = TRUE,
  combine = TRUE,
  nproc = 1
)

shm_cell <- mutations %>% dplyr::select(cell_id = sequence_id, SHM_freq = mu_freq)
shm_cell_full <- tibble(cell_id = Cells(bcell)) %>%
  left_join(shm_cell, by = "cell_id") %>%
  mutate(SHM_freq = ifelse(is.na(SHM_freq), 0, SHM_freq))

bcell$SHM_freq <- shm_cell_full$SHM_freq[match(Cells(bcell), shm_cell_full$cell_id)]

df_shm <- bcell@meta.data %>%
  filter(!is.na(SHM_freq), !is.na(IGH_c_call), grepl("^IGH", IGH_c_call))

isotype_order <- c("IGHA1", "IGHA2", "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHD", "IGHM")
isotype_colors <- c(
  "#a2d2e7", "#67a8cd", "#FFF7C1", "#ffc17f", "#f5a65b", "#e64532", "#b3e19b", "#6fb3a8"
)

df_shm$celltype <- factor(df_shm$celltype)
df_shm$IGH_c_call <- factor(df_shm$IGH_c_call, levels = isotype_order)

p_isotype <- ggplot(df_shm, aes(x = IGH_c_call, y = SHM_freq, fill = IGH_c_call)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.5, fatten = 1.5, color = "black", alpha = 0.8) +
  scale_fill_manual(values = isotype_colors, name = "Isotype") +
  scale_y_continuous(limits = c(0, 0.25)) +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right") +
  labs(x = NULL, y = "Somatic hypermutation frequency", title = "SHM frequency by IGH isotype")

ggsave(file.path(FIGURE_DIR, "B_SHMIGH.pdf"), p_isotype, width = 3.8, height = 3.6)

plot_df <- bcell@meta.data %>%
  filter(!is.na(SHM_freq), !is.na(celltype)) %>%
  mutate(orig.ident = factor(orig.ident, levels = selected_idents), celltype = factor(celltype))

plot_colors <- c(
  "#ffc17f", "#FFF7C1", "#F3BBB1", "#6fb3a8", "#DAEAFA", "#a2d2e7", "#67a8cd",
  "#A8B7DB", "#9a7fbd", "#cdb6da", "#b3e19b", "#50aa4b", "#ebf0b5", "#CCEA9C",
  "#A58DB3", "#ff9d9f", "#cf9f88"
)

celltype_levels <- levels(plot_df$celltype)
celltype_colors <- setNames(plot_colors[seq_along(celltype_levels)], celltype_levels)

p <- ggplot(plot_df, aes(x = celltype, y = SHM_freq, fill = celltype)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.5, fatten = 1.5, alpha = 0.8, color = "black") +
  scale_fill_manual(values = celltype_colors, name = "Cell type") +
  facet_wrap(~ orig.ident, ncol = 4) +
  scale_y_continuous(limits = c(0, 0.2)) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    strip.background = element_rect(fill = "white", color = "black"),
    strip.text = element_text(face = "bold"),
    legend.position = "right"
  ) +
  labs(x = NULL, y = "Somatic Hypermutation Frequency (SHM)", title = "SHM frequency by cell type (per sample)")

ggsave(file.path(FIGURE_DIR, "B_SHMorigident.pdf"), p, width = 10, height = 6.7)
