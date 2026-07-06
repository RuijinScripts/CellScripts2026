# T-cell analysis
if (!exists("RESULTS_DIR")) source(file.path("R", "00_config.R"))

tcell <- read_object(T_CELL_OBJECT)
Idents(tcell) <- "celltype"

celltype_colors <-c("#F1E2C9","#F9DA65","#FDBF6F","#A3504F","#E7B962","#F1A0A1","#F39B74","#ebf0b5","#b3e19b","#50aa4b","#cf9f88","#AFAF69","#CCEA9C",
              "#A58DB3","#ff9d9f","#C390BA")
plot1 <- DimPlot(tcell,
              cols = celltype_colors,
              reduction = "umap",
              label = TRUE,
              label.size = 3.5,
              repel = TRUE,
              pt.size = 1.2, raster = FALSE)

ggsave(file.path(FIGURE_DIR, "Tumap.pdf"), plot=plot1, width=8.93, height=6.82)

Idents(tcell) <- "celltype"
selected_idents <- selected_idents_overall
cell_ratio_table <- prop.table(table(Idents(tcell), tcell$orig.ident), margin = 2)
cell_ratio <- as.data.frame(cell_ratio_table)
colnames(cell_ratio) <- c("celltype", "group", "Ratio")

cell_count_table <- table(Idents(tcell), tcell$orig.ident)
cell_count <- as.data.frame(cell_count_table)
colnames(cell_count) <- c("celltype", "group", "Count")

cell_ratio$Subtype <- ifelse(grepl("BM", cell_ratio$group, ignore.case = TRUE), "BM", "Blood")
cell_count$Subtype <- ifelse(grepl("BM", cell_count$group, ignore.case = TRUE), "BM", "Blood")

cell_ratio$group <- factor(cell_ratio$group, levels = selected_idents)
cell_count$group <- factor(cell_count$group, levels = selected_idents)

cell_ratio$Subtype <- factor(cell_ratio$Subtype, levels = c("Blood","BM"))
cell_count$Subtype <- factor(cell_count$Subtype, levels = c("Blood","BM"))

subtype_colors <- c("BM" = "#4DBBD5FF", "Blood" = "#EC911F")

cell_ratio$group    <- factor(cell_ratio$group, levels = rev(levels(cell_ratio$group)))
cell_ratio$celltype <- factor(cell_ratio$celltype, levels = rev(levels(cell_ratio$celltype)))
cell_count$group    <- factor(cell_count$group, levels = rev(levels(cell_count$group)))
cell_count$celltype <- factor(cell_count$celltype, levels = rev(levels(cell_count$celltype)))

p_ratio <- ggplot(cell_ratio, aes(x = group, y = Ratio, fill = celltype)) +
  geom_col(position = "stack", width = 0.8) +
  coord_flip() +
  facet_grid2(
    Subtype ~ ., scales = "free_y", space = "free_y",
    strip = strip_themed(
      background_y = elem_list_rect(fill = subtype_colors, color = NA),
      text_y = elem_list_text(color = "white", face="bold")
    ),
    switch = "y"
  ) +
  scale_fill_manual(values = celltype_colors,breaks = rev(levels(cell_ratio$celltype))) +
  labs(title = "Cell type proportion by sample", y = "Proportion", x = NULL) +
  theme_classic() +
  theme(
    strip.background = element_blank(),
    strip.placement = "outside",
    axis.text = element_text(size = 9),
    plot.title = element_text(size = 12, face = "bold"),
    legend.position = "right"
  )

p_count <- ggplot(cell_count, aes(x = group, y = Count, fill = celltype)) +
  geom_col(position = "stack", width = 0.8) +
  coord_flip() +
  facet_grid2(
    Subtype ~ ., scales = "free_y", space = "free_y",
    strip = strip_themed(
      background_y = elem_list_rect(fill = subtype_colors, color = NA),
      text_y = elem_list_text(color = "white", face="bold")
    ),
    switch = "y"
  ) +
  scale_fill_manual(values = celltype_colors,breaks = rev(levels(cell_ratio$celltype))) +
  labs(title = "Cell type absolute count by sample", y = "Count", x = NULL) +
  theme_classic() +
  theme(
    strip.background = element_blank(),
    strip.placement = "outside",
    axis.text = element_text(size = 9),
    plot.title = element_text(size = 12, face = "bold"),
    legend.position = "right"
  )
final_plot <- p_ratio / p_count + plot_layout(heights = c(1, 1), guides = "collect")

ggsave(file.path(FIGURE_DIR, "T_celltype_proportion_and_count.pdf"), final_plot, width = 10, height = 6.8)

marker_genes <- c(
  "CD3E","CD3D","CD4","CD8A","CD8B",
  "CCR7","SELL","LEF1","IL7R","GPR183","LTB","KLF2","TOB1","TCF7",
  "TBX21","IFNG","GATA3","RORA","RORC",
  "FOXP3","CTLA4","TIGIT",
  "GZMK","DUSP2","CX3CR1","GZMH","PRF1","GZMB","NKG7","GNLY",
  "HAVCR2","KLRB1","SLC4A10","ZBTB16","TRDC","TRGC2","MKI67","CD69"
)
p1 <- DotPlot(tcell, features = marker_genes)
data <- p1$data

data$celltype <- data$id

p2 <- ggplot(data, aes(x = features.plot, y = id)) +

  geom_point(aes(size = pct.exp, fill = avg.exp.scaled), shape = 21, color = "black", stroke = 1) +

  scale_fill_gradientn(
    colours = c("#0b4079","#72b0d4", "white","#ef9778", "#65001d"),
    name = "Scaled Expression",
    limits = c(min(data$avg.exp.scaled), max(data$avg.exp.scaled))
  ) +

  scale_size_area(
    max_size = 6,
    limits = c(0, 100),
    breaks = c(0, 25, 50, 75, 100),
    name = "Percent Expressed"
  ) +

  theme_bw() +
  theme(

    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 11,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 11,
      color = "black",
      face = "italic"
    ),

    axis.title = element_blank(),

    legend.position = "right",
    legend.box = "vertical",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 9),
    legend.spacing.y = unit(0.2, "cm"),

    panel.grid.major = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2)
  ) +

  scale_y_discrete(limits = rev)+

  guides(
    size = guide_legend(
      title = "Percent Expressed",
      order = 1,
      override.aes = list(fill = "grey75")
    ),
    fill = guide_colorbar(
      title = "Scaled Expression",
      barwidth = 0.6,
      barheight = 5,
      ticks.colour = "black",
      frame.colour = "black",
      order = 2
    )
  )
ggsave(file.path(FIGURE_DIR, "Tmarker.pdf"), plot=p2, width=12.58, height=4.32)


tcell$sample_time <- as.character(tcell$orig.ident)

tcell <- JoinLayers(tcell)
counts_mat <- GetAssayData(tcell, assay = "RNA", layer = "counts")

meta <- tcell@meta.data[colnames(counts_mat), , drop = FALSE]
stopifnot(identical(rownames(meta), colnames(counts_mat)))

sample_time <- factor(meta$sample_time)
group_mat <- Matrix::sparse.model.matrix(~ 0 + sample_time)
colnames(group_mat) <- levels(sample_time)

pb_all <- counts_mat %*% group_mat
pb_all <- as.matrix(pb_all)

meta_sample <- data.frame(
  sample_time = colnames(pb_all),
  stringsAsFactors = FALSE
)

meta_sample$time <- sub(".*_", "", meta_sample$sample_time)

meta_sample <- meta_sample %>%
  filter(time %in% c("BL", "1m", "2m", "3m", "4m", "5m", "6m"))

counts <- pb_all[, meta_sample$sample_time, drop = FALSE]

group <- factor(
  meta_sample$time,
  levels = c("BL", "1m", "2m", "3m", "4m", "5m", "6m")
)

dge <- DGEList(counts = counts, group = group)

keep <- filterByExpr(dge, group = group)
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge)
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)

dge <- estimateDisp(dge, design)
fit <- glmQLFit(dge, design)

time_levels <- levels(group)
contrast_post <- rep(0, length(time_levels))
contrast_post <- c( BL = -1,"1m" = 1/3,"2m" = 1/3,"3m" = 1/3,"4m" = 0,"5m" = 0,"6m" = 0)

qlf_post <- glmQLFTest(fit, contrast = contrast_post)

deg_post <- topTags(qlf_post, n = Inf)$table %>%
  as.data.frame() %>%
  rownames_to_column("gene") %>%
  filter(!is.na(logFC)) %>%
  distinct(gene, .keep_all = TRUE)

gene_list_post <- deg_post$logFC
names(gene_list_post) <- deg_post$gene
gene_list_post <- sort(gene_list_post, decreasing = TRUE)

gsea_post <- tryCatch({
  gseGO(geneList = gene_list_post,
        OrgDb = org.Hs.eg.db,
        ont = "BP",
        keyType = "SYMBOL",
        minGSSize = 10,
        maxGSSize = 500,
        pvalueCutoff = 0.05)
}, error = function(e) NULL)

if (is.null(gsea_post) || nrow(gsea_post@result) == 0) {
  stop("No GSEA result was obtained for the combined Post vs BL comparison; cannot continue.")
}

top_up <- 12
top_down <- 8

df_post <- gsea_post@result %>%
  filter(!is.na(NES), !is.na(p.adjust)) %>%
  mutate(logP = -log10(p.adjust))

df_up <- df_post %>% arrange(desc(NES)) %>% slice_head(n = top_up)
df_down <- df_post %>% arrange(NES) %>% slice_head(n = top_down)

unified_df <- bind_rows(df_up, df_down) %>%
  distinct(ID, .keep_all = TRUE) %>%
  arrange(desc(NES)) %>%
  mutate(Description = factor(Description, levels = rev(unique(Description))))

unified_ids <- unified_df$ID
unified_desc <- setNames(unified_df$Description, unified_ids)

pathways <- gsea_post@geneSets[unified_ids]

df_dot_post <- unified_df

ridge_list_post <- list()
for (pid in unified_ids) {
  genes_in_pathway <- pathways[[pid]]
  logfc_vals <- gene_list_post[intersect(names(gene_list_post), genes_in_pathway)]
  if (length(logfc_vals) == 0) next
  logp_val <- df_dot_post$logP[df_dot_post$ID == pid]
  if (length(logp_val) == 0) logp_val <- NA
  ridge_list_post[[pid]] <- data.frame(
    gene = names(logfc_vals),
    Description = unified_desc[pid],
    logFC = logfc_vals,
    logP = logp_val,
    stringsAsFactors = FALSE
  )
}
ridge_df_post <- bind_rows(ridge_list_post) %>% drop_na(logFC)

ridge_df_post$Description <- factor(ridge_df_post$Description, levels = levels(unified_df$Description))

ridge_colors <- colorRampPalette(c("#B6B3D6", "#CFCCE3", "#D5D3DE", "#F6DFD6", "#F8B2A2", "#F1837A"))(100)
dot_colors   <- colorRampPalette(c("#008bcd", "#eeeeee", "#fc4e00"))(100)

p_dot_post <- ggplot(df_dot_post, aes(x = 0, y = Description)) +
  geom_point(aes(color = NES, size = logP)) +
  scale_color_gradientn(colors = dot_colors, name = "NES") +
  scale_size_continuous(name = NULL) +
  guides(size = "none") +
  scale_x_continuous(expand = c(0, 0)) +
  theme_minimal(base_size = 12) +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 12, hjust = 1),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    plot.margin = margin(5, 0, 5, 10),
    legend.position = "right"
  )

p_ridge_post <- ggplot(ridge_df_post, aes(x = logFC, y = Description, fill = logP)) +
  ggridges::geom_density_ridges(scale = 1.25, alpha = 0.88, color = "black", size = 0.25) +
  scale_fill_gradientn(colors = ridge_colors, name = "-log10(p)") +
  labs(x = "Log2FoldChange", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y = element_blank(),
    axis.text.x = element_text(size = 12),
    panel.grid = element_blank(),
    plot.margin = margin(5, 10, 5, 0),
    legend.position = "right"
  )

p_left <- p_dot_post + p_ridge_post +
  plot_layout(widths = c(1, 4), guides = "collect") &
  theme(legend.position = "right")

target_tps <- c("1m", "2m", "3m", "4m", "5m", "6m")
nes_list <- list()
for (tp in target_tps) {
  message("Processing ", tp, " vs BL...")

  contrast_tp <- rep(0, length(time_levels))
  names(contrast_tp) <- time_levels
  contrast_tp[tp] <- 1
  contrast_tp["BL"] <- -1

  qlf_tp <- glmQLFTest(fit, contrast = contrast_tp)

  deg_tp <- topTags(qlf_tp, n = Inf)$table %>%
    as.data.frame() %>%
    rownames_to_column("gene") %>%
    filter(!is.na(logFC)) %>%
    distinct(gene, .keep_all = TRUE)

  gene_list_tp <- deg_tp$logFC
  names(gene_list_tp) <- deg_tp$gene
  gene_list_tp <- sort(gene_list_tp, decreasing = TRUE)
  fgsea_res <- fgsea(pathways = pathways,
                     stats = gene_list_tp,
                     minSize = 10,
                     maxSize = 500,
                     nproc = 1)

  nes_tp <- setNames(fgsea_res$NES, fgsea_res$pathway)
  nes_list[[tp]] <- nes_tp[unified_ids]
}

nes_matrix <- do.call(cbind, nes_list)
rownames(nes_matrix) <- unified_desc[unified_ids]
colnames(nes_matrix) <- target_tps

nes_df <- as.data.frame(nes_matrix) %>%
  rownames_to_column("Pathway") %>%
  pivot_longer(-Pathway, names_to = "Time", values_to = "NES")

nes_df$Pathway <- factor(nes_df$Pathway, levels = levels(unified_df$Description))

p_heatmap <- ggplot(nes_df, aes(x = Time, y = Pathway, fill = NES)) +
  geom_tile(color = "white", size = 0.25) +
  scale_fill_gradient2(low = "#008bcd", mid = "white", high = "#fc4e00", midpoint = 0,
                       name = "NES", na.value = "grey90") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.position = "right",
    plot.margin = margin(5, 10, 5, 5)
  )+coord_fixed(ratio = 1)

combined_plot <- p_left + p_heatmap +
  plot_layout(ncol = 3, widths = c(1, 2,3), guides = "collect") &
  theme(legend.position = "right")

ggsave(file.path(FIGURE_DIR, "GSEA_ridge_dot_plus_heatmap.pdf"),
       plot = combined_plot,
       width = 14.3,
       height = 7.7,
       limitsize = FALSE)

gene_sets_all <- list(
  "Naïve" = c(
    "IL7R", "CCR7", "SELL", "FOXP1", "KLF2", "KLF3", "LEF1", "TCF7",
    "ACTN1", "BTG1", "BTG2", "TOB1", "FOXO1"
  ),
  "Activation/Effector function" = c(
    "FAS", "CD44", "CD69", "CD38", "NKG7", "KLRB1", "KLRD1", "KLRG1",
    "CX3CR1", "CD300A", "FGFBP2", "ID2", "ID3", "PRDM1", "RUNX3",
    "TBX21", "ZEB2", "BATF", "NR4A1", "NR4A2", "HOPX", "FOS", "FOSB",
    "FOSL2", "JUN", "JUNB", "JUND", "STAT1", "STAT3", "EOMES", "AHR"
  ),
  "Cytotoxicity" = c(
    "GZMA", "GZMB", "GZMH", "GZMK", "GZMM", "GNLY", "PRF1", "IFNG",
    "TNF", "SERPINB9", "CTSA", "CTSB", "CTSC", "CTSD", "CTSH", "CTSW",
    "CST7", "CAPN2", "PLEK", "SERPINB1", "SERPINB6", "CST3", "CSTB",
    "LAMP1", "LAMP3"
  ),
  "Exhaustion" = c(
    "PDCD1", "LAYN", "HAVCR2", "LAG3", "CTLA4", "TIGIT", "TOX", "VSIR",
    "BTLA", "ENTPD1", "CD244", "LILRB1", "CD160", "LAIR1",
    "TOX2", "BATF", "PRDM1", "DUSP4"
  ),
  "Cytokine/Cytokine receptor" = c(
    "CSF1", "CSF2", "ADAM19", "ADAM8", "ADAM12", "CD70", "IL12RB2",
    "IL17A", "IL17F", "IL10RA", "IL1R1", "IL1R2", "IL21R", "IL21",
    "IL26", "IL2RA", "IL2RB", "IL2RG", "IL32", "IL6R", "TGFB1",
    "TGFBR2", "TGFBR3", "IL16", "IL17RA", "IL18RAP", "IL9R",
    "ADAM10", "METRNL"
  ),
  "TCR signaling" = c(
    "CALM1", "CALM2", "CALM3", "CD4", "CAST", "CD247", "CD3D", "CD3E",
    "CD3G", "CSK", "DOK2", "FYN", "LCK", "NFATC1", "NFATC2", "PLEK",
    "PTPN11", "PTPN13", "PTPN2", "PTPN22", "PTPN4", "PTPN6", "PTPN7",
    "PTPRC", "PTPRCAP", "S100A10", "S100A11", "S100A4", "S100A6",
    "ZAP70", "DUSP1", "DUSP2", "DUSP4", "DUSP16", "LAT", "FOS", "FOSB",
    "FOSL2", "JUN", "JUNB", "JUND", "NR4A1", "NR4A2", "BATF", "IRF1",
    "SH2D1A", "SH2D2A", "MAP2K3", "MAP3K4", "MAP3K8", "MAP4K1",
    "NFKB2", "NFKBIA", "NFKBIZ", "REL", "RELB"
  )
)
gene_sets_all <- lapply(gene_sets_all, unique)
selected_modules <- names(gene_sets_all)

tcell <- AddModuleScore(
  tcell,
  features = gene_sets_all,
  name = "TcellModuleScore"
)

score_cols_raw <- paste0("TcellModuleScore", seq_along(selected_modules))

colnames(tcell@meta.data)[
  match(score_cols_raw, colnames(tcell@meta.data))
] <- selected_modules

tcell_cd8 <- subset(tcell, subset = grepl("CD8", celltype))

time_levels <- c("BL", "1m", "2m", "3m", "4m","5m", "6m")

cell_level_long <- tcell_cd8@meta.data %>%
  dplyr::select(celltype, treatment, all_of(selected_modules)) %>%
  pivot_longer(
    cols = all_of(selected_modules),
    names_to = "Module", values_to = "Score"
  ) %>%
  filter(!is.na(Score)) %>%
  mutate(
    Module = factor(Module, levels = selected_modules),
    treatment = factor(treatment, levels = time_levels)
  )
custom_celltype_order <- c( "CD8_Tn", "CD8_Tem", "CD8_Teff_GZMK", "CD8_Teff_GZMKGZMB",
                            "CD8_Teff_GZMB", "CD8_Tpex", "CD8_prolif")

cell_level_long$celltype <- factor(cell_level_long$celltype, levels = custom_celltype_order)
plot_module_violin <- function(df_long, module_name, show_x = FALSE) {

  df <- df_long %>% filter(Module == module_name)

  celltypes <- levels(df$celltype)
  time_levels <- levels(df$treatment)
  n_time <- length(time_levels)

  palette_time <- colorRampPalette(

    c("#8dc2f6", "#fef4ae","#fde699", "#fcb777", "#ef764f", "#e45238", "#d43325")
  )(n_time)
  dodge_w <- 0.85
  violin_width <- 0.8

  p <- ggplot(df, aes(x = celltype, y = Score)) +
    geom_violin(
      aes(fill = treatment),  position = position_dodge(width = dodge_w),
      width = violin_width, color = "grey40", linewidth = 0.32,
      alpha = 0.85, scale = "width"
    ) +

    geom_boxplot(
      aes(group = interaction(celltype, treatment)), width = 0.04,
      position = position_dodge(width = dodge_w), outlier.shape = NA,
      color = "black", fill = "black", alpha = 0.7, linewidth = 0.32
    ) +

    stat_summary(
      aes(group = interaction(celltype, treatment)),
      fun = median, geom = "point", shape = 21, size = 1.3, fill = "white", color = "black",
      stroke = 0.4, position = position_dodge(width = dodge_w)
    ) +
    scale_fill_manual(values = palette_time) +
    scale_x_discrete(expand = expansion(mult = c(0.01, 0.01))) +
    theme_classic(base_size = 10) +
    theme(
      legend.position = "right", legend.title = element_text(size = 9), legend.text  = element_text(size = 8),
      axis.text.y = element_text(size = 9), axis.title.y = element_text(size = 11, face = "bold"),
      plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
      panel.grid.major.y = element_line(color = "grey92", linewidth = 0.25),
      axis.line = element_line(color = "black", linewidth = 0.3),

      axis.text.x  = if (show_x) element_text(angle = 45, hjust = 1, size = 9) else element_blank(),
      axis.ticks.x = if (show_x) element_line() else element_blank(),
      axis.title.x = element_blank()
    ) +
    labs( title = module_name, y = "Module Score",  fill = "Timepoint" )

  return(p)
}
ncol_plot <- 2
n_modules <- length(selected_modules)

bottom_idx <- ((n_modules - 1) %/% ncol_plot) * ncol_plot + 1
bottom_modules <- selected_modules[bottom_idx:n_modules]

all_plots <- list()

for (module in selected_modules) {
  show_x <- module %in% bottom_modules
  all_plots[[module]] <- plot_module_violin(
    cell_level_long, module, show_x = show_x )
}
combined_plot <- wrap_plots(all_plots, ncol = 2) +
  plot_layout(guides = "collect") &
  theme( legend.position = "right",legend.direction = "vertical" )

ggsave(file.path(FIGURE_DIR, "CD8_all_modules_combined.pdf"), combined_plot, width = 20, height = 6)
