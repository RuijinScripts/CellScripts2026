# Overall cell-type summary
if (!exists("RESULTS_DIR")) source(file.path("R", "00_config.R"))

scRNA <- read_object(SC_OBJECT)
Idents(scRNA) <- "celltype"

celltype_colors<-c("#007D9B","#E7B962","#CCEA9C","#b3e19b","#50aa4b","#F39B74","#F1A0A1","#A3504F","#cf9f88","#F9DA65","#f5a65b","#F1E2C9",
             "#ebf0b5","#a2d2e7","#67a8cd","#A8B7DB","#6fb3a8","#AFAF69","#C390BA","#A58DB3","#DAEAFA")
plot1 <- DimPlot(scRNA,
              cols = celltype_colors,
              reduction = "umap",group.by = "celltype",
              label = TRUE,
              label.size = 3.5,

              pt.size = 1.2, raster = FALSE) +
  guides(color = guide_legend(ncol = 1,override.aes = list(size = 3))) +
  theme(legend.position = "right")
ggsave(file.path(FIGURE_DIR, "umaptotal.pdf"), plot=plot1, width=10.5, height=8)

umap_df <- Embeddings(scRNA, "umap") %>%
  as.data.frame() %>%
  rownames_to_column(var = "cell") %>%
  mutate(
    orig.ident = scRNA@meta.data$orig.ident,
    cluster = scRNA@meta.data$celltype
  )
selected_idents <- selected_idents_overall
umap_df_full <- umap_df %>%
  right_join(
    data.frame(orig.ident = selected_idents),
    by = "orig.ident"
  )
cell_counts_full <- data.frame(orig.ident = selected_idents) %>%
  left_join(
    umap_df %>% group_by(orig.ident) %>% summarise(N = n()),
    by = "orig.ident"
  ) %>%
  mutate(N = ifelse(is.na(N), 0, N))
umap_df_full$orig.ident <- factor(umap_df_full$orig.ident, levels = selected_idents)
cell_counts_full$orig.ident <- factor(cell_counts_full$orig.ident, levels = selected_idents)

plot <- ggplot(umap_df_full, aes(x = umap_1, y = umap_2, color = cluster)) +
  geom_point(size = 1, alpha = 0.8) +
  scale_color_manual(values = celltype_colors) +
  facet_wrap(~orig.ident,ncol=4) +
  theme_classic() +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    strip.background = element_blank(),
    strip.text = element_blank()
  ) +

  geom_text(
    data = cell_counts_full,
    aes(x = max(umap_df$umap_1), y = max(umap_df$umap_2), label = orig.ident),
    inherit.aes = FALSE,
    hjust = 1, vjust = 1,
    size = 4
  ) +
  guides(color = guide_legend(ncol = 1,override.aes = list(size = 3))) +

  geom_text(
    data = cell_counts_full,
    aes(x = max(umap_df$umap_1), y = min(umap_df$umap_2), label = paste0("N=", N)),
    inherit.aes = FALSE,
    hjust = 1, vjust = 0,
    size = 4
  )
ggsave(file.path(FIGURE_DIR, "origident_umap.pdf"), plot=plot, width=9, height=6.5)

cell_ratio_table <- prop.table(table(Idents(scRNA), scRNA$orig.ident), margin = 2)
cell_ratio <- as.data.frame(cell_ratio_table)
colnames(cell_ratio) <- c("celltype", "group", "Ratio")

cell_ratio$Subtype <- ifelse(grepl("BM", cell_ratio$group, ignore.case = TRUE), "BM", "BLOOD")
cell_ratio$group <- factor(cell_ratio$group, levels = rev(selected_idents))
cell_ratio$Subtype <- factor(cell_ratio$Subtype, levels = c("BLOOD", "BM"))

subtype_colors <- c("BM" = "#4DBBD5FF", "Blood" = "#EC911F")

p <- ggplot(cell_ratio, aes(x = group, y = Ratio, fill = celltype)) +
  geom_bar(stat = "identity", position=position_stack(reverse = TRUE), width = 0.9) +
  facet_grid2(Subtype ~ ., scales = "free_y", space = "free_y",
              strip = strip_themed(
                background_y = elem_list_rect(fill = subtype_colors,color = NA),
                text_y = elem_list_text(color = "white")
              ),
              switch = "y") +
  scale_fill_manual(values = celltype_colors) +
  theme_classic() +
  coord_flip() +
  ylab("Cell type proportion") +
  xlab("Sample") +
  theme(

    strip.background = element_blank(),
    strip.background.y = element_blank(),
    strip.placement = "outside",
    strip.text.y = element_text(color = "white", face = "bold", size = 12),
    axis.text.y = element_text(size = 9, color = "black"),
    axis.text.x = element_text(size = 9, color = "black"),
    axis.title = element_text(size = 12, face = "bold"),
    panel.spacing = unit(0.2, "lines"),
    legend.position = "right",
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 9)
  ) +
  guides(fill = guide_legend(title = "Cell type"),color = guide_legend(ncol = 1))
ggsave(file.path(FIGURE_DIR, "propotion.pdf"), plot=p, width=12, height=5.5)

marker_genes <- c(
  "CD34", "PROM1", "KIT", "CD38", "SPINK2","MKI67","TOP2A",
  "MPO", "LTF", "FCGR3B","CSF3R","S100A8", "S100A9",
  "CLC","MS4A2", "CPA3",
  "GATA1", "KLF1", "GYPA", "HBA1", "HBB",
  "PPBP", "PF4", "ITGA2B", "ITGB3", "TUBB1",
  "CD3D", "CD3E", "CD4", "CD8A", "CD8B", "GZMK","GZMB","NCAM1", "KLRF1","NKG7", "TRDC",
  "CD19", "CD79A", "MS4A1", "CD79B", "IGHM","IGHD","MZB1", "JCHAIN", "IGHG1",
  "CD14", "LYZ", "FCGR3A", "MS4A7", "MACRO","C1QA","C1QB",
  "CD1C", "FCER1A","LILRA4", "CLEC4C"
)
p1 <- DotPlot(scRNA, features = marker_genes)
data <- p1$data
data$celltype <- data$id
p2 <- ggplot(p1$data, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, fill = avg.exp.scaled), shape = 21, color = "black", stroke = 0.7) +
  scale_fill_gradientn(
    colours = c("#0b4079","#72b0d4","white","#ef9778","#65001d"),
    name = "Scaled Expression",
    limits = range(p1$data$avg.exp.scaled)
  ) +
  scale_size_area(max_size = 5, limits = c(0,100), breaks = seq(0,100,25), name = "Percent Expressed") +

  scale_y_discrete(limits = rev) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11, color = "black"),
    axis.text.y = element_text(size = 11, color = "black", face = "italic"),
    axis.title = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 9),
    panel.grid.major = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2)
  ) +
  guides(
    size = guide_legend(order = 1, override.aes = list(fill = "grey75")),
    fill = guide_colorbar(order = 2, barwidth = 0.6, barheight = 5, ticks.colour = "black", frame.colour = "black")
  )
ggsave(file.path(FIGURE_DIR, "allmarker.pdf"), plot = p2, width = 14.66, height = 5.29)
