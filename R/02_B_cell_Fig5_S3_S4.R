# B-cell analysis
if (!exists("RESULTS_DIR")) source(file.path("R", "00_config.R"))

bcell <- read_object(B_CELL_OBJECT)
Idents(bcell) <- "celltype"

celltype_colors <-c("#ffc17f","#FFF7C1","#F3BBB1","#6fb3a8","#DAEAFA","#a2d2e7","#67a8cd","#A8B7DB","#9a7fbd","#cdb6da","#b3e19b","#50aa4b",
              "#ebf0b5","#CCEA9C","#A58DB3","#ff9d9f","#cf9f88")

orig_clusters <- levels(bcell)
num_map <- setNames(seq_along(orig_clusters), orig_clusters)
bcell$cluster_num <- factor(Idents(bcell), levels = orig_clusters, labels = num_map)
p1 <- DimPlot(bcell, group.by = "cluster_num", cols = celltype_colors,
        reduction = "umap", label = TRUE, label.size = 3.5,
        pt.size = 1.2, raster = FALSE) +
  scale_color_manual(values = celltype_colors,
                     labels = paste0(seq_along(orig_clusters), ": ", orig_clusters)) +
  guides(color = guide_legend(
    override.aes = list(size = 3)))
ggsave(file.path(FIGURE_DIR, "Bumap.pdf"), p1,width = 6.1, height = 4.78)

umap_df <- Embeddings(bcell, "umap") %>%
  as.data.frame() %>%
  rownames_to_column(var = "cell") %>%
  mutate(
    orig.ident = bcell@meta.data$orig.ident,
    cluster = bcell@meta.data$celltype
  )

plot_idents <- selected_idents_overall

umap_df_full <- umap_df %>%
  right_join(
    data.frame(orig.ident = plot_idents),
    by = "orig.ident"
  )
cell_counts_full <- data.frame(orig.ident = plot_idents) %>%
  left_join(
    umap_df %>% group_by(orig.ident) %>% summarise(N = n()),
    by = "orig.ident"
  ) %>%
  mutate(N = ifelse(is.na(N), 0, N))
umap_df_full$orig.ident <- factor(umap_df_full$orig.ident, levels = plot_idents)
plot_data <- umap_df_full %>% filter(!is.na(cluster))
cell_counts_full$orig.ident <- factor(cell_counts_full$orig.ident, levels = plot_idents)
plot <- ggplot(plot_data, aes(x = umap_1, y = umap_2, color = cluster)) +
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
  guides(color = guide_legend(override.aes = list(size = 3)))+

  geom_text(
    data = cell_counts_full,
    aes(x = max(umap_df$umap_1), y = min(umap_df$umap_2), label = paste0("N=", N)),
    inherit.aes = FALSE,
    hjust = 1, vjust = 0,
    size = 4
  )
ggsave(file.path(FIGURE_DIR, "Borigident_umap.pdf"), plot=plot, width=9, height=7)

selected_idents <- selected_idents_bcell
Idents(bcell) <- "celltype"
cell_ratio_table <- prop.table(table(Idents(bcell), bcell$orig.ident), margin = 2)
cell_ratio <- as.data.frame(cell_ratio_table)
colnames(cell_ratio) <- c("celltype", "group", "Ratio")
cell_ratio$celltype <- factor(cell_ratio$celltype)
cell_count_table <- table(Idents(bcell), bcell$orig.ident)
cell_count <- as.data.frame(cell_count_table)
colnames(cell_count) <- c("celltype", "group", "Count")
cell_count$celltype <- factor(cell_count$celltype)

cell_ratio$group <- factor(cell_ratio$group, levels = rev(selected_idents))
cell_count$group <- factor(cell_count$group, levels = rev(selected_idents))

original_celltype_order <- levels(cell_ratio$celltype)
cell_ratio$celltype <- factor(cell_ratio$celltype, levels = rev(original_celltype_order))
cell_count$celltype <- factor(cell_count$celltype, levels = rev(original_celltype_order))

p_ratio <- ggplot(cell_ratio, aes(x = group, y = Ratio, fill = celltype)) +
  geom_col(width = 0.6, color = NA) +
  coord_flip() +
  scale_fill_manual(values = celltype_colors, breaks = original_celltype_order) +
  labs(title = "Cell type proportion by sample", y = "Proportion", x = NULL) +
  theme_classic() +
  theme(
    plot.title = element_text(size = 10, face = "bold", hjust = 0),
    axis.text = element_text(size = 9),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8)
  )

p_count <- ggplot(cell_count, aes(x = group, y = Count, fill = celltype)) +
  geom_col(width = 0.6, color = NA) +
  coord_flip() +
  scale_fill_manual(values = celltype_colors, breaks = original_celltype_order) +
  labs(title = "Cell type absolute count by sample", y = "Count", x = NULL) +
  theme_classic() +
  theme(
    plot.title = element_text(size = 10, face = "bold", hjust = 0),
    axis.text = element_text(size = 9),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8)
  )
final_plot <- p_ratio / p_count + plot_layout(heights = c(1, 1), guides = "collect") &
  theme(legend.position = "right")
ggsave(file.path(FIGURE_DIR, "Bproportion.pdf"), plot=final_plot, width=8.96, height=4.69)

marker_genes_B <-  c("MS4A1","CD79A","CD34","DNTT","RAG1", "MKI67","TCL1A","CD24","CD38","IGHD","IGHM","CD27","GPR183","AIM2",
                     "TBX21","FCRL5","MZB1","XBP1","IGHA1","IGHG1")

p1 <- DotPlot(bcell, features = marker_genes_B)
data <- p1$data

data$celltype <- data$id

p2 <- ggplot(data, aes(x = features.plot, y = id)) +

  geom_point(aes(size = pct.exp, fill = avg.exp.scaled), shape = 21, color = "black", stroke = 1) +

  scale_fill_gradientn(
    colours = c("#0b4079","#72b0d4", "white","#ef9778", "#65001d"),
    name = "Scaled expression",
    limits = c(min(data$avg.exp.scaled), max(data$avg.exp.scaled))
  ) +

  scale_size_area( max_size = 6,limits = c(0, 100),breaks = c(0, 25, 50, 75, 100),name = "Percent Expressed" ) +

  theme_bw() +
  theme(

    axis.text.x = element_text(angle = 45, hjust = 1,size = 11,color = "black"),
    axis.text.y = element_text(size = 11,color = "black",face = "italic"),
    axis.title = element_blank(),
    legend.position = "right", legend.box = "vertical",
    legend.title = element_text(size = 11), legend.text = element_text(size = 9),
    legend.spacing.y = unit(0.2, "cm"),
    panel.grid.major = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2)
  ) +

  scale_y_discrete(limits = rev)+

  guides(
    size = guide_legend( title = "Percent Expressed",  order = 1,  override.aes = list(fill = "grey75") ),
    fill = guide_colorbar(
      title = "Scaled expression", barwidth = 0.6, barheight = 5,  ticks.colour = "black", frame.colour = "black", order = 2
    )
  )
ggsave(file.path(FIGURE_DIR, "Bmarker.pdf"), plot=p2, width=7.63, height=3.54)

bcell$treat2 <- ifelse(bcell$treatment=="BL","BL","post")
deg_BM <- run_pseudobulk_DE(bcell, "BM", out_prefix="BM", min_cells=20)
deg_BLOOD <- run_pseudobulk_DE(bcell, "BLOOD", out_prefix="BLOOD", min_cells=20)

res_BM <- run_enrichr(deg_BM, file.path(TABLE_DIR, "Enrichr_BM"), "BM_Post_vs_BL")
res_BLOOD <- run_enrichr(deg_BLOOD, file.path(TABLE_DIR, "Enrichr_BLOOD"), "BLOOD_Post_vs_BL")

subtype_colors <- c("BM" = "#4DBBD5FF", "BLOOD" = "#EC911F")
direction_colors <- c("Up" = "#F8B2A2", "Down" = "#CFCCE3")
plot_tornado_facet <- function(df, title) {
  df %>%
    group_by(Tissue) %>%
    mutate(Term_ord = fct_reorder(Term_clean, LogP)) %>%
    ungroup() %>%
    ggplot(aes(LogP, Term_ord, fill=Direction)) +
    geom_col(width=0.7, alpha=0.85, color="white", linewidth=0.3) +
    geom_vline(xintercept=0, color="grey40", linewidth=0.5) +
    geom_text(aes(x = 0, label = Term_clean,hjust = ifelse(Direction == "Up", 1.02, -0.02)),
              size = 3,color = "black")+
    scale_fill_manual(values=direction_colors, breaks = c("Up","Down"),labels=c("Up-regulated","Down-regulated")) +
    scale_x_continuous(expand=expansion(mult=0.1),
                       labels=function(x) ifelse(x>=0,x,abs(x))) +
    labs(x="-log10(P value)", y=NULL, title=title, fill="Direction") +
    facet_grid2(Tissue~., scales="free_y", space="free_y", switch="y",
                strip=strip_themed(
                  background_y=elem_list_rect(fill=subtype_colors[df$Tissue %>% unique()], color=NA),
                  text_y=elem_list_text(color="white", face="bold", size=11)
                )) +
    theme_minimal(base_size=12) +
    theme(axis.text.y=element_blank(), axis.ticks.y=element_blank(),
          panel.grid.major.y=element_blank(), panel.grid.minor=element_blank(),
          panel.grid.major.x=element_line(color="grey92", linewidth=0.3),
          strip.placement="outside", strip.background.y=element_blank(),
          plot.title=element_text(hjust=0.5, face="bold", size=14),
          legend.position="bottom", plot.margin=margin(15,20,15,15))
}
clean_go <- clean_go_term
go_df <- bind_rows(
  prepare_enrich_df(res_BM, "Up_GO_Biological_Process_2025", "Down_GO_Biological_Process_2025", "BM", 15, clean_go),
  prepare_enrich_df(res_BLOOD, "Up_GO_Biological_Process_2025", "Down_GO_Biological_Process_2025", "BLOOD", 15, clean_go)
) %>% mutate(Tissue=factor(Tissue, levels=c("BM","BLOOD")))
p_go <- plot_tornado_facet(go_df, "Enriched GO Biological Processes")
ggsave(file.path(FIGURE_DIR, "GO_BP_Tornado_Facet.pdf"), p_go, width=12, height=10)

clean_reactome <- clean_reactome_term
react_df <- bind_rows(
  prepare_enrich_df(res_BM, "Up_Reactome_Pathways_2024", "Down_Reactome_Pathways_2024", "BM", 12, clean_reactome),
  prepare_enrich_df(res_BLOOD, "Up_Reactome_Pathways_2024", "Down_Reactome_Pathways_2024", "BLOOD", 12, clean_reactome)
) %>% mutate(Tissue=factor(Tissue, levels=c("BM","BLOOD")))
p_react <- plot_tornado_facet(react_df, "Enriched Reactome Pathways")
ggsave(file.path(FIGURE_DIR, "Reactome_Tornado_Facet.pdf"), p_react, width=10.5, height=10)
