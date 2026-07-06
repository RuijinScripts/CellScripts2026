# CellChat analysis
if (!exists("RESULTS_DIR")) source(file.path("R", "00_config.R"))

scRNA <- read_object(SC_OBJECT)
scRNA$celltype <- Idents(scRNA)

scRNA$group <- factor(ifelse(scRNA$treatment == "BL", "pre", "post"), levels = c("pre", "post"))

sc_list <- SplitObject(scRNA, split.by = "group")

options(future.globals.maxSize = 8 * 1024^3)
future::plan("multisession", workers = FUTURE_WORKERS)
on.exit(future::plan("sequential"), add = TRUE)

cellchat_list <- lapply(sc_list, function(x) {
  x <- JoinLayers(x)
  data_input <- GetAssayData(x, assay = "RNA", layer = "data")
  meta <- x@meta.data
  x$celltype <- Idents(x)
  cellchat <- createCellChat(object = data_input, meta = meta, group.by = "celltype")
  cellchat@DB <- CellChatDB.human
  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  cellchat <- projectData(cellchat, PPI.human)
  cellchat <- computeCommunProb(cellchat)
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  return(cellchat)
})

cellchat <- mergeCellChat(cellchat_list, add.names = names(cellchat_list))

df_net_pre <- subsetCommunication(cellchat_list[["pre"]])
df_net_post <- subsetCommunication(cellchat_list[["post"]])
write.csv(df_net_pre, file.path(TABLE_DIR, "df.net_pre.csv"), row.names = FALSE)
write.csv(df_net_post, file.path(TABLE_DIR, "df.net_postall.csv"), row.names = FALSE)

get_signal_celltypes <- function(prob) {
  row_signal <- rowSums(apply(prob, c(1, 3), sum))
  col_signal <- rowSums(apply(prob, c(2, 3), sum))
  intersect(rownames(prob)[row_signal > 0], colnames(prob)[col_signal > 0])
}

common_ct_signal <- intersect(
  get_signal_celltypes(cellchat@net$pre$prob),
  get_signal_celltypes(cellchat@net$post$prob)
)

for (slot_name in c("prob", "pval")) {
  cellchat@net$pre[[slot_name]] <- cellchat@net$pre[[slot_name]][common_ct_signal, common_ct_signal, , drop = FALSE]
  cellchat@net$post[[slot_name]] <- cellchat@net$post[[slot_name]][common_ct_signal, common_ct_signal, , drop = FALSE]
}
for (slot_name in c("count", "weight")) {
  cellchat@net$pre[[slot_name]] <- cellchat@net$pre[[slot_name]][common_ct_signal, common_ct_signal, drop = FALSE]
  cellchat@net$post[[slot_name]] <- cellchat@net$post[[slot_name]][common_ct_signal, common_ct_signal, drop = FALSE]
}
for (ds in c("pre", "post", "joint")) {
  cellchat@idents[[ds]] <- droplevels(cellchat@idents[[ds]][cellchat@idents[[ds]] %in% common_ct_signal])
}
for (ds in c("pre", "post")) {
  if (!is.null(cellchat@images[[ds]])) {
    keep_cells <- names(cellchat@idents[[ds]])
    cellchat@images[[ds]] <- cellchat@images[[ds]][keep_cells]
  }
}

cellchat_sub <- subsetCellChat(cellchat, idents.use = common_ct_signal)

gg1 <- netVisual_heatmap(cellchat_sub)
gg2 <- netVisual_heatmap(cellchat_sub, measure = "weight")
pdf(file.path(FIGURE_DIR, "cellchat_celltype.pdf"), width = 10.5, height = 6)
p <- gg1 + gg2
print(p)
dev.off()

p1 <- as.grob(function() netVisual_circle(cellchat_list[["pre"]]@net$count,
                                          weight.scale = TRUE,
                                          label.edge = FALSE,
                                          targets.use = "Megakaryocyte/Platelets",
                                          title.name = "Pre"))
p2 <- as.grob(function() netVisual_circle(cellchat_list[["post"]]@net$count,
                                          weight.scale = TRUE,
                                          label.edge = FALSE,
                                          targets.use = "Megakaryocyte/Platelets",
                                          title.name = "Post"))
pdf(file.path(FIGURE_DIR, "cellchat_count.pdf"), width = 18, height = 9)
grid.arrange(p1, p2, ncol = 2)
dev.off()

df_net_pre <- subsetCommunication(cellchat_list[["pre"]])
df_net_post <- subsetCommunication(cellchat_list[["post"]])

pathways_show_pre <- df_net_pre$pathway_name
pathways_show_post <- df_net_post$pathway_name

target_cell <- "Megakaryocyte/Platelets"

df_to_pre <- subset(df_net_pre, target == target_cell)

summary_count <- df_to_pre %>%
  group_by(source) %>%
  summarise(
    n_pathways = n_distinct(pathway_name),
    mean_prob = mean(prob, na.rm = TRUE)
  ) %>%
  arrange(desc(n_pathways))
write.csv(summary_count, file.path(TABLE_DIR, "cellchat_pre_to_platelet_summary.csv"), row.names = FALSE)

df_to_post <- subset(df_net_post, target == target_cell)
summary_count <- df_to_post %>%
  group_by(source) %>%
  summarise(n_pathways = n_distinct(pathway_name), mean_prob = mean(prob, na.rm = TRUE)) %>%
  arrange(desc(n_pathways))

write.csv(summary_count, file.path(TABLE_DIR, "cellchat_post_to_platelet_summary.csv"), row.names = FALSE)

target_cell <- "Megakaryocyte/Platelets"

df_pre  <- subset(df_net_pre,  target == target_cell)
df_post <- subset(df_net_post, target == target_cell)

df_merge <- merge(
  df_pre[, c("source", "pathway_name", "prob")],
  df_post[, c("source", "pathway_name", "prob")],
  by = c("source", "pathway_name"),
  suffixes = c("_pre", "_post"),
  all = TRUE
)

df_merge$prob_pre <- ifelse(is.na(df_merge$prob_pre), 0, df_merge$prob_pre)
df_merge$prob_post <- ifelse(is.na(df_merge$prob_post), 0, df_merge$prob_post)

df_merge <- df_merge %>%
  mutate(
    delta_prob = prob_post - prob_pre,
    log2FC = log2((prob_post + 1e-6) / (prob_pre + 1e-6))
  )

df_merge$pathway_name <- as.character(df_merge$pathway_name)
df_merge$delta_prob <- as.numeric(df_merge$delta_prob)

ordered_idx <- order(df_merge$delta_prob, na.last = TRUE)
df_merge$pathway_name <- factor(df_merge$pathway_name,
                                levels = unique(df_merge$pathway_name[ordered_idx]))

p <- ggplot(df_merge, aes(x = source, y = pathway_name, fill = delta_prob)) +
  geom_tile(color = "grey80") +
  scale_fill_gradientn(
    colours = c("#0b4079", "#72b0d4", "white", "#ef9778", "#65001d"),
    values  = scales::rescale(c(-0.15, -0.05, 0, 0.05, 0.15)),
    limits  = c(-0.15, 0.15),
    name    = "Interaction\nstrength change"
  )+
  labs(
    title = paste("Changes in signaling to", target_cell, "(Post - Pre)"),
    x = "Source cell", y = "Pathway"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    legend.title = element_text(size = 9)
  )
ggsave(file.path(FIGURE_DIR, "interactionpheatmap.pdf"), plot=p, width=8.65, height=7.38)

all_pathways <- df_merge %>%
  group_by(pathway_name) %>%
  summarise(
    avg_delta = mean(delta_prob, na.rm = TRUE)
  ) %>%
  arrange(avg_delta)

bar_pathway_plot <- ggplot(
  all_pathways,
  aes(x = reorder(pathway_name, avg_delta),
      y = avg_delta,
      fill = avg_delta)
) +
  geom_col() +

  scale_fill_gradientn(
    colours = c("#0b4079", "#72b0d4", "white", "#ef9778", "#65001d"),
    values  = scales::rescale(c(-0.15, -0.05, 0, 0, 0.05, 0.15)),
    limits  = c(-0.1, 0.1),
    name    = "Interaction\nstrength change"
  ) +

  coord_flip() +
  labs(
    title = paste("Average Pathway Activity Changes to", target_cell),
    x = "Signaling Pathway",
    y = "Average interaction strength change (Post - Pre)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(size = 10),
    legend.title = element_text(size = 10),
    plot.title = element_text(size = 12)
  )

ggsave(file.path(FIGURE_DIR, "pathway_barplot.pdf"), bar_pathway_plot, width = 5.83, height = 4.44)
graphics.off()
