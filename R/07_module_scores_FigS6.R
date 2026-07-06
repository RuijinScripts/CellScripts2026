# Figure S6: module scores
if (!exists("RESULTS_DIR")) source(file.path("R", "00_config.R"))
scRNA <- read_object(SC_OBJECT)
scRNA$group <- ifelse(grepl("BL", scRNA$orig.ident), "pre", "post")

plot_inflammatory_response <- function(scRNA, gene_set, score_name) {
  valid_genes <- gene_set[[1]][gene_set[[1]] %in% rownames(scRNA)]
  if (length(valid_genes) == 0) stop("No valid genes found.")

  scRNA <- AddModuleScore(
    scRNA,
    features = list(valid_genes),
    name = score_name
  )

  score_column <- paste0(score_name, "1")

  celltypes_ordered <- c(
    "HSPC", "Cycling cell", "Myeloid_Early", "Myeloid_Mid",
    "Neutrophil", "Basophil/Mast",
    "Erythroblast", "RBC", "Megakaryocyte/Platelets",
    "CD4+T cell", "CD8+T cell", "gdT", "NK cell",
    "Pro B", "Cycling B", "B cell", "Plasma cell",
    "cDC", "pDC", "CM", "nCM"
  )

  df <- scRNA@meta.data %>%
    dplyr::select(celltype, group, all_of(score_column)) %>%
    filter(!is.na(celltype)) %>%
    filter(!celltype %in% c(
      "B cell", "Pro B", "Plasma cell", "Cycling B",
      "CD8+T cell", "CD4+T cell", "gdT",
      "Megakaryocyte/Platelets", "RBC", "Erythroblast"
    )) %>%
    mutate(
      group = factor(group, levels = c("pre", "post")),
      celltype = factor(celltype, levels = celltypes_ordered)
    ) %>%
    filter(!is.na(celltype))

  celltypes <- levels(droplevels(df$celltype))
  df$celltype <- factor(df$celltype, levels = celltypes)

  category_gap <- 0.72
  group_offset <- 0.125

  x_map <- setNames(
    seq_along(celltypes) * category_gap,
    celltypes
  )

  df$x_center <- x_map[as.character(df$celltype)]
  df$x_pos <- ifelse(
    df$group == "pre",
    df$x_center - group_offset,
    df$x_center + group_offset
  )

  celltype_colors <- c(
    "#007D9B", "#E7B962", "#CCEA9C", "#b3e19b", "#50aa4b",
    "#F39B74", "#F1A0A1", "#A3504F", "#cf9f88", "#F9DA65",
    "#f5a65b", "#F1E2C9", "#ebf0b5", "#a2d2e7", "#DAEAFA",
    "#67a8cd", "#A8B7DB", "#6fb3a8", "#AFAF69", "#C390BA",
    "#A58DB3"
  )

  celltype_color_map <- setNames(celltype_colors, celltypes_ordered)
  base_cols <- celltype_color_map[celltypes]

  lighten_color <- function(color, factor = 0.45) {
    col <- col2rgb(color)
    col <- col + (255 - col) * factor
    rgb(
      pmin(col, 255)[1, ],
      pmin(col, 255)[2, ],
      pmin(col, 255)[3, ],
      maxColorValue = 255
    )
  }

  darken_color <- function(color, factor = 0.12) {
    col <- col2rgb(color)
    col <- col * (1 - factor)
    rgb(
      col[1, ],
      col[2, ],
      col[3, ],
      maxColorValue = 255
    )
  }

  col_pre  <- sapply(base_cols, lighten_color)
  col_post <- sapply(base_cols, darken_color)

  fill_map <- setNames(
    c(col_pre, col_post),
    c(paste0(celltypes, "_pre"), paste0(celltypes, "_post"))
  )

  df <- df %>%
    mutate(
      fill_key = paste0(celltype, "_", group),
      fill_key = factor(
        fill_key,
        levels = c(paste0(celltypes, "_pre"), paste0(celltypes, "_post"))
      ),
      treat_simple = factor(
        group,
        levels = c("pre", "post"),
        labels = c("Pre", "Post")
      )
    )

  p <- ggplot(df, aes(x = x_pos, y = .data[[score_column]])) +
    geom_violin(
      aes(fill = fill_key, group = fill_key),
      width = 0.26,
      color = NA,
      alpha = 0.85,
      linewidth = 0,
      scale = "width",
      trim = TRUE
    ) +

    geom_boxplot(
      aes(group = fill_key),
      width = 0.045,
      outlier.shape = NA,
      fill = "white",
      color = "grey20",
      alpha = 0.85,
      linewidth = 0.35
    ) +

    stat_summary(
      aes(group = fill_key),
      fun = median,
      geom = "point",
      shape = 21,
      size = 1.8,
      fill = "white",
      color = "black",
      stroke = 0.6
    ) +
    scale_fill_manual(values = fill_map, guide = "none") +

    geom_point(
      aes(x = Inf, y = Inf, color = treat_simple),
      shape = 15,
      size = 4.5,
      show.legend = TRUE
    ) +

    scale_color_manual(
      name = "Treatment",
      values = c("Pre" = "grey80", "Post" = "grey35"),
      breaks = c("Pre", "Post")
    ) +

    scale_x_continuous(
      breaks = x_map,
      labels = names(x_map),
      expand = expansion(mult = c(0.01, 0.01))
    ) +

    theme_classic(base_size = 14) +
    theme(
      legend.position = "right",
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1,
        size = 12,
        color = "black"
      ),
      axis.text.y = element_text(size = 12, color = "black"),
      axis.title.y = element_text(size = 15, face = "bold"),
      axis.title.x = element_blank(),
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      axis.line = element_line(color = "black", linewidth = 0.35),
      axis.ticks = element_line(color = "black", linewidth = 0.35),
      plot.margin = margin(8, 8, 8, 8, "pt"),
      legend.title = element_text(face = "bold", size = 13),
      legend.text = element_text(size = 12)
    ) +

    labs(
      title = score_name,
      x = NULL,
      y = "Module Score"
    )

  return(p)
}

genesets_go <- read.gmt(GO_BP_GMT_FILE)
genesets_kegg <- read.gmt(KEGG_GMT_FILE)

geneset_chronic <- get_geneset_list(
  genesets_go,
  "GOBP_CHRONIC_INFLAMMATORY_RESPONSE",
  "Chronic inflammatory response"
)

geneset_cytokine <- get_geneset_list(
  genesets_kegg,
  "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION",
  "Cytokine cytokine receptor interaction"
)

p_chronic <- plot_inflammatory_response(
  scRNA,
  geneset_chronic,
  "Chronic inflammatory response"
)

p_cytokine <- plot_inflammatory_response(
  scRNA,
  geneset_cytokine,
  "Cytokine cytokine receptor interaction"
)
ggsave(file.path(FIGURE_DIR, "chronicinflammation_module.pdf"),plot = p_chronic,width = 8, height = 4.7)
ggsave(file.path(FIGURE_DIR, "cytokinecytokinereceptorinteraction_module.pdf"),plot = p_cytokine, width = 8, height = 4.7)
