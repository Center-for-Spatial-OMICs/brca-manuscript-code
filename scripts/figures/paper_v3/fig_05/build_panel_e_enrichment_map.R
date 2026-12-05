# Figure 5 panel e: cohort forest of per-sample log2 GLP1R+ enrichment (cell type, niche)
# next to a Pre/Post x exposure heatmap that shares the same rows.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
FIG05_SCRIPT_ROOT <- file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3")
source(file.path(FIG05_SCRIPT_ROOT, "paper_v3_config.R"))
source(file.path(ROUND_6_ROOT, "scripts/utils/spatial_vis_helpers.R"))
source(file.path(FIG05_SCRIPT_ROOT, "fig_prepost_combined/shared/nature_composite_theme.R"))
source(file.path(FIG05_SCRIPT_ROOT, "fig_05/fig05_common.R"))

FIG05_E_DIR_COLORS <- c(
  enriched = GLP1R_GOLD_COLOR, depleted = "#4D6A8A", ns = "grey70"
)
FIG05_E_DIM_LABELS <- c(cell_type = "Cell types", niche = "Niches")
FIG05_E_FILL_LIM <- 1.2

.fig05_e_row_levels <- function(g) {
  g <- copy(g)
  g[, lab := ifelse(dimension == "niche", fig05_short_niche(category), fig05_short_celltype(category))]
  g[order(dimension, median_log2_enrich)]
}

build_panel_e_enrichment_map <- function(base_size = 6) {
  g <- fread(file.path(FIG05_GLP1R_RESULTS, "panel_G/tables/association_stats.csv"))
  tiles <- fread(file.path(FIG05_GLP1R_RESULTS, "progression/fig2_celltype_niche/tables/tile_stats.csv"))

  g <- .fig05_e_row_levels(g)
  row_levels <- unique(g$lab)
  g[, lab := factor(lab, levels = row_levels)]
  g[, dim_lab := factor(FIG05_E_DIM_LABELS[dimension], levels = FIG05_E_DIM_LABELS)]
  g[, dir_sig := ifelse(q_BH >= 0.05, "ns", direction)]

  x_rng <- range(c(g$q25, g$q75))
  p_forest <- ggplot(g, aes(y = .data$lab)) +
    geom_vline(xintercept = 0, linetype = "22", linewidth = 0.25, colour = "grey50") +
    geom_errorbar(
      aes(xmin = .data$q25, xmax = .data$q75, colour = .data$dir_sig),
      width = 0, linewidth = 0.4, orientation = "y"
    ) +
    geom_point(
      aes(x = .data$median_log2_enrich, fill = .data$dir_sig),
      shape = 21, size = 1.6, stroke = 0.2, colour = "black"
    ) +
    facet_grid(dim_lab ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_colour_manual(values = FIG05_E_DIR_COLORS, guide = "none") +
    scale_fill_manual(values = FIG05_E_DIR_COLORS, guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0.03, 0.02))) +
    coord_cartesian(xlim = x_rng, clip = "off") +
    labs(
      title = "Whole cohort (27 samples)",
      x = paste0("log2 enrichment of ", FIG05_POS_LABEL, " cells"),
      y = NULL
    ) +
    theme_nature_composite(base_size) +
    theme(
      plot.title = element_text(size = base_size, face = "bold", hjust = 0.5),
      strip.placement = "outside",
      strip.background = element_blank(),
      strip.text.y.left = element_text(size = base_size, face = "bold", angle = 90),
      panel.spacing.y = grid::unit(4, "pt"),
      axis.text.y = element_text(size = base_size - 0.5),
      plot.margin = margin(2, 2, 1, 1, unit = "pt")
    )

  ht <- tiles[stratum %in% FIG05_GROUP_LEVELS]
  ht <- merge(ht, g[, .(dimension, category, lab, dim_lab)], by = c("dimension", "category"))
  n_by <- ht[, .(n = max(n_units)), by = stratum]
  ht[, col := factor(stratum, levels = FIG05_GROUP_LEVELS)]
  col_labels <- setNames(
    gsub("\n", " ", FIG05_GROUP_SHORT[FIG05_GROUP_LEVELS], fixed = TRUE),
    FIG05_GROUP_LEVELS
  )
  col_labels <- paste0(col_labels, "\n(n=", n_by[match(FIG05_GROUP_LEVELS, stratum), n], ")")
  ht[, tested := !is.na(q_BH)]
  ht[, fill_val := ifelse(tested, pmax(pmin(median_log2_enrich, FIG05_E_FILL_LIM), -FIG05_E_FILL_LIM), NA_real_)]
  ht[, star := ifelse(tested, fig05_stars(q_BH), "")]

  p_heat <- ggplot(ht, aes(x = .data$col, y = .data$lab)) +
    geom_tile(aes(fill = .data$fill_val), colour = "white", linewidth = 0.4) +
    geom_text(aes(label = .data$star), size = 6 / .pt, vjust = 0.75) +
    facet_grid(dim_lab ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient2(
      low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
      limits = c(-FIG05_E_FILL_LIM, FIG05_E_FILL_LIM), na.value = "grey85",
      name = "log2\nenrichment",
      guide = guide_colourbar(barheight = grid::unit(1.6, "cm"), barwidth = grid::unit(0.2, "cm"))
    ) +
    scale_x_discrete(labels = col_labels, expand = c(0, 0), position = "top") +
    scale_y_discrete(expand = c(0, 0)) +
    labs(title = "By timepoint and exposure", x = NULL, y = NULL) +
    theme_nature_composite(base_size) +
    theme(
      plot.title = element_text(size = base_size, face = "bold", hjust = 0.5),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.text.y = element_blank(),
      axis.text.x.top = element_text(size = base_size - 0.5, lineheight = 0.9),
      strip.text = element_blank(),
      strip.background = element_blank(),
      panel.spacing.y = grid::unit(4, "pt"),
      legend.position = "right",
      legend.title = element_text(size = 5.5),
      legend.text = element_text(size = 5),
      plot.margin = margin(2, 2, 1, 2, unit = "pt")
    )

  p <- patchwork::wrap_plots(p_forest, p_heat, nrow = 1, widths = c(1.35, 1))
  attr(p, "tables") <- list(cohort = g, groups = ht)
  p
}
