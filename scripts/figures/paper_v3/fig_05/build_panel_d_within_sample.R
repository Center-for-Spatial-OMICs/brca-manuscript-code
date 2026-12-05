# Figure 5 panel d: within-sample GLP1R+ % in malignant/epithelial vs stromal/myeloid
# all cells; one line per sample, paired Wilcoxon (reported in tables, not on the plot).
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
FIG05_SCRIPT_ROOT <- file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3")
source(file.path(FIG05_SCRIPT_ROOT, "paper_v3_config.R"))
source(file.path(FIG05_SCRIPT_ROOT, "fig_prepost_combined/shared/nature_composite_theme.R"))
source(file.path(FIG05_SCRIPT_ROOT, "fig_05/fig05_common.R"))

FIG05_D_CATEGORIES <- c("All cells", "Malignancy")
FIG05_D_REFERENCE <- "Malignancy"

fig05_d_unit_values <- function() {
  m <- fread(file.path(FIG05_GLP1R_RESULTS, "tables/unit_level_metrics.csv"))
  ct <- m[dimension == "cell_type" & kept == TRUE & category %in% FIG05_D_CATEGORIES,
    .(Patient_Sample_Unified, Pre_post, expo, category, pct = 100 * frac_pos_cat)
  ]
  overall <- unique(m[, .(Patient_Sample_Unified, Pre_post, expo, pct = 100 * frac_pos)])
  overall[, category := "All cells"]
  dt <- rbind(ct, overall, use.names = TRUE)
  dt[, category := factor(category, levels = FIG05_D_CATEGORIES)]
  dt[, group := fig05_group_label(Pre_post, expo)]
  dt[, expo := factor(expo, levels = names(FIG05_EXPO_COLORS))]
  dt[, Pre_post := factor(Pre_post, levels = c("Pre", "Post"))]
  dt
}

fig05_d_paired_stats <- function(dt) {
  ref <- dt[category == FIG05_D_REFERENCE, .(Patient_Sample_Unified, ref = pct)]
  others <- setdiff(FIG05_D_CATEGORIES, FIG05_D_REFERENCE)
  rbindlist(lapply(others, function(cat) {
    w <- merge(ref, dt[category == cat, .(Patient_Sample_Unified, val = pct)], by = "Patient_Sample_Unified")
    p <- suppressWarnings(stats::wilcox.test(w$ref, w$val, paired = TRUE, exact = FALSE)$p.value)
    data.table(
      category = cat, n_units = nrow(w), n_ref_higher = sum(w$ref > w$val),
      median_diff_pp = median(w$ref - w$val), p = p
    )
  }))[, q_BH := p.adjust(p, method = "BH")][]
}

build_panel_d_within_sample <- function(base_size = 6) {
  dt <- fig05_d_unit_values()
  st <- fig05_d_paired_stats(dt)
  x_lab <- setNames(fig05_short_celltype(FIG05_D_CATEGORIES), FIG05_D_CATEGORIES)

  p <- ggplot(dt, aes(x = .data$category, y = .data$pct)) +
    geom_line(
      aes(group = .data$Patient_Sample_Unified, colour = .data$expo),
      linewidth = 0.25, alpha = 0.45
    ) +
    geom_boxplot(
      outlier.shape = NA, width = 0.45, linewidth = 0.3, fill = NA, colour = "grey20"
    ) +
    geom_point(
      aes(fill = .data$expo, shape = .data$Pre_post),
      size = 1.1, stroke = 0.2, colour = "black"
    ) +
    scale_colour_manual(values = FIG05_EXPO_COLORS, guide = "none") +
    scale_fill_manual(
      values = FIG05_EXPO_COLORS, name = NULL,
      guide = guide_legend(override.aes = list(shape = 21, size = 1.6))
    ) +
    scale_shape_manual(values = c(Pre = 21, Post = 24), name = NULL) +
    scale_x_discrete(labels = x_lab) +
    scale_y_continuous(
      labels = function(x) paste0(x, "%"),
      limits = c(0, NA), expand = expansion(mult = c(0, 0.04))
    ) +
    labs(x = NULL, y = paste0(FIG05_POS_LABEL, " cells (% of group)")) +
    theme_nature_composite(base_size) +
    theme(
      legend.position = "bottom",
      legend.box = "vertical",
      legend.text = element_text(size = 5),
      legend.key.size = grid::unit(0.22, "cm"),
      legend.spacing.y = grid::unit(1, "pt"),
      legend.margin = margin(0, 0, 0, 0),
      axis.text.x = element_text(size = base_size - 0.5, lineheight = 0.9),
      plot.margin = margin(2, 2, 1, 2, unit = "pt")
    )
  attr(p, "stats") <- st
  p
}
