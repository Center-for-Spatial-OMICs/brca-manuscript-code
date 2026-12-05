# Figure 5 panel b: linked 100% stacked bars, GLP1R- vs GLP1R+ composition
# (mean of per-sample proportions), cell types and niches side by side.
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

FIG05_A_BAR_WIDTH <- 0.5
FIG05_A_LABEL_MIN <- 0.04

# Mean per-sample share of each category within GLP1R- and GLP1R+ cells;
# categories absent from a sample count as 0.
fig05_a_mean_composition <- function(path, levels) {
  dt <- fread(path)
  dt[, stratum := ifelse(stratum == "GLP1R+", "pos", "neg")]
  units <- unique(dt[, .(Patient_Sample_Unified, stratum)])
  grid <- units[, .(category = levels), by = .(Patient_Sample_Unified, stratum)]
  full <- merge(
    grid, dt[, .(Patient_Sample_Unified, stratum, category, proportion)],
    by = c("Patient_Sample_Unified", "stratum", "category"), all.x = TRUE
  )
  full[is.na(proportion), proportion := 0]
  out <- full[, .(share = mean(proportion), n_units = uniqueN(Patient_Sample_Unified)),
    by = .(stratum, category)
  ]
  out[, share := share / sum(share), by = stratum]
  out[, category := factor(category, levels = levels)]
  out[order(stratum, category)]
}

.fig05_a_stack_coords <- function(comp) {
  comp <- copy(comp)
  # First level sits at the bottom of the stack.
  comp <- comp[order(stratum, category)]
  comp[, ymin := cumsum(shift(share, fill = 0)), by = stratum]
  comp[, ymax := ymin + share]
  comp[, x := ifelse(stratum == "neg", 1, 2)]
  comp
}

.fig05_a_ribbons <- function(st) {
  w <- FIG05_A_BAR_WIDTH / 2
  neg <- st[stratum == "neg"]
  pos <- st[stratum == "pos"]
  m <- merge(neg, pos, by = "category", suffixes = c("_n", "_p"))
  rbindlist(lapply(seq_len(nrow(m)), function(i) {
    r <- m[i]
    data.table(
      category = r$category,
      x = c(1 + w, 2 - w, 2 - w, 1 + w),
      y = c(r$ymin_n, r$ymin_p, r$ymax_p, r$ymax_n)
    )
  }))
}

.fig05_a_linked_plot <- function(comp, colors, title, base_size) {
  st <- .fig05_a_stack_coords(comp)
  rib <- .fig05_a_ribbons(st)
  w <- FIG05_A_BAR_WIDTH / 2
  lab <- st[share >= FIG05_A_LABEL_MIN]
  lab[, txt := sprintf("%.0f%%", 100 * share)]
  rgb <- grDevices::col2rgb(colors[as.character(lab$category)])
  lab[, txt_col := ifelse(colSums(rgb * c(0.299, 0.587, 0.114)) < 110, "white", "black")]
  ggplot() +
    geom_polygon(
      data = rib, aes(x = .data$x, y = .data$y, group = .data$category, fill = .data$category),
      alpha = 0.35, colour = NA
    ) +
    geom_rect(
      data = st,
      aes(xmin = .data$x - w, xmax = .data$x + w, ymin = .data$ymin, ymax = .data$ymax,
          fill = .data$category),
      colour = "white", linewidth = 0.15
    ) +
    geom_text(
      data = lab,
      aes(x = .data$x, y = (.data$ymin + .data$ymax) / 2, label = .data$txt, colour = .data$txt_col),
      size = 5 / .pt
    ) +
    scale_colour_identity() +
    scale_fill_manual(values = colors, guide = "none") +
    scale_x_continuous(
      breaks = c(1, 2), labels = c(FIG05_NEG_LABEL, FIG05_POS_LABEL),
      expand = expansion(add = 0.08)
    ) +
    scale_y_continuous(
      breaks = seq(0, 1, 0.25), labels = scales::percent_format(accuracy = 1),
      expand = expansion(mult = c(0, 0.01))
    ) +
    labs(title = title, x = NULL, y = NULL) +
    theme_nature_composite(base_size) +
    theme(
      plot.title = element_text(size = base_size, face = "bold", hjust = 0.5),
      axis.line.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.x = element_text(size = base_size, face = "bold"),
      plot.margin = margin(1, 2, 1, 1, unit = "pt")
    )
}

build_panel_b_linked_stack <- function(base_size = 6) {
  ct_path <- file.path(FIG05_GLP1R_RESULTS, "panel_F/tables/composition_celltype.csv")
  niche_path <- file.path(FIG05_GLP1R_RESULTS, "panel_F/tables/composition_niche.csv")
  niche_levels <- unname(CN_LABEL_BY_ID[FIG05_NICHE_ID_ORDER])
  comp_ct <- fig05_a_mean_composition(ct_path, FIG05_CELLTYPE_ORDER)
  comp_niche <- fig05_a_mean_composition(niche_path, niche_levels)

  niche_cols <- setNames(unname(NICHE_COLORS[FIG05_NICHE_ID_ORDER]), niche_levels)
  p_ct <- .fig05_a_linked_plot(
    comp_ct, CELLTYPE_COLORS[FIG05_CELLTYPE_ORDER], "Cell types", base_size
  ) + labs(y = "Mean share of cells per sample")
  p_niche <- .fig05_a_linked_plot(
    comp_niche, niche_cols, "Niches", base_size
  ) + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank())

  p <- patchwork::wrap_plots(p_ct, p_niche, nrow = 1)
  attr(p, "tables") <- list(celltype = comp_ct, niche = comp_niche)
  p
}
