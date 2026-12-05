# CN interface Pre/Post: niche composition (CN_interface_s1, 100% stacked bars)
# next to niche-pair interactions (CN_interface_s2, heatmap); columns Pre/Post x GLP1 arm.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
PREPOST_SCRIPT_ROOT <- Sys.getenv(
  "PREPOST_SCRIPT_ROOT",
  unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3")
)
source(file.path(PREPOST_SCRIPT_ROOT, "fig_prepost_combined/shared/nature_composite_theme.R"))

.cn_pretty_niche <- function(x) {
  x <- sub("_env$", "", x)
  x <- sub("MacrophageFibroblast", "Macrophage/Fibroblast", x, fixed = TRUE)
  gsub("_", " ", x, fixed = TRUE)
}

.cn_heatmap_columns <- data.table(
  timepoint = c("Pre", "Pre", "Post", "Post"),
  arm = c("Not-Exposed", "Exposed", "Not-Exposed", "Exposed"),
  x = c(1, 2, 3, 4)
)

.cn_bar_columns <- data.table(
  timepoint = c("Pre", "Pre", "Post", "Post"),
  arm = c("Not-Exposed", "Exposed", "Not-Exposed", "Exposed"),
  x = c(1, 2, 3.4, 4.4)
)

.cn_dark_fill <- function(cols) {
  rgb <- grDevices::col2rgb(cols)
  (0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]) < 140
}

.cn_prepare_long <- function(table_pre, table_post, cn_label_by_id) {
  prep_one <- function(tab, timepoint) {
    dt <- as.data.table(tab)[metric %in% c("CN_interface_s1", "CN_interface_s2")]
    if (nrow(dt) == 0L) {
      stop("No CN_interface_s1/s2 rows for ", timepoint)
    }
    dt[, timepoint := timepoint]
    dt[, arm := fifelse(GLP1_expo == "GLP1-Exposed", "Exposed", "Not-Exposed")]
    dt
  }
  long <- rbind(prep_one(table_pre, "Pre"), prep_one(table_post, "Post"))
  long[, ids := strsplit(as.character(category_id), "_", fixed = TRUE)]
  long[, row_label := vapply(ids, function(v) {
    paste(.cn_pretty_niche(unname(cn_label_by_id[v])), collapse = " \u2194 ")
  }, character(1))]
  long
}

.cn_composition_bars <- function(dt, niche_colors, cn_label_by_id, base_size = 6.5) {
  dt <- merge(copy(dt), .cn_bar_columns, by = c("timepoint", "arm"))
  dt[, frac := proportion / sum(proportion), by = .(timepoint, arm)]
  ids <- names(niche_colors)
  labs_map <- setNames(.cn_pretty_niche(unname(cn_label_by_id[ids])), ids)
  dt[, niche := factor(labs_map[as.character(category_id)], levels = rev(labs_map))]
  setorder(dt, x, niche)
  dt[, ymax := cumsum(frac), by = x]
  dt[, ymin := ymax - frac]
  dt[, ymid := (ymin + ymax) / 2]
  fill_vals <- setNames(unname(niche_colors), labs_map[ids])
  dt[, txt_col := ifelse(.cn_dark_fill(fill_vals[as.character(niche)]), "white", "black")]
  dt[, txt := ifelse(frac >= 0.05, sprintf("%.0f%%", 100 * frac), "")]

  hdr_x <- .cn_bar_columns[, .(x = mean(x), xmin = min(x) - 0.45, xmax = max(x) + 0.45), by = timepoint]
  ggplot(dt) +
    geom_rect(
      aes(xmin = x - 0.42, xmax = x + 0.42, ymin = ymin, ymax = ymax, fill = niche),
      colour = "white", linewidth = 0.2
    ) +
    geom_text(aes(x = x, y = ymid, label = txt, colour = I(txt_col)), size = 5.5 / .pt) +
    annotate(
      "text", x = hdr_x$x, y = 1.07, label = hdr_x$timepoint,
      fontface = "bold", size = 7 / .pt, vjust = 0
    ) +
    annotate(
      "segment", x = hdr_x$xmin, xend = hdr_x$xmax, y = 1.04, yend = 1.04,
      linewidth = 0.3
    ) +
    scale_fill_manual(values = fill_vals, breaks = unname(labs_map[ids]), name = "Niche") +
    scale_x_continuous(
      breaks = .cn_bar_columns$x,
      labels = .cn_bar_columns$arm,
      expand = expansion(add = 0.05)
    ) +
    scale_y_continuous(
      labels = scales::percent_format(accuracy = 1),
      breaks = seq(0, 1, 0.25),
      expand = expansion(mult = c(0, 0))
    ) +
    coord_cartesian(ylim = c(0, 1), clip = "off") +
    labs(title = "Niche composition", x = NULL, y = "Cell fraction") +
    theme_nature_composite(base_size = base_size) +
    theme(
      axis.ticks.x = element_blank(),
      axis.line.x = element_blank(),
      axis.text.x = element_text(size = 6, angle = 30, hjust = 1),
      plot.title = element_text(face = "bold", hjust = 0, size = 7, margin = margin(b = 24)),
      legend.position = "right",
      legend.title = element_text(size = 6.5, face = "bold"),
      legend.text = element_text(size = 6),
      legend.key.size = grid::unit(0.25, "cm"),
      plot.margin = margin(2, 6, 2, 2)
    ) +
    guides(fill = guide_legend(ncol = 1, title.position = "top"))
}

.cn_pair_heatmap <- function(dt, niche_colors, fill_high = "#A50F15", base_size = 6.5) {
  dt <- merge(copy(dt), .cn_heatmap_columns, by = c("timepoint", "arm"))
  row_order <- dt[, .(m = mean(proportion)), by = .(row_label, category_id)][order(m)]
  dt[, y := match(row_label, row_order$row_label)]
  fill_max <- max(dt$proportion, na.rm = TRUE)
  dt[, txt := ifelse(
    proportion < 0.001,
    "<0.1%",
    sprintf(ifelse(proportion < 0.1, "%.1f%%", "%.0f%%"), 100 * proportion)
  )]
  dt[, txt_col := ifelse(proportion > 0.55 * fill_max, "white", "black")]

  sw <- rbindlist(lapply(seq_len(nrow(row_order)), function(i) {
    ids <- strsplit(row_order$category_id[i], "_", fixed = TRUE)[[1]]
    n <- length(ids)
    w <- 0.13
    x0 <- 0.47 - n * w
    data.table(
      y = i,
      xmin = x0 + (seq_len(n) - 1) * w,
      xmax = x0 + seq_len(n) * w - 0.02,
      fill = unname(niche_colors[ids])
    )
  }))

  n_rows <- nrow(row_order)
  ggplot(dt, aes(x = x, y = y)) +
    geom_tile(aes(fill = proportion), width = 1, height = 1) +
    geom_text(aes(label = txt, colour = I(txt_col)), size = 5.5 / .pt) +
    annotate(
      "segment", x = 2.5, xend = 2.5, y = 0.5, yend = n_rows + 0.5,
      colour = "white", linewidth = 1.2
    ) +
    annotate(
      "rect",
      xmin = sw$xmin, xmax = sw$xmax,
      ymin = sw$y - 0.32, ymax = sw$y + 0.32,
      fill = sw$fill, colour = "grey30", linewidth = 0.15
    ) +
    annotate(
      "text", x = c(1.5, 3.5), y = n_rows + 0.95,
      label = c("Pre", "Post"), fontface = "bold", size = 7 / .pt, vjust = 0
    ) +
    annotate(
      "segment", x = c(0.55, 2.6), xend = c(2.4, 4.45),
      y = n_rows + 0.75, yend = n_rows + 0.75, linewidth = 0.3
    ) +
    scale_fill_gradient(
      name = "Cell fraction",
      low = "#F7F7F7",
      high = fill_high,
      limits = c(0, fill_max),
      labels = scales::percent_format(accuracy = 1)
    ) +
    scale_x_continuous(
      breaks = .cn_heatmap_columns$x,
      labels = .cn_heatmap_columns$arm,
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      breaks = seq_len(n_rows),
      labels = row_order$row_label,
      expand = c(0, 0)
    ) +
    coord_cartesian(xlim = c(0.5, 4.5), ylim = c(0.5, n_rows + 0.5), clip = "off") +
    labs(title = "Niche-pair interactions", x = NULL, y = NULL) +
    theme_nature_composite(base_size = base_size) +
    theme(
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.text.y = element_text(size = 6, margin = margin(r = 14)),
      axis.text.x = element_text(size = 6, angle = 30, hjust = 1),
      plot.title = element_text(face = "bold", hjust = 0, size = 7, margin = margin(b = 16)),
      legend.position = "right",
      legend.title = element_text(size = 6.5, face = "bold"),
      legend.key.height = grid::unit(0.5, "cm"),
      legend.key.width = grid::unit(0.22, "cm")
    )
}

cn_interface_prepost_heatmap <- function(
  table_pre,
  table_post,
  cn_label_by_id,
  niche_colors
) {
  long <- .cn_prepare_long(table_pre, table_post, cn_label_by_id)
  p_comp <- .cn_composition_bars(
    long[metric == "CN_interface_s1"],
    niche_colors = niche_colors,
    cn_label_by_id = cn_label_by_id
  )
  p_pairs <- .cn_pair_heatmap(
    long[metric == "CN_interface_s2"],
    niche_colors = niche_colors
  )
  patchwork::wrap_plots(p_comp, p_pairs, nrow = 1, widths = c(1, 1.5))
}
