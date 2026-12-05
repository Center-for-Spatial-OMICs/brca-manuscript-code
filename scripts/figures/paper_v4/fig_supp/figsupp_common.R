# Supplementary spatial maps (paper_v4/fig_supp): shared paths, loaders, tile layout, page builders and tables.
# Page 1: cell type per cell (good-quality cells); page 2: nCount_RNA per cell (all cells, QC view).
# One tile per Patient_Sample_Unified (27 units, 30 cores; two-core units drawn side by side in one tile).
# Drawn from the cell-metadata parquet with centroid coordinates; no Seurat objects are loaded.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scattermore)
})

PAPER_V3_FIG03_SUPP_COMMON <- file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/fig_03_supp/fig03_supp_common.R")
source(PAPER_V3_FIG03_SUPP_COMMON)

PAPER_V4_FIGURES_ROOT <- Sys.getenv(
  "PAPER_V4_FIGURES_ROOT",
  unset = file.path(ROUND_6_ROOT, "results/figures/paper_v4")
)
FIGSUPP_OUTPUT_ROOT <- Sys.getenv("FIG_SUPP_OUTPUT_ROOT", unset = file.path(PAPER_V4_FIGURES_ROOT, "fig_supp"))
FIGSUPP_BASE_PARQUET <- file.path(ROUND_6_ROOT, "results/current_cellmetadata/parts/cellmetadata__base.parquet")
FIGSUPP_QC_PARQUET <- file.path(ROUND_6_ROOT, "results/data_qc/cellmetadata_all_samples.parquet")

FIGSUPP_WIDTH_IN <- 7.2
FIGSUPP_NCOL <- 5L
FIGSUPP_TILE_H_IN <- 1.33
FIGSUPP_HEADER_H_IN <- 0.2
FIGSUPP_LEGEND_H_IN <- 0.7
FIGSUPP_TAG_H_IN <- 0.12
FIGSUPP_TITLE_H_IN <- 0.13
FIGSUPP_BASE_SIZE <- NATURE_COMPOSITE_BASE_SIZE
FIGSUPP_DPI <- PAPER_V3_PNG_DPI
FIGSUPP_CORE_GAP_FRAC <- 0.06
FIGSUPP_NCOUNT_PROBS <- c(0.01, 0.99)
FIGSUPP_SEED <- 1L

figsupp_tile_w_in <- function() FIGSUPP_WIDTH_IN / FIGSUPP_NCOL

# ---- inputs -------------------------------------------------------------------------------------------------------

#' Unit map with display labels and block (exposure x timepoint) in the Supplementary Fig. 3 order.
figsupp_unit_map <- function() {
  m <- supp_unit_map()
  m[, arm := ifelse(GLP1_expo == "GLP1-Exposed", "Exposed", "Not-Exposed")]
  m[, block := paste0(arm, ", ", Pre_post)]
  m[, block := factor(block, levels = unique(block))]
  m[, n_cores := .N, by = Patient_Sample_Unified]
  m[]
}

figsupp_attach_units <- function(dt, unit_map) {
  dt <- dt[Sample %in% unit_map$Sample]
  unit_map[, .(Sample, Patient_Sample_Unified, block, n_cores)][dt, on = "Sample"]
}

#' Good-quality cells with cell type and global centroids.
figsupp_load_celltype_cells <- function(unit_map) {
  dt <- as.data.table(arrow::read_parquet(
    FIGSUPP_BASE_PARQUET,
    col_select = c("Sample", "CenterX_global_px", "CenterY_global_px", "Inst_Celltype")
  ))
  setnames(dt, c("CenterX_global_px", "CenterY_global_px"), c("x", "y"))
  dt[, Inst_Celltype := factor(supp_relabel_celltype(as.character(Inst_Celltype)), levels = CELLTYPE_ORDER)]
  figsupp_attach_units(dt, unit_map)
}

#' All segmented cells (QC view) with nCount_RNA, QC flag and global centroids.
figsupp_load_ncount_cells <- function(unit_map) {
  dt <- as.data.table(arrow::read_parquet(
    FIGSUPP_QC_PARQUET,
    col_select = c("Samples", "CenterX_global_px", "CenterY_global_px", "nCount_RNA", "qc")
  ))
  dt[, Sample := sub("\\.qs$", "", sub("^Sobj_", "", as.character(Samples)))]
  dt[, Samples := NULL]
  setnames(dt, c("CenterX_global_px", "CenterY_global_px"), c("x", "y"))
  figsupp_attach_units(dt, unit_map)
}

# ---- tile layout --------------------------------------------------------------------------------------------------

#' Shift each core to its own origin; cores of the same unit are placed left to right with a small gap.
figsupp_layout_units <- function(dt) {
  ext <- dt[, .(xmin = min(x), xmax = max(x), ymin = min(y), ymax = max(y)), by = .(Patient_Sample_Unified, Sample)]
  setorder(ext, Patient_Sample_Unified, Sample)
  ext[, w := xmax - xmin]
  ext[, gap := FIGSUPP_CORE_GAP_FRAC * max(w), by = Patient_Sample_Unified]
  ext[, x_off := cumsum(shift(w + gap, fill = 0)), by = Patient_Sample_Unified]
  dt <- ext[, .(Sample, xmin, ymin, x_off)][dt, on = "Sample"]
  dt[, `:=`(px = x - xmin + x_off, py = y - ymin)]
  dt[, c("xmin", "ymin", "x_off") := NULL]
  dt[]
}

#' Panel box (in) shared by every tile; all tiles use the same aspect so the grid columns stay equal.
figsupp_panel_in <- function() {
  c(w = figsupp_tile_w_in() - 2 * 1 / 72, h = FIGSUPP_TILE_H_IN - FIGSUPP_TITLE_H_IN - 2 * 1 / 72)
}

#' Axis limits that fit the unit inside the panel box at 1:1, centred, with the other axis padded.
figsupp_tile_limits <- function(xr, yr, pin = figsupp_panel_in()) {
  units_per_in <- max(xr / pin[["w"]], yr / pin[["h"]])
  pad_x <- (pin[["w"]] * units_per_in - xr) / 2
  pad_y <- (pin[["h"]] * units_per_in - yr) / 2
  list(x = c(-pad_x, xr + pad_x), y = c(-pad_y, yr + pad_y), units_per_in = units_per_in)
}

#' Raster settings from the mean cell spacing in occupied tissue. Sub-pixel scattermore points are drawn
#' anti-aliased (washed out), so dense tissue is rasterised coarser with one opaque pixel per point instead.
figsupp_raster <- function(px, py, units_per_in, pin = figsupp_panel_in()) {
  n <- length(px)
  bin <- max(px, py) / 60
  occupied <- uniqueN(data.table(bx = px %/% bin, by = py %/% bin))
  spacing_px <- sqrt(occupied * bin^2 / n) / units_per_in * FIGSUPP_DPI
  f <- min(1, spacing_px / 0.8)
  s <- spacing_px / f
  list(
    pixels = pmax(round(FIGSUPP_DPI * f * pin), 16L),
    pointsize = if (s < 1.6) 0 else min(0.55 * s, 2.5)
  )
}

#' One tile: rasterised centroids of one unit, coloured by `colour_col`.
figsupp_tile <- function(d, colour_col, title, colour_scale, base_size = FIGSUPP_BASE_SIZE) {
  pin <- figsupp_panel_in()
  lim <- figsupp_tile_limits(max(d$px), max(d$py), pin)
  ras <- figsupp_raster(d$px, d$py, lim$units_per_in, pin)
  set.seed(FIGSUPP_SEED)
  d <- d[sample.int(nrow(d))]
  ggplot(d, aes(px, py, colour = .data[[colour_col]])) +
    geom_scattermore(pointsize = ras$pointsize, pixels = ras$pixels, interpolate = FALSE) +
    colour_scale +
    coord_cartesian(xlim = lim$x, ylim = lim$y, expand = FALSE) +
    labs(title = title) +
    theme_void(base_size = base_size) +
    theme(
      plot.title = element_text(size = base_size - 1, face = "bold", hjust = 0.5, margin = margin(0, 0, 1.5, 0)),
      legend.position = "none",
      aspect.ratio = pin[["h"]] / pin[["w"]],
      plot.margin = margin(1, 1, 1, 1),
      plot.background = element_rect(fill = "white", colour = NA)
    )
}

figsupp_tile_title <- function(unit, n_cores) {
  ifelse(n_cores > 1L, paste0(unit, " (", n_cores, " cores)"), unit)
}

# ---- page assembly ------------------------------------------------------------------------------------------------

figsupp_block_header <- function(label, base_size = FIGSUPP_BASE_SIZE) {
  ggplot() +
    annotate("text", x = 0, y = 0.5, label = label, hjust = 0, fontface = "bold", size = base_size / .pt) +
    annotate("segment", x = 0, xend = 1, y = 0.02, yend = 0.02, linewidth = 0.25, colour = "grey60") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void() +
    theme(plot.margin = margin(0, 2, 0, 2))
}

#' The legend of `p` as a grob (bottom guide box).
figsupp_legend_grob <- function(p) {
  tmp <- tempfile(fileext = ".png")
  grDevices::png(tmp, width = FIGSUPP_WIDTH_IN, height = 2, units = "in", res = FIGSUPP_DPI)
  on.exit({
    grDevices::dev.off()
    unlink(tmp)
  }, add = TRUE)
  g <- ggplotGrob(p)
  idx <- grep("^guide-box", g$layout$name)
  idx <- idx[!vapply(g$grobs[idx], inherits, logical(1), "zeroGrob")]
  g$grobs[[idx[[1L]]]]
}

#' Block rows needed for every block.
figsupp_block_rows <- function(unit_map) {
  n <- unique(unit_map[, .(block, Patient_Sample_Unified)])[, .N, by = block]
  stats::setNames(ceiling(n$N / FIGSUPP_NCOL), as.character(n$block))
}

figsupp_page_height_in <- function(unit_map) {
  rows <- figsupp_block_rows(unit_map)
  length(rows) * FIGSUPP_HEADER_H_IN + sum(rows) * FIGSUPP_TILE_H_IN + FIGSUPP_LEGEND_H_IN + FIGSUPP_TAG_H_IN
}

#' Page: block header + 5-column tile grid per exposure x timepoint block, shared legend at the bottom.
figsupp_build_page <- function(dt, unit_map, colour_col, colour_scale, legend_plot) {
  dt <- figsupp_layout_units(dt)
  units <- unique(unit_map[, .(Patient_Sample_Unified, block, n_cores)])
  setorder(units, Patient_Sample_Unified)
  by_unit <- split(dt, by = "Patient_Sample_Unified", keep.by = TRUE)
  rows <- figsupp_block_rows(unit_map)
  parts <- list()
  heights <- c()
  for (b in names(rows)) {
    u <- units[block == b]
    tiles <- lapply(seq_len(nrow(u)), function(i) {
      unit <- as.character(u$Patient_Sample_Unified[[i]])
      figsupp_tile(by_unit[[unit]], colour_col, figsupp_tile_title(unit, u$n_cores[[i]]), colour_scale)
    })
    n_pad <- rows[[b]] * FIGSUPP_NCOL - length(tiles)
    tiles <- c(tiles, replicate(n_pad, patchwork::plot_spacer(), simplify = FALSE))
    header <- figsupp_block_header(paste0(b, " (", nrow(u), " patient samples)"))
    parts <- c(parts, list(header, patchwork::wrap_plots(tiles, ncol = FIGSUPP_NCOL)))
    heights <- c(heights, FIGSUPP_HEADER_H_IN, rows[[b]] * FIGSUPP_TILE_H_IN)
  }
  parts <- c(parts, list(patchwork::wrap_elements(full = figsupp_legend_grob(legend_plot))))
  heights <- c(heights, FIGSUPP_LEGEND_H_IN)
  patchwork::wrap_plots(parts, ncol = 1, heights = heights)
}

# ---- page 1: cell type --------------------------------------------------------------------------------------------

figsupp_celltype_scale <- function() {
  scale_colour_manual(values = CELLTYPE_COLORS, limits = CELLTYPE_ORDER, drop = FALSE, name = "Cell type",
                      na.value = "grey85")
}

figsupp_celltype_legend_plot <- function(base_size = FIGSUPP_BASE_SIZE) {
  d <- data.frame(x = 0, y = 0, Inst_Celltype = factor(CELLTYPE_ORDER, levels = CELLTYPE_ORDER))
  ggplot(d, aes(x, y, colour = Inst_Celltype)) +
    geom_point(size = 2) +
    figsupp_celltype_scale() +
    guides(colour = guide_legend(nrow = 4, byrow = TRUE, title.position = "top", title.hjust = 0.5)) +
    theme_void(base_size = base_size) +
    theme(legend.position = "bottom",
          legend.title = element_text(size = base_size, face = "bold"),
          legend.text = element_text(size = base_size - 1),
          legend.key.size = unit(8, "pt"),
          legend.key.spacing.x = unit(6, "pt"),
          legend.spacing.y = unit(1, "pt"))
}

build_figsupp_celltype_page <- function(dt, unit_map) {
  figsupp_build_page(dt, unit_map, "Inst_Celltype", figsupp_celltype_scale(), figsupp_celltype_legend_plot())
}

figsupp_celltype_table <- function(dt, unit_map) {
  cores <- unit_map[, .(cores = paste(Sample, collapse = ";")), by = .(Patient_Sample_Unified, block, n_cores)]
  tab <- dt[, .(n_cells = .N), by = .(Patient_Sample_Unified, Inst_Celltype)]
  tab[, total_cells := sum(n_cells), by = Patient_Sample_Unified]
  tab[, cell_prop := n_cells / total_cells]
  tab <- cores[tab, on = "Patient_Sample_Unified"]
  setorder(tab, Patient_Sample_Unified, Inst_Celltype)
  tab[]
}

# ---- page 2: nCount_RNA -------------------------------------------------------------------------------------------

#' Shared colour limits: cohort 1st and 99th percentiles of nCount_RNA, on log10.
figsupp_ncount_limits <- function(dt) {
  q <- stats::quantile(dt$nCount_RNA, FIGSUPP_NCOUNT_PROBS, names = FALSE)
  q[1L] <- max(q[1L], 1)
  data.table(quantile = FIGSUPP_NCOUNT_PROBS, nCount_RNA = q, log10_nCount_RNA = log10(q))
}

figsupp_ncount_scale <- function(limits) {
  lim <- limits$log10_nCount_RNA
  brk <- c(1, 3, 10, 30, 100, 300, 1000, 3000, 10000)
  brk <- brk[log10(brk) >= lim[1L] & log10(brk) <= lim[2L]]
  scale_colour_viridis_c(limits = lim, oob = scales::squish, breaks = log10(brk), labels = format(brk, big.mark = ","),
                         name = "nCount_RNA (log scale)")
}

figsupp_ncount_legend_plot <- function(limits, base_size = FIGSUPP_BASE_SIZE) {
  d <- data.frame(x = 0, y = 0, v = limits$log10_nCount_RNA)
  ggplot(d, aes(x, y, colour = v)) +
    geom_point() +
    figsupp_ncount_scale(limits) +
    guides(colour = guide_colourbar(title.position = "top", title.hjust = 0.5,
                                    barwidth = unit(2.4, "in"), barheight = unit(6, "pt"))) +
    theme_void(base_size = base_size) +
    theme(legend.position = "bottom",
          legend.title = element_text(size = base_size, face = "bold"),
          legend.text = element_text(size = base_size - 1))
}

build_figsupp_ncount_page <- function(dt, unit_map, limits = figsupp_ncount_limits(dt)) {
  dt <- copy(dt)
  dt[, log10_nCount_RNA := log10(pmax(nCount_RNA, 1))]
  figsupp_build_page(dt, unit_map, "log10_nCount_RNA", figsupp_ncount_scale(limits), figsupp_ncount_legend_plot(limits))
}

figsupp_ncount_table <- function(dt, unit_map) {
  cores <- unit_map[, .(cores = paste(Sample, collapse = ";")), by = .(Patient_Sample_Unified, block, n_cores)]
  tab <- dt[, .(
    n_cells = .N,
    median_nCount_RNA = as.numeric(stats::median(nCount_RNA)),
    q01_nCount_RNA = stats::quantile(nCount_RNA, 0.01, names = FALSE),
    q99_nCount_RNA = stats::quantile(nCount_RNA, 0.99, names = FALSE),
    pct_low_quality = 100 * mean(qc == "Low quality")
  ), by = Patient_Sample_Unified]
  tab <- cores[tab, on = "Patient_Sample_Unified"]
  setorder(tab, Patient_Sample_Unified)
  tab[]
}

#' Tag a page for the composite (bold lower-case letter, top left).
figsupp_tag_page <- function(p, letter) {
  patchwork::wrap_elements(full = p) + labs(tag = letter) + patchwork_tag_theme() +
    theme(plot.margin = margin(FIGSUPP_TAG_H_IN * 72, 0, 0, 0))
}
