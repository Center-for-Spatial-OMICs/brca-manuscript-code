# Assemble Figure 3 (cohort and tissue overview) as one Nature-style page, 183 mm wide.
# Output: composite figure.{pdf,png} + QUERY.txt at the figure root, and one folder per panel
# (panel_A ... panel_E) with figure.{pdf,png} at composite cell size and tables/.
#   panel_B, panel_C: BioRender schematics; drop the export in as panel_<X>/biorender_export.png.
#   panel_D: full spatial-zoom output of spatial_zoom_run.R (own legend); the composite embeds its top part.
suppressPackageStartupMessages({
  library(patchwork)
  library(ggplot2)
  library(data.table)
})
FIG03_SCRIPT_DIR <- file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3")
source(file.path(FIG03_SCRIPT_DIR, "paper_v3_config.R"))
source(file.path(FIG03_SCRIPT_DIR, "shared/paper_v3_plot_helpers.R"))
source(file.path(FIG03_SCRIPT_DIR, "fig_prepost_combined/shared/nature_composite_theme.R"))
source(file.path(FIG03_SCRIPT_DIR, "fig_03/build_panel_a_sankey_unified.R"))
source(file.path(FIG03_SCRIPT_DIR, "fig_03/build_panel_e_celltype_bars.R"))

if (!exists("PAPER_V4_FIGURES_ROOT")) {
  PAPER_V4_FIGURES_ROOT <- file.path(ROUND_6_ROOT, "results/figures/paper_v4")
}
FIG03_OUTPUT_ROOT <- Sys.getenv("FIG03_OUTPUT_ROOT", unset = file.path(PAPER_V4_FIGURES_ROOT, "fig_03"))

FIG03_WIDTH_IN <- 7.2
FIG03_ROW_HEIGHTS_IN <- c(a = 3.0, bc = 2.4, de = 3.6)
FIG03_HALF_WIDTH_IN <- FIG03_WIDTH_IN / 2
# panel_D/figure.png carries its own cell-type legend, clipped at the image edges; the composite keeps the
# spatial plot only (top fraction of the image) and relies on the panel e legend (same Inst_Celltype colours).
FIG03_PANEL_D_KEEP_TOP <- 0.73

.fig03_raster <- function(png_path, keep_top = 1) {
  img <- png::readPNG(png_path)
  img <- img[seq_len(floor(nrow(img) * keep_top)), , , drop = FALSE]
  ggplot() +
    annotation_raster(img, xmin = 0, xmax = 1, ymin = 0, ymax = 1) +
    coord_fixed(ratio = nrow(img) / ncol(img), expand = FALSE) +
    theme_void()
}

FIG03_EXTERNAL_EXPORT <- "biorender_export.png"

.fig03_external <- function(ext_dir, letter) {
  png_path <- file.path(ext_dir, FIG03_EXTERNAL_EXPORT)
  if (file.exists(png_path)) {
    return(list(plot = .fig03_raster(png_path), source = png_path))
  }
  p <- ggplot() +
    annotate("rect", xmin = 0.03, xmax = 0.97, ymin = 0.05, ymax = 0.95, fill = "#f4f4f4",
             color = "#9a9a9a", linetype = "dashed", linewidth = 0.4) +
    annotate("text", x = 0.5, y = 0.5, size = 7 / .pt, color = "#555555",
             label = paste0("Panel ", letter, ": BioRender schematic\n(place ", FIG03_EXTERNAL_EXPORT, " in ",
                            basename(ext_dir), "/)")) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void()
  list(plot = p, source = paste0("placeholder (no ", png_path, ")"))
}

assemble_figure_03 <- function(out_dir = FIG03_OUTPUT_ROOT) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  h <- FIG03_ROW_HEIGHTS_IN
  w2 <- FIG03_HALF_WIDTH_IN

  message("Panel a: sankey (Patient_Sample_Unified) ...")
  units <- sankey_unified_metadata()
  pa <- build_panel_a_sankey_unified(units, fig_w = FIG03_WIDTH_IN, fig_h = h[["a"]], ref_fontsize = 7,
                                     fontsize_grid = seq(6, 4.5, by = -0.25), base_size = 6,
                                     axis_title_pt = 7, x_expand = 0.5)
  fit_a <- attr(pa, "sankey_fit")

  message("Panels b, c: external schematics ...")
  pb <- .fig03_external(file.path(out_dir, "panel_B"), "b")
  pc <- .fig03_external(file.path(out_dir, "panel_C"), "c")

  message("Panel d: spatial zoom raster ...")
  d_png <- file.path(out_dir, "panel_D", "figure.png")
  if (!file.exists(d_png)) stop("Missing ", d_png)
  pd <- .fig03_raster(d_png, keep_top = FIG03_PANEL_D_KEEP_TOP)

  message("Panel e: cell-type bars ...")
  e_csv <- file.path(out_dir, "panel_E", "tables", "proportion_by_exposure.csv")
  pe <- build_panel_e_from_table(e_csv, base_size = NATURE_COMPOSITE_BASE_SIZE, legend_key_pt = 6)

  panels <- list(a = pa, b = pb$plot, c = pc$plot, d = pd, e = pe)
  sizes <- list(a = c(FIG03_WIDTH_IN, h[["a"]]), b = c(w2, h[["bc"]]), c = c(w2, h[["bc"]]),
                d = c(w2, h[["de"]]), e = c(w2, h[["de"]]))
  # Panel folders: a, b, c, e as drawn here; panel_D keeps the spatial-zoom figure and tables it was staged with.
  tables <- list(a = list("table_from_plot.csv" = sankey_unified_table(units)), b = list(), c = list(), e = list())
  for (k in names(tables)) {
    paper_write_panel(out_dir, k, panels[[k]], sizes[[k]][1], sizes[[k]][2], tables = tables[[k]])
  }

  tagged <- lapply(names(panels), function(k) {
    wrap_elements(full = panels[[k]]) + labs(tag = k) + patchwork_tag_theme()
  })
  names(tagged) <- names(panels)
  combined <- wrap_plots(
    tagged$a,
    wrap_plots(tagged$b, tagged$c, nrow = 1),
    wrap_plots(tagged$d, tagged$e, nrow = 1),
    ncol = 1, heights = unname(h)
  )
  fig_h <- sum(h)
  paper_v3_save_patchwork(combined, out_dir, width = FIG03_WIDTH_IN, height = fig_h, bg = "white")

  paper_v3_write_query(out_dir, c(
    "Composite: fig_03 (paper_v4) cohort and tissue overview",
    "Panels: a, b, c, d, e",
    paste0("Panel a: sankey, one flow per Patient_Sample_Unified (", fit_a$n_flows, " flows from ", fit_a$n_cores,
           " cores); stratum labels ", fit_a$label_fontsize, " pt"),
    paste0("Panel b: ", pb$source),
    paste0("Panel c: ", pc$source),
    paste0("Panel d: raster of ", d_png, " (top ", FIG03_PANEL_D_KEEP_TOP * 100, "%, own legend cropped)"),
    paste0("Panel e: rebuilt from ", e_csv),
    "Panel folders: panel_A ... panel_E (figure.pdf, figure.png at composite cell size; tables/)",
    paste0("Size: ", FIG03_WIDTH_IN, " x ", fig_h, " in"),
    paste0("Generated: ", format(Sys.time(), tz = "UTC", usetz = TRUE))
  ))
  message("Wrote ", paper_display_path(out_dir))
  invisible(list(plot = combined, out_dir = out_dir))
}
