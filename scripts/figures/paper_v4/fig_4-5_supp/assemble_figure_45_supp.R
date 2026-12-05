# Assemble Supplementary Figure 4-5 (paper_v4), 183 mm wide:
#   a  SPACEc niche-number elbow (k = 20 neighbours, n = 5 chosen)
#   b  cell-type composition of each niche, Exposed / Not-Exposed x Pre / Post
#   c-f  CN interface maps: Exposed Pre, Not-Exposed Pre, Exposed Post, Not-Exposed Post, with one shared key
# Writes the composite figure.{pdf,png} + QUERY.txt at the fig_4-5_supp root and panel_A ... panel_F
# (figure.{pdf,png}, tables/; panels c-f also keep render/map.png). Inputs are cached upstream results.
PAPER_V4_SCRIPT_ROOT <- Sys.getenv(
  "PAPER_V4_SCRIPT_ROOT",
  unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v4")
)
source(file.path(PAPER_V4_SCRIPT_ROOT, "fig_4-5_supp/fig45s_common.R"))

FIG45S_AB_WIDTHS_IN <- c(a = 2.2, b = 5.0)
FIG45S_MAP_CELL_H_IN <- 2.15
FIG45S_HEIGHTS_IN <- c(ab = 3.0, cd = FIG45S_MAP_CELL_H_IN, ef = FIG45S_MAP_CELL_H_IN, key = 0.3)

assemble_figure_45_supp <- function(out_dir = FIG45S_OUTPUT_ROOT) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  message("Panel a: elbow ...")
  elbow <- fig45s_elbow_table()
  pa <- build_fig45s_panel_a(elbow)
  message("Panel b: niche composition ...")
  comp <- fig45s_composition_table()
  pb <- build_fig45s_panel_b(comp)
  message("Panels c-f: rendering interface maps ...")
  fig45s_render_maps(out_dir)
  maps <- stats::setNames(lapply(FIG45S_MAPS$letter, build_fig45s_map_panel, out_dir = out_dir), FIG45S_MAPS$letter)
  key <- build_fig45s_map_legend()

  w <- FIG45S_WIDTH_IN
  h <- FIG45S_HEIGHTS_IN
  w_ab <- FIG45S_AB_WIDTHS_IN
  w_map <- w / 2
  panels <- c(list(a = pa, b = pb), maps)
  sizes <- c(
    list(a = c(w_ab[["a"]], h[["ab"]]), b = c(w_ab[["b"]], h[["ab"]])),
    stats::setNames(lapply(FIG45S_MAPS$letter, function(k) c(w_map, FIG45S_MAP_CELL_H_IN)), FIG45S_MAPS$letter)
  )
  tables <- c(
    list(a = list("elbow_scores.csv" = elbow), b = list("niche_celltype_composition.csv" = comp)),
    stats::setNames(lapply(FIG45S_MAPS$letter, fig45s_map_tables, out_dir = out_dir), FIG45S_MAPS$letter)
  )
  for (k in names(panels)) {
    message("Writing panel_", toupper(k), " ...")
    paper_write_panel(out_dir, k, panels[[k]], sizes[[k]][1L], sizes[[k]][2L], tables = tables[[k]])
  }
  unlink(unlist(lapply(FIG45S_MAPS$letter, fig45s_map_tables, out_dir = out_dir)))
  key_stem <- file.path(out_dir, "panel_C", "key_c-f")
  ggsave(paste0(key_stem, ".pdf"), key, width = w, height = h[["key"]], device = grDevices::cairo_pdf, bg = "white")
  ggsave(paste0(key_stem, ".png"), key, width = w, height = h[["key"]], dpi = PAPER_V3_PNG_DPI, bg = "white")

  tagged <- stats::setNames(lapply(names(panels), function(k) fig45s_tag_panel(panels[[k]], k)), names(panels))
  row_ab <- patchwork::wrap_plots(tagged$a, tagged$b, nrow = 1, widths = unname(w_ab))
  row_cd <- patchwork::wrap_plots(tagged$c, tagged$d, nrow = 1)
  row_ef <- patchwork::wrap_plots(tagged$e, tagged$f, nrow = 1)
  combined <- patchwork::wrap_plots(list(row_ab, row_cd, row_ef, patchwork::wrap_elements(full = key)),
                                    ncol = 1, heights = unname(h))
  message("Writing composite ...")
  paper_v3_save_patchwork(combined, out_dir, width = w, height = sum(h), bg = "white")

  n_by_stratum <- unique(comp[, .(arm, timepoint, niche, n_cells_niche)])[, .(n = sum(n_cells_niche)), by = .(arm, timepoint)]
  paper_v3_write_query(
    out_dir,
    c(
      "Composite: fig_4-5_supp (paper_v4): niche number, niche cell-type composition, CN interface maps; Pre and Post",
      paste0("Panel a: ", FIG45S_ELBOW_CSV, "; SPACEc k-means distortion for n = 2-10 niches (k = 20 neighbours, ",
             "Inst_Celltype); n = ", FIG45S_ELBOW_CHOSEN_K, " chosen"),
      paste0("Panel b: ", FIG45S_COMPOSITION_CSV, "; good-quality cells pooled per arm x timepoint, GLP1R strata ",
             "pooled; niche = CN_k20_n5_label"),
      paste0("Panel b cells: ", paste0(n_by_stratum$arm, " ", n_by_stratum$timepoint, " ",
                                       trimws(format(n_by_stratum$n, big.mark = ",")), collapse = "; ")),
      paste0("Panels c-f: ", FIG45S_CN_DIR, "/{pre,post}/reproduce_plot/cn_interface_cmap_GLP1_{Exposed,Not_Exposed}.pkl ",
             "re-rendered by fig_4-5_supp/render_cn_interface_maps.py (cn_map_max3 unchanged; legends and title ",
             "removed; shared axis limits; ", FIG45S_MAP_RENDER_W_IN, " x ", FIG45S_MAP_RENDER_H_IN, " in render drawn ",
             FIG45S_MAP_DRAW_W_IN, " in wide)"),
      paste0("Panels c-f: up to 3-niche combinations, top 30 by pooled frequency; node area = frequency x ",
             FIG45S_MAP_NODE_SIZE_SCALE, " pt^2 at render size; size key ",
             paste0(100 * FIG45S_MAP_SIZE_KEY, "%", collapse = ", "), "; * = among the 20 most frequent combinations"),
      "Shared key for c-f: panel_C/key_c-f.{pdf,png}",
      paste0("Panel folders: panel_", toupper(names(tables)), " (figure.pdf, figure.png; tables/: ",
             vapply(tables, function(t) paste(names(t), collapse = ", "), character(1)), ")"),
      paste0("Size: ", w, " x ", round(sum(h), 2), " in (row a|b ", h[["ab"]], ", c|d ", h[["cd"]], ", e|f ",
             h[["ef"]], ", key ", h[["key"]], " in)"),
      paste0("Generated: ", format(Sys.time(), tz = "UTC", usetz = TRUE))
    )
  )
  message("Wrote ", paper_display_path(out_dir))
  invisible(list(plot = combined, out_dir = out_dir))
}
