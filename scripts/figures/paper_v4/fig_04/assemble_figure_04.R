# Assemble Figure 4 (paper_v4), 183 mm wide:
#   a  niche proportions per core, Pre over Post       b  spatial exemplars with core overview, Pre | Post
#   c  niche composition + niche-pair interfaces        d  DE top-gene lollipops + diverging Hallmark enrichment
# Panels are drawn by the paper_v3 fig_prepost_combined builders (sourced unchanged, "v2_with_C" layout). This
# assembler writes the composite figure.{pdf,png} + QUERY.txt at the fig_04 root and panel_A ... panel_D
# (figure.{pdf,png}, tables/). All inputs are cached upstream results; nothing is recomputed.
PAPER_V4_SCRIPT_ROOT <- Sys.getenv(
  "PAPER_V4_SCRIPT_ROOT",
  unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v4")
)
source(file.path(PAPER_V4_SCRIPT_ROOT, "fig_04/fig04_common.R"))

FIG04_AB_WIDTHS_IN <- c(a = 2.3, b = 4.9)
FIG04_HEIGHTS_IN <- c(ab = 2.9, c = 2.1, d = DE_PANEL_HEIGHT_IN())
FIG04_LOLLIPOP_N <- 8L

#' Genes drawn in the lollipops: same selection as build_panel_d_deg_prepost() (top |log2FC| among each top-30 list).
.fig04_lollipop_table <- function(de) {
  rbindlist(lapply(de, function(x) {
    sel <- deg_lollipop_select(
      deg = x$deg,
      genes_exposed = x$genes[["Exposed"]],
      genes_not_exposed = x$genes[["Not-Exposed"]],
      n_per_side = FIG04_LOLLIPOP_N,
      p_cutoff = PREPOST_DE_P_CUTOFF
    )
    data.table(
      contrast = x$slug, cell_type = x$ct, timepoint = x$tp, higher_in = sel$direction, gene = sel$feature,
      logFC = sel$logFC, padj = sel$padj, neglog10_padj_capped = sel$neglog10_padj,
      pct_expressing_up_group = sel$pct_up, pct_exposed = sel$pct_in, pct_not_exposed = sel$pct_out
    )
  }))
}

assemble_figure_04 <- function(out_dir = FIG04_OUTPUT_ROOT) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  message("Panel a: niche proportions ...")
  niche <- prepost_niche_inputs()
  pa <- build_panel_a_prepost()
  message("Panel b: spatial exemplars ...")
  pb <- .panel_b_from_plots(prepost_spatial_plots())
  message("Panel c: niche composition / interfaces ...")
  pc <- build_panel_c_prepost()
  message("Panel d: DE lollipops + Enrichr ...")
  de <- prepost_de_inputs()
  pd <- build_panel_d_deg_prepost()

  w <- FIG04_WIDTH_IN
  h <- FIG04_HEIGHTS_IN
  w_ab <- FIG04_AB_WIDTHS_IN
  panels <- list(a = pa, b = pb, c = pc, d = pd)
  sizes <- list(a = c(w_ab[["a"]], h[["ab"]]), b = c(w_ab[["b"]], h[["ab"]]), c = c(w, h[["c"]]), d = c(w, h[["d"]]))
  tables <- list(
    a = prepost_niche_tables(niche),
    b = list("fov_selection.csv" = prepost_fov_table()),
    c = prepost_interface_tables(),
    d = c(list("lollipop_genes.csv" = .fig04_lollipop_table(de)), prepost_de_tables(de))
  )
  for (k in names(panels)) {
    message("Writing panel_", toupper(k), " ...")
    paper_write_panel(out_dir, k, panels[[k]], sizes[[k]][1L], sizes[[k]][2L], tables = tables[[k]])
  }

  tagged <- lapply(names(panels), function(k) prepost_tag_panel(panels[[k]], k))
  row_ab <- patchwork::wrap_plots(tagged[[1L]], tagged[[2L]], nrow = 1, widths = unname(w_ab))
  combined <- patchwork::wrap_plots(list(row_ab, tagged[[3L]], tagged[[4L]]), ncol = 1, heights = unname(h))
  message("Writing composite ...")
  paper_v3_save_patchwork(combined, out_dir, width = w, height = sum(h), bg = "white")

  paper_v3_write_query(
    out_dir,
    c(
      "Composite: fig_04 (paper_v4): niches, spatial exemplars, niche interfaces, DE lollipops + Enrichr; Pre and Post",
      "Panels: a, b, c, d (paper_v3 fig_prepost_combined builders, v2_with_C layout)",
      paste0("Panel a: ", PREPOST_NICHE_STATS_DIR, "/{pre,post}/combined_niche_stats_plot_input.rds; ",
             "niche proportion per core, brackets = BH-adjusted p < 0.05"),
      paste0("Panel b: spatial plot cache ", panel_b_cache_path(), " (FOVs: panel_B/tables/fov_selection.csv)"),
      paste0("Panel c: ", file.path(ROUND_6_ROOT, "results/figures/cn_interface_niche"),
             "/{pre,post}/reproduce_plot/cn_interface_niche_plot_input.rds (CN_interface_s1 composition, ",
             "CN_interface_s2 niche pairs)"),
      paste0("Panel d: ", PREPOST_DE_DIR, "/<CellType>_<Timepoint>_expo_vs_not (full DEG tables) and ",
             PREPOST_DE_EXPORT_DIR, " (top-30 gene lists, Enrichr MSigDB Hallmark 2020 display terms)"),
      paste0("Panel d lollipops: up to ", FIG04_LOLLIPOP_N, " genes per side with padj < ", PREPOST_DE_P_CUTOFF,
             " (largest |log2FC| within each top-30 list); dot size = % cells expressing in the up-regulated ",
             "group; fill = -log10 padj capped at 300"),
      paste0("Panel folders: panel_", toupper(names(tables)), " (figure.pdf, figure.png; tables/: ",
             vapply(tables, function(t) paste(names(t), collapse = ", "), character(1)), ")"),
      paste0("Size: ", w, " x ", round(sum(h), 2), " in (row a|b ", h[["ab"]], ", c ", h[["c"]], ", d ", h[["d"]], " in)"),
      paste0("Generated: ", format(Sys.time(), tz = "UTC", usetz = TRUE))
    )
  )
  message("Wrote ", paper_display_path(out_dir))
  invisible(list(plot = combined, out_dir = out_dir))
}
