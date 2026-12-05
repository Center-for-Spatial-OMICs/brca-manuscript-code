# Assemble Figure 5 (paper_v4): GLP1R+ cells across the cohort, 183 mm wide, one page.
#   a  spatial exemplars (core overview, cell types, niches, niches in grey + GLP1R+), Pre | Post
#   b  GLP1R- vs GLP1R+ composition (linked stacked bars)     c  GLP1R+ % per sample by timepoint x exposure
#   d  GLP1R+ % in all cells vs malignant cells per sample    e  log2 enrichment: cohort forest + group heatmap
# Panels are drawn by the paper_v3 fig_05 builders (sourced unchanged). This assembler writes the composite
# figure.{pdf,png} + QUERY.txt at the fig_05 root and panel_A ... panel_E (figure.{pdf,png}, tables/).
# Inputs are the tables of scripts/GLP1R/glp1r_association_panels.R and glp1r_progression_panels.R and the FOV
# picks of spatial_zoom_query_pre_glp1r_malig_epi_exposure_pair.R; no statistics are recomputed here.
suppressPackageStartupMessages({
  library(patchwork)
  library(ggplot2)
  library(data.table)
})
FIG05_SCRIPT_ROOT <- Sys.getenv(
  "PREPOST_SCRIPT_ROOT",
  unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3")
)
source(file.path(FIG05_SCRIPT_ROOT, "paper_v3_config.R"))
source(file.path(FIG05_SCRIPT_ROOT, "shared/paper_v3_plot_helpers.R"))
source(file.path(FIG05_SCRIPT_ROOT, "fig_05/build_panel_b_linked_stack.R"))
source(file.path(FIG05_SCRIPT_ROOT, "fig_05/build_panel_a_glp1r_spatial.R"))
source(file.path(FIG05_SCRIPT_ROOT, "fig_05/build_panel_c_glp1r_rate.R"))
source(file.path(FIG05_SCRIPT_ROOT, "fig_05/build_panel_d_within_sample.R"))
source(file.path(FIG05_SCRIPT_ROOT, "fig_05/build_panel_e_enrichment_map.R"))

PAPER_V4_FIGURES_ROOT <- Sys.getenv(
  "PAPER_V4_FIGURES_ROOT",
  unset = file.path(ROUND_6_ROOT, "results/figures/paper_v4")
)
FIG05_OUTPUT_ROOT <- Sys.getenv("FIG05_OUTPUT_ROOT", unset = file.path(PAPER_V4_FIGURES_ROOT, "fig_05"))
FIG05_WIDTH_IN <- 7.2
FIG05_ROW_HEIGHTS_IN <- c(row1 = 2.95, row2 = 2.4, row3 = 3.3)
FIG05_ROW2_WIDTHS_IN <- c(linked = 2.5, rate = 2.9, within = 1.8)

# ---- spatial FOV plots (panel a) --------------------------------------------------------------------------------
# The drawn FOV plots are cached in the panel folder. Redefining fig05_panel_a_cache_path() replaces the paper_v3
# staging location used by the builder.
FIG05_SPATIAL_CACHE <- Sys.getenv(
  "FIG05_SPATIAL_CACHE",
  unset = file.path(FIG05_OUTPUT_ROOT, "panel_A", "cache", "panel_a_plots.qs")
)
fig05_panel_a_cache_path <- function() FIG05_SPATIAL_CACHE

# Column headers of panel a: same as the paper_v3 helper, but not clipped to the tile, so that the widest header
# ("Niches + GLP1R+") stays complete when the tiles are narrow.
.panel_b_header <- function(label, size = 7, face = "bold") {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = label, size = size / .pt, fontface = face) +
    scale_x_continuous(limits = c(0, 1)) +
    scale_y_continuous(limits = c(0, 1)) +
    coord_cartesian(clip = "off") +
    theme_void()
}

#' Named list of FOV plots (<Pre|Post>_<expo|notexpo>_<core|celltype|niche|gray|meta>, colors). Read from the
#' cache; redrawn from the per-core Seurat objects (slow, large memory) when it is missing or FORCE_SPATIAL=1.
fig05_spatial_plots <- function(force = identical(tolower(Sys.getenv("FORCE_SPATIAL", unset = "0")), "1")) {
  cache <- fig05_panel_a_cache_path()
  if (file.exists(cache) && !isTRUE(force)) {
    message("Spatial plots: cache ", paper_display_path(cache))
    return(qs::qread(cache))
  }
  message("Spatial plots: redrawing from Seurat objects (slow) ...")
  pl <- .fig05_a_load_plots()
  dir.create(dirname(cache), recursive = TRUE, showWarnings = FALSE)
  qs::qsave(pl, cache)
  message("Spatial plots: cached to ", paper_display_path(cache))
  pl
}

#' FOV selection behind panel a: one row per timepoint x arm (no file paths).
fig05_fov_table <- function() {
  map_path <- file.path(PAPER_V3_SAMPLE_UNIT_DIR, "patient_sample_unified_map.csv")
  map_dt <- unique(fread(map_path, select = c("Sample_ID_use", "Patient_Sample_Unified")))
  rbindlist(lapply(names(FIG05_SPATIAL_INPUTS), function(tp) {
    tab <- as.data.table(readRDS(FIG05_SPATIAL_INPUTS[[tp]])$table_from_plot)
    keep <- grep("^plot_stem", names(tab), value = TRUE, invert = TRUE)
    tab <- tab[, ..keep]
    tab[, arm := ifelse(grepl("_exposed$", group), "Exposed", "Not-Exposed")]
    tab[, Patient_Sample_Unified := map_dt$Patient_Sample_Unified[match(sample, map_dt$Sample_ID_use)]]
    cbind(timepoint = tp, tab)
  }), fill = TRUE)
}

#' GLP1R+ % per sample as plotted in panel c.
.fig05_c_values <- function() {
  uv <- fread(file.path(FIG05_GLP1R_RESULTS, "progression/fig1_overall/tables/unit_values.csv"))
  dt <- uv[stratum %in% FIG05_GROUP_LEVELS,
    .(group = stratum, Patient_Sample_Unified, Patient_ID, Pre_post, expo, n_cells = n_unit, n_glp1r_pos = pos_unit)
  ]
  dt[, glp1r_pos_pct := 100 * n_glp1r_pos / n_cells]
  dt[order(match(group, FIG05_GROUP_LEVELS), Patient_Sample_Unified)]
}

assemble_figure_05 <- function(out_dir = FIG05_OUTPUT_ROOT) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  message("Panel a: spatial exemplars ...")
  fov <- fig05_fov_table()
  p_spatial <- .fig05_a_from_plots(fig05_spatial_plots())
  message("Panel b: linked stacked bars ...")
  p_linked <- build_panel_b_linked_stack()
  message("Panel c: GLP1R+ rate ...")
  p_rate <- build_panel_c_glp1r_rate()
  message("Panel d: within-sample ...")
  p_within <- build_panel_d_within_sample()
  message("Panel e: enrichment map ...")
  p_enrich <- build_panel_e_enrichment_map()

  # Tags follow reading order: spatial row on top, then linked bars | rate | within, then map.
  w <- FIG05_WIDTH_IN
  h <- FIG05_ROW_HEIGHTS_IN
  w2 <- FIG05_ROW2_WIDTHS_IN
  panels <- list(a = p_spatial, b = p_linked, c = p_rate, d = p_within, e = p_enrich)
  sizes <- list(
    a = c(w, h[["row1"]]),
    b = c(w2[["linked"]], h[["row2"]]),
    c = c(w2[["rate"]], h[["row2"]]),
    d = c(w2[["within"]], h[["row2"]]),
    e = c(w, h[["row3"]])
  )
  tb <- attr(p_linked, "tables")
  te <- attr(p_enrich, "tables")
  tables <- list(
    a = list("fov_selection.csv" = fov),
    b = list(
      "linked_stack_celltype.csv" = tb$celltype,
      "linked_stack_niche.csv" = tb$niche,
      "composition_celltype.csv" = file.path(FIG05_GLP1R_RESULTS, "panel_F/tables/composition_celltype.csv"),
      "composition_niche.csv" = file.path(FIG05_GLP1R_RESULTS, "panel_F/tables/composition_niche.csv")
    ),
    c = list("glp1r_pct_by_sample.csv" = .fig05_c_values(), "group_contrasts.csv" = attr(p_rate, "stats")),
    d = list(
      "within_sample_values.csv" = fig05_d_unit_values(),
      "within_sample_paired_wilcoxon.csv" = attr(p_within, "stats")
    ),
    e = list("cohort_forest.csv" = te$cohort, "group_heatmap.csv" = te$groups)
  )
  for (k in names(panels)) {
    message("Writing panel_", toupper(k), " ...")
    paper_write_panel(out_dir, k, panels[[k]], sizes[[k]][1L], sizes[[k]][2L], tables = tables[[k]])
  }

  tagged <- lapply(names(panels), function(k) {
    patchwork::wrap_elements(full = panels[[k]]) + labs(tag = k) + patchwork_tag_theme()
  })
  names(tagged) <- names(panels)
  row2 <- patchwork::wrap_plots(tagged$b, tagged$c, tagged$d, nrow = 1, widths = unname(w2))
  combined <- patchwork::wrap_plots(tagged$a, row2, tagged$e, ncol = 1, heights = unname(h))
  message("Writing composite ...")
  paper_v3_save_patchwork(combined, out_dir, width = w, height = sum(h), bg = "white")

  paper_v3_write_query(
    out_dir,
    c(
      "Composite: fig_05 (paper_v4): GLP1R+ association and enrichment",
      "Panels: a, b, c, d, e (paper_v3 fig_05 builders)",
      "Layout: row 1 a (spatial, 4 FOVs); row 2 b (linked stacked bars) | c (GLP1R+ % per sample) | d (all cells vs Malignancy); row 3 e (enrichment map)",
      paste0("Unit: Patient_Sample_Unified (27 samples); inputs from ", FIG05_GLP1R_RESULTS,
             " (glp1r_association_panels.R, glp1r_progression_panels.R)"),
      paste0("Panel a: spatial plot cache ", fig05_panel_a_cache_path()),
      paste0("Panel a FOV: ", fov$timepoint, " ", fov$arm, " = ", fov$sample, " FOV ", fov$fov_id,
             " (", fov$Patient_Sample_Unified, ")"),
      "Panel c: * = nominal GLMM p < 0.05, n.s. otherwise (OR, p, BH q in panel_C/tables/group_contrasts.csv)",
      paste0("Panel folders: panel_", toupper(names(tables)), " (figure.pdf, figure.png; tables/: ",
             vapply(tables, function(t) paste(names(t), collapse = ", "), character(1)), ")"),
      paste0("Size: ", w, " x ", round(sum(h), 2), " in (rows ", paste(unname(h), collapse = ", "), " in)"),
      paste0("Generated: ", format(Sys.time(), tz = "UTC", usetz = TRUE))
    )
  )
  message("Wrote ", paper_display_path(out_dir))
  invisible(list(plot = combined, out_dir = out_dir))
}
