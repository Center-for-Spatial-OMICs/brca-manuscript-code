# Pre | Post spatial mac-niche exemplars (same FOVs as fig_04/05 panel B):
# per timepoint a 2x2 grid (rows Exposed / Not-Exposed; cols niches / cell types).
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(qs)
})
options(future.globals.maxSize = 99999 * 1024^2)

PREPOST_SCRIPT_ROOT <- Sys.getenv(
  "PREPOST_SCRIPT_ROOT",
  unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3")
)
source(file.path(PREPOST_SCRIPT_ROOT, "paper_v3_config.R"))
source(file.path(PREPOST_SCRIPT_ROOT, "shared/paper_v3_plot_helpers.R"))
source(file.path(PREPOST_SCRIPT_ROOT, "fig_04/shared/spatial_pre_mac_fov_plots.R"))
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/utils/load_sample_helpers.R"))
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/utils/spatial_vis_helpers.R"))
source(file.path(PREPOST_SCRIPT_ROOT, "fig_prepost_combined/shared/nature_composite_theme.R"))
source(file.path(PREPOST_SCRIPT_ROOT, "fig_prepost_combined/shared/spatial_fov_helpers.R"))

PANEL_B_SPATIAL_INPUTS <- list(
  Pre = file.path(
    ROUND_6_ROOT,
    "results/figures/spatial_zoom_plot/query_pre_mac_niche_extremes/reproduce_plot/spatial_zoom_pre_mac_plot_input.rds"
  ),
  Post = file.path(
    ROUND_6_ROOT,
    "results/figures/spatial_zoom_plot/query_post_mac_niche_extremes/reproduce_plot/spatial_zoom_pre_mac_plot_input.rds"
  )
)

panel_b_cache_path <- function() {
  file.path(PAPER_V3_FIG_DIRS$fig_prepost_combined, "staging", "panel_b_plots.qs")
}

.panel_b_load_plots <- function() {
  out <- list()
  for (tp in names(PANEL_B_SPATIAL_INPUTS)) {
    inp <- readRDS(PANEL_B_SPATIAL_INPUTS[[tp]])
    tab <- as.data.table(inp$table_from_plot)
    cellmetadata <- load_current_cellmetadata(
      announce = FALSE,
      restrict_samples = unique(as.character(tab$sample))
    )
    all_sample_files <- discover_sample_files(qs_dir = inp$qs_dir, metadata = cellmetadata)
    for (grp in c("expo", "notexpo")) {
      row <- tab[group == grp][1]
      sample_name <- as.character(row$sample)
      message("Loading: ", sample_name)
      obj <- .panel_b_patch_fov_slots(qs::qread(all_sample_files[[sample_name]]))
      obj <- prep_sobj_for_qc(obj, sample_name)
      obj <- merge_cell_metadata(obj = obj, sample_name = sample_name, metadata = cellmetadata)
      out[[paste(tp, grp, "core", sep = "_")]] <- .panel_b_core_centroids(obj, inp, row)
      pl <- spatial_pre_mac_build_fov_plots(row, inp, obj)
      rm(obj)
      gc(FALSE)
      out[[paste(tp, grp, "niche", sep = "_")]] <- pl$niche
      out[[paste(tp, grp, "celltype", sep = "_")]] <- pl$celltype
      out[[paste(tp, grp, "meta", sep = "_")]] <- list(
        sample = as.character(row$sample),
        fov_id = as.character(row$fov_id)
      )
    }
    out[[paste0(tp, "_colors")]] <- list(
      niche = inp$niche_colors,
      celltype = inp$celltype_colors
    )
  }
  out
}


.panel_b_from_plots <- function(pl) {
  timepoints <- c("Pre", "Post")
  has_core <- all(paste(rep(timepoints, each = 2), c("expo", "notexpo"), "core", sep = "_") %in% names(pl))
  arm_labels <- c(expo = "Exposed", notexpo = "Not-Exposed")
  blocks <- lapply(timepoints, function(tp) {
    niche_cols <- pl[[paste0(tp, "_colors")]]$niche
    tiles <- list(
      .panel_b_header("Niches", 6),
      .panel_b_header("Cell types", 6)
    )
    if (has_core) {
      tiles <- c(list(.panel_b_header("Core", 6)), tiles)
    }
    for (grp in c("expo", "notexpo")) {
      fc <- PANEL_B_FRAME_COLORS[[grp]]
      asp <- .panel_b_fov_aspect(pl[[paste(tp, grp, "core", sep = "_")]])
      row_tiles <- list(
        .panel_b_clean(
          pl[[paste(tp, grp, "niche", sep = "_")]],
          if (has_core) NULL else arm_labels[[grp]],
          frame_col = fc,
          aspect = asp
        ),
        .panel_b_clean(pl[[paste(tp, grp, "celltype", sep = "_")]], frame_col = fc, aspect = asp)
      )
      if (has_core) {
        row_tiles <- c(
          list(.panel_b_core_overview(
            pl[[paste(tp, grp, "core", sep = "_")]], niche_cols, fc, arm_labels[[grp]]
          )),
          row_tiles
        )
      }
      tiles <- c(tiles, row_tiles)
    }
    grid_pl <- patchwork::wrap_plots(
      tiles,
      ncol = if (has_core) 3 else 2,
      widths = if (has_core) c(0.7, 1.05, 1.05) else c(1, 1),
      heights = c(0.12, 1, 1)
    )
    patchwork::wrap_plots(
      .panel_b_header(tp, 7),
      patchwork::wrap_elements(full = grid_pl),
      ncol = 1,
      heights = c(0.08, 2.12)
    )
  })

  cols <- pl[["Pre_colors"]]
  ct_labels <- gsub("_", " ", names(cols$celltype), fixed = TRUE)
  leg_ct <- .panel_b_legend_plot(
    cols$celltype, ct_labels, "Cell type",
    ncol = 4, title_pt = 5.5, text_pt = 5, key_cm = 0.2
  )

  top <- patchwork::wrap_plots(
    patchwork::wrap_elements(full = blocks[[1L]]),
    patchwork::wrap_elements(full = blocks[[2L]]),
    nrow = 1
  )
  patchwork::wrap_plots(top, leg_ct, ncol = 1, heights = c(1, 0.2))
}

build_panel_b_prepost <- function(skip_heavy = FALSE) {
  skip_heavy <- isTRUE(skip_heavy) ||
    identical(tolower(Sys.getenv("SKIP_HEAVY", unset = "0")), "1")
  cache <- panel_b_cache_path()

  if (file.exists(cache)) {
    if (isTRUE(skip_heavy)) {
      message("Panel b: using cached spatial plots ", cache)
      return(.panel_b_from_plots(qs::qread(cache)))
    }
  }

  if (isTRUE(skip_heavy)) {
    pre_png <- file.path(PAPER_V3_FIG_DIRS$fig_04, "panel_B", "figure.png")
    post_png <- file.path(PAPER_V3_FIG_DIRS$fig_05_legacy, "panel_B", "figure.png")
    if (!file.exists(pre_png) || !file.exists(post_png)) {
      stop("SKIP_HEAVY=1, no panel b cache, and missing fig_04/05 panel_B figure.png")
    }
    message("Panel b: no cache; falling back to raster stitch of fig_04/05 panel_B")
    return(patchwork::wrap_plots(
      paper_v3_raster_panel_from_png(pre_png),
      paper_v3_raster_panel_from_png(post_png),
      nrow = 1
    ))
  }

  pl <- .panel_b_load_plots()
  dir.create(dirname(cache), recursive = TRUE, showWarnings = FALSE)
  qs::qsave(pl, cache)
  message("Panel b: cached spatial plots to ", cache)
  .panel_b_from_plots(pl)
}
