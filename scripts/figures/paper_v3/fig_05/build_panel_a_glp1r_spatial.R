# Figure 5 panel a: Pre | Post blocks, rows Exposed (highest malignant/epithelial GLP1R+)
# and Not-Exposed (lowest); columns core overview | cell type | niche | niche grey + GLP1R+.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(qs)
  library(Seurat)
})
options(future.globals.maxSize = 99999 * 1024^2)

FIG05_SCRIPT_ROOT <- file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3")
source(file.path(FIG05_SCRIPT_ROOT, "paper_v3_config.R"))
source(file.path(ROUND_6_ROOT, "scripts/utils/load_sample_helpers.R"))
source(file.path(ROUND_6_ROOT, "scripts/utils/spatial_vis_helpers.R"))
source(file.path(FIG05_SCRIPT_ROOT, "fig_prepost_combined/shared/nature_composite_theme.R"))
source(file.path(FIG05_SCRIPT_ROOT, "fig_prepost_combined/shared/spatial_fov_helpers.R"))
source(file.path(FIG05_SCRIPT_ROOT, "fig_05/fig05_common.R"))

# Written by scripts/figures/spatial_zoom_query_pre_glp1r_malig_epi_exposure_pair.R
# (SPATIAL_GLP1R_TIMEPOINT=Pre / Post).
FIG05_SPATIAL_INPUTS <- list(
  Pre = file.path(
    ROUND_6_ROOT,
    "results/figures/spatial_zoom_plot/query_pre_glp1r_malig_epi_exposure_pair",
    "reproduce_plot/spatial_zoom_pre_malig_epi_plot_input.rds"
  ),
  Post = file.path(
    ROUND_6_ROOT,
    "results/figures/spatial_zoom_plot/query_post_glp1r_malig_epi_exposure_pair",
    "reproduce_plot/spatial_zoom_post_malig_epi_plot_input.rds"
  )
)
FIG05_B_GROUPS <- c(expo = "exposed", notexpo = "notexposed")
FIG05_B_ARM_LABELS <- c(expo = "Exposed", notexpo = "Not-Exposed")

fig05_panel_a_cache_path <- function() {
  file.path(PAPER_V3_FIG_DIRS$fig_05, "staging", "panel_a_plots.qs")
}

.fig05_a_build_row <- function(row, inp, cellmetadata, all_sample_files) {
  sample_name <- as.character(row$sample)
  message("Panel a: loading ", sample_name, " FOV ", row$fov_id)
  obj <- .panel_b_patch_fov_slots(qs::qread(all_sample_files[[sample_name]]))
  obj <- prep_sobj_for_qc(obj, sample_name)
  obj <- merge_cell_metadata(obj = obj, sample_name = sample_name, metadata = cellmetadata)
  if (isTRUE(inp$good_quality_only) && "qc" %in% colnames(obj@meta.data)) {
    obj <- subset(obj, subset = qc == "Good quality")
  }
  obj <- relabel_neutrophil(obj)
  core <- .panel_b_core_centroids(obj, inp, row)

  plot_common <- list(
    obj = obj,
    sample_name = sample_name,
    boundaries = inp$plot_boundary,
    subset_boundary = inp$rank_boundary,
    assay = inp$assay,
    pt_size = inp$pt_size,
    border_size = inp$border_size,
    zoom = FALSE,
    zoom_bbox = list(xmin = row$xmin, xmax = row$xmax, ymin = row$ymin, ymax = row$ymax),
    fov_crop = inp$fov_crop,
    fov_crop_padding = inp$fov_crop_padding,
    legend_position = "none"
  )
  p_ct <- do.call(plot_spatial_one_sample, c(plot_common, list(
    feature = "Inst_Celltype", cols = inp$celltype_colors, title_suffix = "celltype"
  )))
  p_niche <- do.call(plot_spatial_one_sample, c(plot_common, list(
    feature = inp$niche_col, cols = inp$niche_colors, title_suffix = "niche"
  )))
  plot_common$obj <- add_niche_glp1r_feature(
    obj,
    niche_col = inp$niche_col,
    glp1r_col = inp$glp1r_col,
    niche_gray_colors = inp$zoom_niche_gray_hex,
    use_cn_labels = TRUE
  )
  p_gray <- do.call(plot_spatial_one_sample, c(plot_common, list(
    feature = "Niche_GLP1R", cols = inp$niche_gray_plot_cols, title_suffix = "niche gray"
  )))
  list(
    core = core, celltype = p_ct, niche = p_niche, gray = p_gray,
    meta = list(
      sample = sample_name,
      fov_id = as.character(row$fov_id),
      group = as.character(row$group),
      n_cells_fov = row$n_cells,
      malig_glp1r = row$malig_glp1r,
      epi_glp1r = row$epi_glp1r
    )
  )
}

.fig05_a_load_plots <- function() {
  out <- list()
  for (tp in names(FIG05_SPATIAL_INPUTS)) {
    inp <- readRDS(FIG05_SPATIAL_INPUTS[[tp]])
    tab <- as.data.table(inp$table_from_plot)
    cellmetadata <- load_current_cellmetadata(
      announce = FALSE, restrict_samples = unique(as.character(tab$sample))
    )
    all_sample_files <- discover_sample_files(qs_dir = inp$qs_dir, metadata = cellmetadata)
    for (grp in names(FIG05_B_GROUPS)) {
      row <- tab[group == paste0(tp, "_", FIG05_B_GROUPS[[grp]])][1]
      res <- .fig05_a_build_row(row, inp, cellmetadata, all_sample_files)
      for (k in names(res)) {
        out[[paste(tp, grp, k, sep = "_")]] <- res[[k]]
      }
      gc(FALSE)
    }
    out[["colors"]] <- list(
      celltype = inp$celltype_colors,
      niche = inp$niche_colors,
      gray = inp$niche_gray_plot_cols
    )
  }
  out
}

.fig05_a_block <- function(pl, tp) {
  tiles <- list(
    .panel_b_header("Core", 6),
    .panel_b_header("Cell types", 6),
    .panel_b_header("Niches", 6),
    .panel_b_header("Niches + GLP1R\u207a", 6)
  )
  for (grp in names(FIG05_B_GROUPS)) {
    key <- function(k) pl[[paste(tp, grp, k, sep = "_")]]
    fc <- PANEL_B_FRAME_COLORS[[grp]]
    asp <- .panel_b_fov_aspect(key("core"))
    tiles <- c(tiles, list(
      .panel_b_core_overview(key("core"), pl$colors$niche, fc, FIG05_B_ARM_LABELS[[grp]]),
      .panel_b_clean(key("celltype"), frame_col = fc, aspect = asp),
      .panel_b_clean(key("niche"), frame_col = fc, aspect = asp),
      .panel_b_clean(key("gray"), frame_col = fc, aspect = asp)
    ))
  }
  grid_pl <- patchwork::wrap_plots(
    tiles, ncol = 4, widths = c(0.7, 1, 1, 1), heights = c(0.12, 1, 1)
  )
  patchwork::wrap_plots(
    .panel_b_header(tp, 7),
    patchwork::wrap_elements(full = grid_pl),
    ncol = 1,
    heights = c(0.08, 2.12)
  )
}

.fig05_a_legends <- function(colors) {
  leg_args <- list(title_pt = 5.5, text_pt = 5, key_cm = 0.2, title_position = "top")
  ct_names <- intersect(FIG05_CELLTYPE_ORDER, names(colors$celltype))
  leg_ct <- do.call(.panel_b_legend_plot, c(list(
    colors$celltype[ct_names], fig05_short_celltype(ct_names), "Cell type", ncol = 8
  ), leg_args))
  niche_ids <- FIG05_NICHE_ID_ORDER
  niche_labels <- fig05_short_niche(CN_LABEL_BY_ID[niche_ids])
  leg_niche <- do.call(.panel_b_legend_plot, c(list(
    colors$niche[niche_ids], niche_labels, "Niche", ncol = 3
  ), leg_args))
  gray_names <- c(CN_LABEL_BY_ID[niche_ids], "GLP1R+")
  leg_gray <- do.call(.panel_b_legend_plot, c(list(
    colors$gray[gray_names], c(niche_labels, "GLP1R\u207a cell"), "Niche (grey)", ncol = 3
  ), leg_args))
  patchwork::wrap_plots(
    leg_ct,
    patchwork::wrap_plots(leg_niche, leg_gray, nrow = 1),
    ncol = 1
  )
}

.fig05_a_from_plots <- function(pl) {
  top <- patchwork::wrap_plots(
    patchwork::wrap_elements(full = .fig05_a_block(pl, "Pre")),
    patchwork::wrap_elements(full = .fig05_a_block(pl, "Post")),
    nrow = 1
  )
  patchwork::wrap_plots(top, .fig05_a_legends(pl$colors), ncol = 1, heights = c(1, 0.3))
}

build_panel_a_glp1r_spatial <- function(skip_heavy = FALSE) {
  skip_heavy <- isTRUE(skip_heavy) ||
    identical(tolower(Sys.getenv("SKIP_HEAVY", unset = "0")), "1")
  cache <- fig05_panel_a_cache_path()
  if (file.exists(cache) && isTRUE(skip_heavy)) {
    pl <- qs::qread(cache)
    if (!is.null(pl[["Post_expo_core"]])) {
      message("Panel a: using cached spatial plots ", cache)
      return(.fig05_a_from_plots(pl))
    }
    message("Panel a: cache predates the 4-FOV layout; rebuilding")
  }
  pl <- .fig05_a_load_plots()
  dir.create(dirname(cache), recursive = TRUE, showWarnings = FALSE)
  qs::qsave(pl, cache)
  message("Panel a: cached spatial plots to ", cache)
  .fig05_a_from_plots(pl)
}

fig05_panel_a_meta <- function() {
  cache <- fig05_panel_a_cache_path()
  if (!file.exists(cache)) {
    return(NULL)
  }
  pl <- qs::qread(cache)
  rbindlist(lapply(grep("_meta$", names(pl), value = TRUE), function(k) as.data.table(pl[[k]])))
}
