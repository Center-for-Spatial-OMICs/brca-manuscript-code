# Build FOV zoom spatial ggplots for query_pre_mac_niche_extremes (paper fig_04 panel B).
library(data.table)
library(ggplot2)
library(Seurat)

spatial_pre_mac_build_fov_plots <- function(row, inp, obj) {
  group <- as.character(row$group)
  sample_name <- as.character(row$sample)
  fov_id <- as.character(row$fov_id)
  mac_frac <- row$pre_mac_niche_frac
  bbox <- list(
    xmin = row$xmin,
    xmax = row$xmax,
    ymin = row$ymin,
    ymax = row$ymax
  )

  if (isTRUE(inp$good_quality_only) && "qc" %in% colnames(obj@meta.data)) {
    obj <- subset(obj, subset = qc == "Good quality")
  }

  source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/utils/spatial_vis_helpers.R"))
  obj <- relabel_neutrophil(obj)

  plot_common <- list(
    obj = obj,
    sample_name = sample_name,
    boundaries = inp$plot_boundary,
    subset_boundary = inp$rank_boundary,
    assay = inp$assay,
    pt_size = inp$pt_size,
    border_size = inp$border_size,
    zoom = FALSE,
    zoom_bbox = bbox,
    fov_crop = inp$fov_crop,
    fov_crop_padding = inp$fov_crop_padding,
    legend_position = "none"
  )

  pre_post_label <- if (!is.null(inp$pre_post) && nzchar(inp$pre_post)) {
    inp$pre_post
  } else {
    "Pre"
  }

  fov_mix_suffix <- ""
  if (
    group == "expo" &&
    !is.null(row$fov_frac_niche_4) &&
    !is.na(row$fov_frac_niche_4)
  ) {
    fov_mix_suffix <- paste0(
      " | mac=",
      sprintf("%.2f", row$fov_frac_niche_4),
      " mal=",
      sprintf("%.2f", row$fov_frac_niche_3),
      " epi=",
      sprintf("%.2f", row$fov_frac_niche_0)
    )
  }

  title_zoom <- function(suffix) {
    paste0(
      group,
      " | ",
      pre_post_label,
      " | mac_frac=",
      signif(mac_frac, 3),
      fov_mix_suffix,
      " | FOV ",
      fov_id,
      " | ",
      suffix
    )
  }

  p_ct <- do.call(
    plot_spatial_one_sample,
    c(
      plot_common,
      list(
        feature = "Inst_Celltype",
        cols = inp$celltype_colors,
        title_suffix = title_zoom("celltype")
      )
    )
  )
  p_niche <- do.call(
    plot_spatial_one_sample,
    c(
      plot_common,
      list(
        feature = inp$niche_col,
        cols = inp$niche_colors,
        title_suffix = title_zoom("niche")
      )
    )
  )
  list(celltype = p_ct, niche = p_niche)
}

spatial_pre_mac_load_row_object <- function(row, inp, cellmetadata, all_sample_files) {
  sample_name <- as.character(row$sample)
  load_one_sample(
    sample_name = sample_name,
    sample_file = all_sample_files[[sample_name]],
    attach_cellmetadata = TRUE,
    cellmetadata = cellmetadata
  )
}

spatial_pre_mac_panel_b_composite <- function(table_from_plot, inp, cellmetadata, all_sample_files) {
  setorder(table_from_plot, group)
  if (nrow(table_from_plot) != 2L) {
    stop("Expected 2 rows in table_from_plot, got ", nrow(table_from_plot))
  }
  expo_row <- table_from_plot[group == "expo"][1]
  not_row <- table_from_plot[group == "notexpo"][1]

  obj_expo <- spatial_pre_mac_load_row_object(expo_row, inp, cellmetadata, all_sample_files)
  pe <- spatial_pre_mac_build_fov_plots(expo_row, inp, obj_expo)
  rm(obj_expo)
  gc(FALSE)

  obj_not <- spatial_pre_mac_load_row_object(not_row, inp, cellmetadata, all_sample_files)
  pn <- spatial_pre_mac_build_fov_plots(not_row, inp, obj_not)
  rm(obj_not)
  gc(FALSE)

  patchwork::wrap_plots(
    pe$niche,
    pe$celltype,
    pn$niche,
    pn$celltype,
    nrow = 2,
    ncol = 2,
    guides = "collect"
  ) +
    patchwork::plot_annotation(
      tag_levels = "A",
      theme = theme(plot.tag = element_text(face = "bold"))
    ) &
    theme(legend.position = "bottom")
}
