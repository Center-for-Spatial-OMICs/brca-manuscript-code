# Assemble the supplementary spatial maps (paper_v4/fig_supp), two pages 183 mm wide:
#   a (page 1)  cell type of every good-quality cell, one tile per Patient_Sample_Unified
#   b (page 2)  nCount_RNA of every segmented cell (QC view), one shared log colour scale
# Writes figure_page_1.{pdf,png}, figure_page_2.{pdf,png} and QUERY.txt at the fig_supp root,
# and panel_A / panel_B (figure.{pdf,png}, tables/).
PAPER_V4_SCRIPT_ROOT <- Sys.getenv(
  "PAPER_V4_SCRIPT_ROOT",
  unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v4")
)
source(file.path(PAPER_V4_SCRIPT_ROOT, "fig_supp/figsupp_common.R"))

assemble_figure_supp <- function(out_dir = FIGSUPP_OUTPUT_ROOT) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  unit_map <- figsupp_unit_map()
  w <- FIGSUPP_WIDTH_IN
  h <- figsupp_page_height_in(unit_map)

  message("Page 1: cell type ...")
  ct <- figsupp_load_celltype_cells(unit_map)
  pa <- build_figsupp_celltype_page(ct, unit_map)
  tab_a <- figsupp_celltype_table(ct, unit_map)
  n_ct <- nrow(ct)
  n_ct_na <- sum(is.na(ct$Inst_Celltype))
  rm(ct)
  gc(verbose = FALSE)

  message("Page 2: nCount_RNA ...")
  nc <- figsupp_load_ncount_cells(unit_map)
  limits <- figsupp_ncount_limits(nc)
  pb <- build_figsupp_ncount_page(nc, unit_map, limits)
  tab_b <- figsupp_ncount_table(nc, unit_map)
  n_nc <- nrow(nc)
  n_low <- sum(nc$qc == "Low quality")
  rm(nc)
  gc(verbose = FALSE)

  pages <- list(a = pa, b = pb)
  tables <- list(
    a = list("cells_by_unit_celltype.csv" = tab_a),
    b = list("ncount_by_unit.csv" = tab_b, "color_scale.csv" = limits)
  )
  for (k in names(pages)) {
    message("Writing panel_", toupper(k), " ...")
    paper_write_panel(out_dir, k, pages[[k]], w, h - FIGSUPP_TAG_H_IN, tables = tables[[k]])
  }

  message("Writing composite pages ...")
  tagged <- stats::setNames(lapply(names(pages), function(k) figsupp_tag_page(pages[[k]], k)), names(pages))
  unlink(file.path(out_dir, "figure.pdf"))
  for (i in seq_along(tagged)) {
    stem <- file.path(out_dir, paste0("figure_page_", i))
    ggsave(paste0(stem, ".pdf"), tagged[[i]], width = w, height = h, device = grDevices::cairo_pdf,
           bg = "white", limitsize = FALSE)
    ggsave(paste0(stem, ".png"), tagged[[i]], width = w, height = h,
           dpi = FIGSUPP_DPI, bg = "white", limitsize = FALSE)
  }

  n_units <- uniqueN(unit_map$Patient_Sample_Unified)
  blocks <- unique(unit_map[, .(block, Patient_Sample_Unified)])[, .N, by = block]
  paper_v3_write_query(
    out_dir,
    c(
      "Composite: fig_supp (paper_v4): supplementary spatial maps, two pages; one tile per Patient_Sample_Unified",
      paste0("Units: ", n_units, " Patient_Sample_Unified from ", nrow(unit_map), " cores (",
             paste(PAPER_SAMPLES_TO_EXCLUDE, collapse = ", "), " excluded); two-core units drawn side by side: ",
             paste(unique(unit_map[n_cores > 1L, as.character(Patient_Sample_Unified)]), collapse = ", ")),
      paste0("Blocks: ", paste0(blocks$block, " ", blocks$N, collapse = "; ")),
      paste0("Page 1 (panel a): ", FIGSUPP_BASE_PARQUET, "; Inst_Celltype of ", format(n_ct, big.mark = ","),
             " good-quality cells (", n_ct_na, " without cell type); centroids CenterX/Y_global_px"),
      paste0("Page 2 (panel b): ", FIGSUPP_QC_PARQUET, "; nCount_RNA of ", format(n_nc, big.mark = ","),
             " segmented cells (", format(n_low, big.mark = ","), " low quality: nCount_RNA < ", SUPP_QC_NCOUNT_MIN,
             " or nFeature_RNA < ", SUPP_QC_NFEATURE_MIN, "); centroids CenterX/Y_global_px"),
      paste0("Page 2 colour: log10 nCount_RNA, viridis, shared limits = cohort 1st-99th percentile (",
             paste(round(limits$nCount_RNA, 1), collapse = " - "), "), values outside squished"),
      paste0("Tiles: ", FIGSUPP_NCOL, " per row, ", round(figsupp_tile_w_in(), 2), " x ", FIGSUPP_TILE_H_IN,
             " in; 1:1 coordinates; scattermore raster at ", FIGSUPP_DPI, " dpi, density-aware point radius"),
      paste0("Panel folders: panel_", toupper(names(tables)), " (figure.pdf, figure.png; tables/: ",
             vapply(tables, function(t) paste(names(t), collapse = ", "), character(1)), ")"),
      paste0("Size: ", w, " x ", round(h, 2), " in per page (figure_page_1.{pdf,png}, figure_page_2.{pdf,png})"),
      paste0("Generated: ", format(Sys.time(), tz = "UTC", usetz = TRUE))
    )
  )
  message("Wrote ", paper_display_path(out_dir))
  invisible(list(pages = pages, out_dir = out_dir))
}
