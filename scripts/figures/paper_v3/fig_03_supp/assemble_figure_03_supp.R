# Assemble the DRAFT Figure 3 supplement (paper_v4, fig_03_supp/draft/) as two 183 mm wide pages:
#   page_1: QC (a, b), cell-type replication (c, d), marker dotplot (e)
#   page_2: composition per unit (f), harmonized UMAPs (g, h, i)
# Same output format as fig_03: figure.{pdf,png} + QUERY.txt per page, staging/panel_<x>.png at cell size.
FIG03_SUPP_DIR <- file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/fig_03_supp")
source(file.path(FIG03_SUPP_DIR, "fig03_supp_common.R"))
source(file.path(FIG03_SUPP_DIR, "build_supp_qc.R"))
source(file.path(FIG03_SUPP_DIR, "build_supp_replication_unified.R"))
source(file.path(FIG03_SUPP_DIR, "build_supp_marker_dotplot.R"))
source(file.path(FIG03_SUPP_DIR, "build_supp_composition.R"))
source(file.path(FIG03_SUPP_DIR, "build_supp_umap.R"))

FIG03_SUPP_WIDTH_IN <- 7.2
FIG03_SUPP_PAGE1_HEIGHTS_IN <- c(ab = 3.2, cd = 2.6, e = 3.0)
FIG03_SUPP_PAGE2_HEIGHTS_IN <- c(f = 3.4, ghi = 3.0)
FIG03_SUPP_WIDTHS_IN <- list(a = 2.6, b = 4.6, c = 3.6, d = 3.6, e = 7.2, f = 7.2, g = 2.4, h = 2.4, i = 2.4)

.supp_tag <- function(p, letter) wrap_elements(full = p) + labs(tag = letter) + patchwork_tag_theme()

.supp_save_staging <- function(panels, heights, staging_dir) {
  for (k in names(panels)) {
    ggsave(file.path(staging_dir, paste0("panel_", k, ".png")), panels[[k]], width = FIG03_SUPP_WIDTHS_IN[[k]],
           height = heights[[k]], dpi = 300, bg = "white", limitsize = FALSE)
  }
}

#' FORCE_TABLES=1 recomputes the QC tables and the unit-level replication statistics (about 2 min).
assemble_figure_03_supp <- function(out_dir = FIG03_SUPP_DRAFT_ROOT,
                                    force_tables = Sys.getenv("FORCE_TABLES", "0") == "1") {
  staging_dir <- supp_dir("staging")
  h1 <- FIG03_SUPP_PAGE1_HEIGHTS_IN
  h2 <- FIG03_SUPP_PAGE2_HEIGHTS_IN

  message("Panels a, b: QC ...")
  qc <- supp_qc_tables(force = force_tables)
  message("Panels c, d: replication at Patient_Sample_Unified level ...")
  res <- supp_replication_unified(force = force_tables)
  message("Panel e: marker dotplot ...")
  p1 <- list(a = build_supp_panel_a_qc_flag(qc), b = build_supp_panel_b_qc_scatter(qc),
             c = build_supp_panel_c_similarity(res), d = build_supp_panel_d_auroc(res),
             e = build_supp_panel_e_dotplot(res))
  .supp_save_staging(p1, list(a = h1[["ab"]], b = h1[["ab"]], c = h1[["cd"]], d = h1[["cd"]], e = h1[["e"]]),
                     staging_dir)
  t1 <- Map(.supp_tag, p1, names(p1))
  page1 <- wrap_plots(
    wrap_plots(t1$a, t1$b, nrow = 1, widths = c(FIG03_SUPP_WIDTHS_IN$a, FIG03_SUPP_WIDTHS_IN$b)),
    wrap_plots(t1$c, t1$d, nrow = 1),
    t1$e,
    ncol = 1, heights = unname(h1)
  )
  page1_dir <- supp_dir("page_1")
  paper_v3_save_patchwork(page1, page1_dir, width = FIG03_SUPP_WIDTH_IN, height = sum(h1), bg = "white")
  sel <- fread(file.path(FIG03_SUPP_TABLES_DIR, "marker_selection.csv"))
  paper_v3_write_query(page1_dir, c(
    "Composite: fig_03_supp page 1 (paper_v4): QC, cell-type replication, marker specificity",
    "Panels: a, b, c, d, e",
    paste0("Panel a/b: ", SUPP_QC_PARQUET, "; ", nrow(qc$flag), " Patient_Sample_Unified units, ",
           format(sum(qc$flag$n_cells), big.mark = ","), " cells (", format(sum(qc$flag$n_low), big.mark = ","),
           " low quality: nCount_RNA < ", SUPP_QC_NCOUNT_MIN, " or nFeature_RNA < ", SUPP_QC_NFEATURE_MIN, ")"),
    paste0("Panel c/d: ", SUPP_REPL_PROFILES, " averaged to ", res$n_units, " units (", length(res$keys),
           " profiles); mean AUROC ", sprintf("%.3f", res$mean_auroc), ", null max ", sprintf("%.3f", max(res$null)),
           ", p_empirical ", sprintf("%.4f", res$p_empirical), ", best-match accuracy ", sprintf("%.3f", res$accuracy)),
    paste0("Panel e: ", nrow(sel), " genes (", paste(sel[, .N, by = source][, paste(N, source)], collapse = ", "),
           "); tables/marker_selection.csv, tables/marker_epithelial_contrast.csv"),
    paste0("Size: ", FIG03_SUPP_WIDTH_IN, " x ", sum(h1), " in"),
    paste0("Generated: ", format(Sys.time(), tz = "UTC", usetz = TRUE))
  ))

  message("Panel f: composition ...")
  pf <- build_supp_panel_f_composition()
  message("Panels g-i: UMAP (smpharmony) ...")
  cells <- supp_umap_cells()
  pu <- build_supp_panels_umap(cells)
  p2 <- c(list(f = pf), pu)
  .supp_save_staging(p2, list(f = h2[["f"]], g = h2[["ghi"]], h = h2[["ghi"]], i = h2[["ghi"]]), staging_dir)
  # UMAPs are tagged directly (not wrap_elements) so patchwork aligns their panels despite unequal legends.
  umap_row <- wrap_plots(lapply(c("g", "h", "i"), function(k) p2[[k]] + labs(tag = k) + patchwork_tag_theme()),
                         nrow = 1) &
    theme(legend.justification = "top")
  page2 <- wrap_plots(.supp_tag(pf, "f"), umap_row, ncol = 1, heights = unname(h2))
  page2_dir <- supp_dir("page_2")
  paper_v3_save_patchwork(page2, page2_dir, width = FIG03_SUPP_WIDTH_IN, height = sum(h2), bg = "white")
  paper_v3_write_query(page2_dir, c(
    "Composite: fig_03_supp page 2 (paper_v4): composition per unit, harmonized UMAP",
    "Panels: f, g, h, i",
    paste0("Panel f: ", SUPP_COMPOSITION_TABLE, "; ", uniqueN(pf$data$Patient_Sample_Unified), " units"),
    paste0("Panel g-i: UMAP1/2_smpharmony from ", file.path(FIG03_SUPP_PARTS_DIR, "cellmetadata__umap.parquet"),
           "; ", format(nrow(cells), big.mark = ","), " good-quality cells, ",
           uniqueN(cells$Patient_Sample_Unified), " units; scattermore raster"),
    paste0("Size: ", FIG03_SUPP_WIDTH_IN, " x ", sum(h2), " in"),
    paste0("Generated: ", format(Sys.time(), tz = "UTC", usetz = TRUE))
  ))
  message("Wrote ", paper_display_path(out_dir))
  invisible(list(page1 = page1, page2 = page2))
}
