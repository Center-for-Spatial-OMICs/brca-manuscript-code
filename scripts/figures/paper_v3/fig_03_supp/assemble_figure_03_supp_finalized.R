# Assemble the final Figure 3 supplement (paper_v4) as one 183 mm wide page, relettered from the draft pages:
#   a = QC flag (draft a), b = profile similarity (draft c), c = replication AUROC (draft d),
#   d = composition per unit (draft f), e = harmonized UMAPs by cell type / unit (draft g-h),
#   f = malignant GLP1R+ % per unit grouped by RCB, with clinical tracks (scripts/figures/paper_v4/fig_03_supp)
# Reads the cached QC / replication tables of the draft build (fig_03_supp/draft/tables) and the cached panel f
# tables (panel_F/tables). Writes the composite figure.{pdf,png} + QUERY.txt at the fig_03_supp root and
# panel_A ... panel_F (figure.{pdf,png}, tables/; panel_F also interactive.html).
FIG03_SUPP_DIR <- file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/fig_03_supp")
source(file.path(FIG03_SUPP_DIR, "fig03_supp_common.R"))
source(file.path(FIG03_SUPP_DIR, "build_supp_qc.R"))
source(file.path(FIG03_SUPP_DIR, "build_supp_replication_unified.R"))
source(file.path(FIG03_SUPP_DIR, "build_supp_composition.R"))
source(file.path(FIG03_SUPP_DIR, "build_supp_umap.R"))
FIG03_SUPP_V4_DIR <- file.path(
  Sys.getenv("PAPER_V4_SCRIPT_ROOT", unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v4")),
  "fig_03_supp"
)
source(file.path(FIG03_SUPP_V4_DIR, "fig03s_glp1r_common.R"))
source(file.path(FIG03_SUPP_V4_DIR, "build_supp_panel_f_malig_glp1r_rcb.R"))
source(file.path(FIG03_SUPP_V4_DIR, "build_malig_glp1r_html.R"))

FIG03_SUPP_FINAL_WIDTH_IN <- 7.2
FIG03_SUPP_FINAL_HEIGHTS_IN <- c(a = 1.5, bc = 2.5, d = 2.1, e = 1.7, f = 1.9)
FIG03_SUPP_FINAL_WIDTHS_IN <- c(b = 3.6, c = 3.6)
# Cached tables (draft/tables) copied into each panel folder; panels b and c also get tables derived from `res`.
FIG03_SUPP_FINAL_TABLES <- list(
  a = "qc_flag_by_unit.csv",
  b = c("replication_summary.csv", "replication_profiles_n_cores.csv"),
  c = "replication_auroc_per_celltype.csv",
  d = "composition_by_unit.csv",
  e = c("umap_cells_by_celltype.csv", "umap_cells_by_unit.csv")
)

#' Similarity matrix in heatmap order, with profile key (unit | cell type) as first column.
.final_similarity_table <- function(res) {
  idx <- ordered_profile_indices(res$keys, CELLTYPE_ORDER)
  key <- vapply(res$keys[idx], function(k) paste(k$sample, k$cell_type, sep = " | "), character(1))
  sim <- res$similarity[idx, idx]
  dimnames(sim) <- list(NULL, key)
  cbind(data.table(profile = key), as.data.table(round(sim, 4)))
}

.final_tag <- function(p, letter) wrap_elements(full = p) + labs(tag = letter) + patchwork_tag_theme()

#' Panel a as columns: same QC table as the draft panel a, one bar per unit in the composition (panel d) order.
build_final_panel_a_qc_columns <- function(qc, base_size = NATURE_COMPOSITE_BASE_SIZE) {
  flag <- copy(qc$flag)
  flag[, Patient_Sample_Unified := factor(Patient_Sample_Unified, levels = supp_unit_levels(qc$map))]
  flag[, GLP1_expo := factor(GLP1_expo, levels = SUPP_EXPO_LEVELS)]
  flag[, Pre_post := factor(Pre_post, levels = SUPP_PREPOST_LEVELS)]
  long <- melt(flag, id.vars = c("Patient_Sample_Unified", "GLP1_expo", "Pre_post"),
               measure.vars = c("n_good", "n_low"), variable.name = "qc", value.name = "n")
  long[, qc := factor(ifelse(qc == "n_good", "Good quality", "Low quality"), levels = c("Low quality", "Good quality"))]
  y_max <- max(flag$n_cells) / 1e3
  ggplot(long, aes(Patient_Sample_Unified, n / 1e3, fill = qc)) +
    geom_col(width = 0.8) +
    geom_text(data = flag, aes(Patient_Sample_Unified, n_cells / 1e3 + y_max * 0.02, label = sprintf("%.1f%%", pct_low)),
              inherit.aes = FALSE, angle = 90, hjust = 0, size = (base_size - 2.5) / .pt) +
    facet_grid(cols = vars(GLP1_expo, Pre_post), scales = "free_x", space = "free_x",
               labeller = labeller(GLP1_expo = function(x) sub("GLP1-", "", x))) +
    scale_fill_manual(values = c("Good quality" = "gold", "Low quality" = "salmon"), name = NULL,
                      breaks = c("Good quality", "Low quality")) +
    scale_y_continuous(breaks = scales::breaks_pretty(3), expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, y_max * 1.5), clip = "off") +
    labs(x = NULL, y = "Cells (thousands)",
         title = sprintf("Cell QC per Patient_Sample_Unified (%% low quality above bars: nCount_RNA < %d or nFeature_RNA < %d)",
                         SUPP_QC_NCOUNT_MIN, SUPP_QC_NFEATURE_MIN)) +
    theme_nature_composite(base_size) +
    theme(plot.title = element_text(size = base_size, face = "bold"),
          axis.text.x = element_text(angle = 60, hjust = 1, size = base_size - 2),
          strip.background = element_rect(fill = "grey92", colour = NA),
          strip.text = element_text(size = base_size - 1, margin = margin(1.5, 0, 1.5, 0)),
          panel.spacing.x = unit(3, "pt"),
          legend.key.size = unit(6, "pt"), legend.text = element_text(size = base_size - 1.5),
          legend.box.spacing = unit(3, "pt"))
}

assemble_figure_03_supp_finalized <- function() {
  out_dir <- FIG03_SUPP_OUTPUT_ROOT
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  h <- FIG03_SUPP_FINAL_HEIGHTS_IN
  w <- FIG03_SUPP_FINAL_WIDTHS_IN

  message("Panels a-c: QC flag and replication (cached tables) ...")
  qc <- supp_qc_tables(force = FALSE)
  res <- supp_replication_unified(force = FALSE)
  pa <- build_final_panel_a_qc_columns(qc)
  pb <- build_supp_panel_c_similarity(res)
  pc <- build_supp_panel_d_auroc(res)
  message("Panel d: composition ...")
  # Shorter row than the draft page: extra headroom keeps the n-cell labels below the facet strips.
  pd <- suppressMessages(build_supp_panel_f_composition() + coord_cartesian(ylim = c(0, 1.4), clip = "off"))
  message("Panel e: UMAP (smpharmony) ...")
  cells <- supp_umap_cells()
  pu <- build_supp_panels_umap(cells)
  message("Panel f: malignant GLP1R+ % by RCB ...")
  ftabs <- supp_malig_glp1r_tables()
  pf <- build_supp_panel_f_malig_glp1r_rcb(ftabs)

  # UMAPs are tagged directly (not wrap_elements) so patchwork aligns their panels despite unequal legends.
  umap_pair <- function(tag = NULL) {
    wrap_plots(pu$g + labs(tag = tag) + patchwork_tag_theme(), pu$h, nrow = 1) &
      theme(legend.position = "right", legend.justification = "center")
  }
  fig <- wrap_plots(
    .final_tag(pa, "a"),
    wrap_plots(.final_tag(pb, "b"), .final_tag(pc, "c"), nrow = 1, widths = unname(w)),
    .final_tag(pd, "d"),
    umap_pair("e"),
    .final_tag(pf, "f"),
    ncol = 1, heights = unname(h)
  )
  paper_v3_save_patchwork(fig, out_dir, width = FIG03_SUPP_FINAL_WIDTH_IN, height = sum(h), bg = "white")

  stage <- list(a = list(pa, FIG03_SUPP_FINAL_WIDTH_IN, h[["a"]]), b = list(pb, w[["b"]], h[["bc"]]),
                c = list(pc, w[["c"]], h[["bc"]]), d = list(pd, FIG03_SUPP_FINAL_WIDTH_IN, h[["d"]]),
                e = list(umap_pair(), FIG03_SUPP_FINAL_WIDTH_IN, h[["e"]]),
                f = list(pf, FIG03_SUPP_FINAL_WIDTH_IN, h[["f"]]))
  tables <- lapply(FIG03_SUPP_FINAL_TABLES, function(f) as.list(stats::setNames(file.path(FIG03_SUPP_TABLES_DIR, f), f)))
  tables$b[["similarity_matrix.csv.gz"]] <- .final_similarity_table(res)
  tables$c[["replication_null_auroc.csv"]] <- data.table(permutation = seq_along(res$null), mean_auroc = res$null)
  tables$f <- list("malig_glp1r_by_unit.csv" = ftabs$units, "kw_tests.csv" = ftabs$kw,
                   "panel_f_plot_order.csv" = attr(pf, "plot_data")[, .(Patient_Sample_Unified, RCB,
                                                                           pct_pos_malig, x_order = .I)])
  for (k in names(stage)) {
    paper_write_panel(out_dir, k, stage[[k]][[1]], stage[[k]][[2]], stage[[k]][[3]], tables = tables[[k]])
  }
  build_malig_glp1r_html(ftabs, out_path = file.path(out_dir, "panel_F", "interactive.html"))

  paper_v3_write_query(out_dir, c(
    "Composite: fig_03_supp (paper_v4), final one-page figure, panels a-f",
    "Panels (draft letter): a (a) QC flag, b (c) profile similarity, c (d) replication AUROC, d (f) composition, e (g-h) UMAP, f (new) malignant GLP1R+ % by RCB",
    paste0("Panel a: ", SUPP_QC_PARQUET, "; ", nrow(qc$flag), " Patient_Sample_Unified units, ",
           format(sum(qc$flag$n_cells), big.mark = ","), " cells (", format(sum(qc$flag$n_low), big.mark = ","),
           " low quality: nCount_RNA < ", SUPP_QC_NCOUNT_MIN, " or nFeature_RNA < ", SUPP_QC_NFEATURE_MIN, ")"),
    paste0("Panel b/c: ", SUPP_REPL_PROFILES, " averaged to ", res$n_units, " units (", length(res$keys),
           " profiles); mean AUROC ", sprintf("%.3f", res$mean_auroc), ", null max ", sprintf("%.3f", max(res$null)),
           ", p_empirical ", sprintf("%.4f", res$p_empirical), ", best-match accuracy ", sprintf("%.3f", res$accuracy)),
    paste0("Panel d: ", SUPP_COMPOSITION_TABLE, "; ", uniqueN(pd$data$Patient_Sample_Unified), " units"),
    paste0("Panel e: UMAP1/2_smpharmony from ", file.path(FIG03_SUPP_PARTS_DIR, "cellmetadata__umap.parquet"),
           "; ", format(nrow(cells), big.mark = ","), " good-quality cells, ",
           uniqueN(cells$Patient_Sample_Unified), " units; coloured by cell type and Patient_Sample_Unified"),
    paste0("Panel f: % GLP1R+ among malignant cells (Inst_Celltype == Malignancy, good quality) per Patient_Sample_Unified from ",
           CURRENT_CELLMETADATA_PARQUET, " (cached in panel_F/tables); RCB and drug label from ", SAMPLE_METADATA_CSV,
           "; ", nrow(ftabs$units), " units, ", format(sum(ftabs$units$n_malig), big.mark = ","), " malignant cells"),
    paste0("Panel f KW (exploratory, unadjusted): ",
           paste(paste0(ftabs$kw$track_label, " ", sub("KW ", "", ftabs$kw$kw_p_label)), collapse = "; ")),
    "Panel f interactive: panel_F/interactive.html (default view = panel f)",
    paste0("Panel folders: panel_", toupper(names(tables)), " (figure.pdf, figure.png; tables/: ",
           vapply(tables, function(t) paste(names(t), collapse = ", "), character(1)), ")"),
    paste0("Size: ", FIG03_SUPP_FINAL_WIDTH_IN, " x ", sum(h), " in"),
    paste0("Generated: ", format(Sys.time(), tz = "UTC", usetz = TRUE))
  ))
  message("Wrote ", paper_display_path(out_dir))
  invisible(fig)
}
