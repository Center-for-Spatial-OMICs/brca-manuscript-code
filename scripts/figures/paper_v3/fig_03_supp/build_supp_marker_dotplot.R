# Figure 3 supplement panel e: marker specificity dotplot from unit-level Wilcoxon AUC profiles
# (cell type vs rest within each Patient_Sample_Unified; see build_supp_replication_unified.R).
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/fig_03_supp/fig03_supp_common.R"))

# Canonical biology-driven candidates, ranked by data within each cell type.
SUPP_MARKER_CANDIDATES <- list(
  Monocyte = c("CD14", "FCN1", "S100A8", "S100A9", "LYZ", "VCAN", "FCGR3A", "CSF1R"),
  Macrophage = c("CD68", "CD163", "C1QA", "C1QB", "C1QC", "MRC1", "APOE", "MS4A7", "SPP1", "MARCO"),
  `Conventional dendritic cell` = c("CLEC9A", "XCR1", "CD1C", "FCER1A", "CLEC10A", "LAMP3", "CCR7", "ITGAX"),
  `Plasmacytoid dendritic cell` = c("LILRA4", "CLEC4C", "IL3RA", "IRF7", "IRF8", "TCF4", "GZMB", "PLD4"),
  `B cell` = c("MS4A1", "CD79A", "CD79B", "CD19", "CD22", "PAX5", "BANK1", "CR2"),
  Plasma = c("JCHAIN", "MZB1", "SDC1", "XBP1", "IGKC", "IGHA1", "TNFRSF17", "PRDM1"),
  Plasmablast = c("MKI67", "TOP2A", "PRDM1", "XBP1", "JCHAIN", "MZB1", "IGHM", "TNFRSF17"),
  `T cell CD4` = c("CD4", "CD3E", "CD3D", "IL7R", "CD40LG", "CCR7", "TCF7", "LEF1"),
  `T cell CD8` = c("CD8A", "CD8B", "GZMK", "CD3E", "CD3D", "GZMA", "CCL5", "NKG7"),
  `T cell regulatory` = c("FOXP3", "IL2RA", "CTLA4", "TIGIT", "IKZF2", "BATF", "TNFRSF4", "TNFRSF18"),
  `NK cell` = c("NCAM1", "KLRD1", "GNLY", "NKG7", "PRF1", "KLRF1", "FCGR3A", "KLRB1", "GZMB"),
  Endothelial = c("PECAM1", "VWF", "CDH5", "CLDN5", "PLVAP", "KDR", "EMCN", "FLT1", "RAMP2"),
  Pericyte = c("RGS5", "PDGFRB", "ACTA2", "MCAM", "NOTCH3", "CSPG4", "MYH11", "TAGLN", "KCNJ8"),
  Fibroblast = c("COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA", "COL3A1", "FAP", "FBLN1", "SFRP2")
)

# Epithelial_Malignancy_Adj and Malignancy share the epithelial programme, so vs-rest AUC cannot separate them.
# Their genes are ranked by the paired per-unit contrast (Epi AUC - Malignancy AUC) instead.
SUPP_EPI_TYPE <- "Epithelial_Malignancy_Adj"
SUPP_MAL_TYPE <- "Malignancy"
SUPP_EPI_SHARED_LABEL <- "Epithelial (shared)"
SUPP_EPI_SHARED_COLOR <- "#9E9E9E"
SUPP_EPI_CANDIDATES <- list(
  shared = c("KRT19", "TACSTD2", "ELF3", "KRT7", "SLPI", "GATA3"),
  epi = c("MGP", "KRT15", "LTF", "SERPINA3", "PIGR", "CCL28", "KRT23"),
  mal = c("STMN1", "HMGA1", "TOP2A", "MKI67", "TUBB", "YBX1", "MYB", "FGFR2", "ERBB2")
)
SUPP_EPI_CONTRAST_MIN_FRAC <- 0.8
SUPP_EPI_SHARED_FRAC_BAND <- c(0.3, 0.7)
SUPP_MARKER_N_PER_TYPE <- 3L
SUPP_MARKER_MIN_CANONICAL_AUC <- 0.53
SUPP_MARKER_MIN_BACKFILL_AUC <- 0.55
SUPP_MARKER_MIN_BACKFILL_MARGIN <- 0.02
SUPP_MARKER_DETECT_AUC <- 0.6
# Broadly expressed genes that rank high by AUC without being cell-type biology.
SUPP_MARKER_GENERIC <- paste0("^(HLA-|MHC|COX[0-9]|RPL|RPS|MT-|UB[ABC]|SNRP|NDUF|EEF|EIF|HSP|H[1-4]|H2[AB]C|PSM)",
                              "|^(B2M|TMSB4X|TMSB10|CD74|ACTB|GAPDH|MALAT1|VPS29|PTEN)$")

#' Per cell type x gene: median AUC across units and % of units with AUC > SUPP_MARKER_DETECT_AUC.
supp_marker_stats <- function(profiles) {
  ct <- sub(".*\\|\\|", "", rownames(profiles))
  rows <- split(seq_len(nrow(profiles)), ct)
  med <- vapply(rows, function(i) apply(profiles[i, , drop = FALSE], 2, stats::median), numeric(ncol(profiles)))
  pct <- vapply(rows, function(i) 100 * colMeans(profiles[i, , drop = FALSE] > SUPP_MARKER_DETECT_AUC),
                numeric(ncol(profiles)))
  n_units <- lengths(rows)
  list(median_auc = med, pct_units = pct, n_units = n_units)
}

#' Per gene over units with both epithelial types: median AUC in each, mean (Epi - Malignancy) AUC difference
#' and the fraction of units where Epi is higher.
supp_epithelial_contrast <- function(profiles) {
  key <- tstrsplit(rownames(profiles), "||", fixed = TRUE)
  by_unit <- function(ct) {
    x <- profiles[key[[2]] == ct, , drop = FALSE]
    rownames(x) <- key[[1]][key[[2]] == ct]
    x
  }
  epi <- by_unit(SUPP_EPI_TYPE)
  mal <- by_unit(SUPP_MAL_TYPE)
  units <- intersect(rownames(epi), rownames(mal))
  d <- epi[units, , drop = FALSE] - mal[units, , drop = FALSE]
  data.table(gene = colnames(d), n_units = length(units),
             median_auc_epi = apply(epi[units, , drop = FALSE], 2, stats::median),
             median_auc_mal = apply(mal[units, , drop = FALSE], 2, stats::median),
             mean_diff = colMeans(d), frac_epi_higher = colMeans(d > 0))
}

#' Shared block (no consistent direction, ranked by the lower median AUC), Epi block (Epi higher in >= 80% of
#' units) and Malignancy block (Malignancy higher in >= 80%), each from curated candidates.
supp_select_epithelial_markers <- function(contrast) {
  pick <- function(genes, keep, order_by, block, source) {
    dt <- contrast[gene %in% genes][eval(keep)]
    dt <- head(dt[order(-eval(order_by))], SUPP_MARKER_N_PER_TYPE)
    if (nrow(dt) == 0) return(NULL)
    auc <- if (block == SUPP_MAL_TYPE) dt$median_auc_mal else dt$median_auc_epi
    dt[, .(cell_type = block, gene, median_auc = auc, specificity = mean_diff, source)]
  }
  band <- SUPP_EPI_SHARED_FRAC_BAND
  rbind(
    pick(SUPP_EPI_CANDIDATES$shared, quote(frac_epi_higher >= band[1] & frac_epi_higher <= band[2]),
         quote(pmin(median_auc_epi, median_auc_mal)), SUPP_EPI_SHARED_LABEL, "epithelial_shared"),
    pick(SUPP_EPI_CANDIDATES$epi, quote(frac_epi_higher >= SUPP_EPI_CONTRAST_MIN_FRAC), quote(mean_diff),
         SUPP_EPI_TYPE, "epithelial_contrast"),
    pick(SUPP_EPI_CANDIDATES$mal, quote(frac_epi_higher <= 1 - SUPP_EPI_CONTRAST_MIN_FRAC), quote(-mean_diff),
         SUPP_MAL_TYPE, "epithelial_contrast")
  )
}

#' Non-epithelial types: up to N canonical genes (median AUC >= threshold, unique across types), backfilled by
#' the most specific remaining gene (own median AUC minus best other type > 0.02, median AUC >= 0.55), skipping
#' generic genes; a type keeps fewer than N genes when nothing qualifies. Epithelial genes are reserved first.
supp_select_markers <- function(st, epithelial) {
  med <- st$median_auc
  types <- setdiff(intersect(CELLTYPE_ORDER, colnames(med)), c(SUPP_EPI_TYPE, SUPP_MAL_TYPE))
  used <- epithelial$gene
  out <- list()
  for (k in types) {
    others <- setdiff(colnames(med), k)
    specificity <- med[, k] - apply(med[, others, drop = FALSE], 1, max)
    cand <- intersect(SUPP_MARKER_CANDIDATES[[k]], rownames(med))
    cand_dt <- data.table(cell_type = k, gene = cand, median_auc = med[cand, k], specificity = specificity[cand],
                          source = "canonical")
    cand_dt <- cand_dt[median_auc >= SUPP_MARKER_MIN_CANONICAL_AUC & !gene %in% used][order(-median_auc)]
    pick <- head(cand_dt, SUPP_MARKER_N_PER_TYPE)
    n_fill <- SUPP_MARKER_N_PER_TYPE - nrow(pick)
    if (n_fill > 0) {
      pool <- setdiff(rownames(med), c(used, pick$gene))
      pool <- pool[!grepl(SUPP_MARKER_GENERIC, pool) & med[pool, k] >= SUPP_MARKER_MIN_BACKFILL_AUC &
                     specificity[pool] > SUPP_MARKER_MIN_BACKFILL_MARGIN]
      pool <- pool[order(-specificity[pool])]
      fill <- head(pool, n_fill)
      pick <- rbind(pick, data.table(cell_type = k, gene = fill, median_auc = med[fill, k],
                                     specificity = specificity[fill], source = "specificity_backfill"))
    }
    used <- c(used, pick$gene)
    out[[k]] <- pick
  }
  rbind(rbindlist(out), epithelial)
}

supp_marker_tables <- function(res) {
  st <- supp_marker_stats(res$profiles)
  contrast <- supp_epithelial_contrast(res$profiles)
  sel <- supp_select_markers(st, supp_select_epithelial_markers(contrast))
  dir.create(FIG03_SUPP_TABLES_DIR, recursive = TRUE, showWarnings = FALSE)
  cand <- rbindlist(lapply(names(SUPP_MARKER_CANDIDATES), function(k) {
    g <- SUPP_MARKER_CANDIDATES[[k]]
    data.table(cell_type = k, gene = g, in_panel = g %in% rownames(st$median_auc),
               median_auc = ifelse(g %in% rownames(st$median_auc), st$median_auc[match(g, rownames(st$median_auc)), k], NA_real_))
  }))
  cand[, selected := paste(cell_type, gene) %in% sel[, paste(cell_type, gene)]]
  epi_blocks <- c(shared = SUPP_EPI_SHARED_LABEL, epi = SUPP_EPI_TYPE, mal = SUPP_MAL_TYPE)
  epi_cand <- rbindlist(lapply(names(SUPP_EPI_CANDIDATES), function(b) {
    contrast[gene %in% SUPP_EPI_CANDIDATES[[b]]][, `:=`(block = epi_blocks[[b]], selected = gene %in% sel$gene)][]
  }))
  fwrite(sel, file.path(FIG03_SUPP_TABLES_DIR, "marker_selection.csv"))
  fwrite(cand, file.path(FIG03_SUPP_TABLES_DIR, "marker_candidates.csv"))
  fwrite(epi_cand[order(block, -mean_diff)], file.path(FIG03_SUPP_TABLES_DIR, "marker_epithelial_contrast.csv"))
  dot <- CJ(cell_type = colnames(st$median_auc), gene = sel$gene, unique = TRUE)
  dot[, `:=`(median_auc = st$median_auc[cbind(gene, cell_type)], pct_units = st$pct_units[cbind(gene, cell_type)])]
  fwrite(dot, file.path(FIG03_SUPP_TABLES_DIR, "marker_dotplot_values.csv"))
  list(selection = sel, dot = dot)
}

build_supp_panel_e_dotplot <- function(res, base_size = NATURE_COMPOSITE_BASE_SIZE) {
  mk <- supp_marker_tables(res)
  sel <- mk$selection
  dot <- copy(mk$dot)
  types <- intersect(CELLTYPE_ORDER, unique(dot$cell_type))
  dot[, gene := factor(gene, levels = sel$gene)]
  dot[, cell_type := factor(cell_type, levels = rev(types))]
  bar <- data.table(gene = factor(sel$gene, levels = sel$gene), block = sel$cell_type, pos = seq_len(nrow(sel)))
  backfilled <- sel[source == "specificity_backfill", gene]
  x_lab <- ifelse(sel$gene %in% backfilled, paste0(sel$gene, "*"), sel$gene)
  block_labels <- c(stats::setNames("Epi-high", SUPP_EPI_TYPE), stats::setNames("Mal-high", SUPP_MAL_TYPE))
  epi_lab <- bar[block %in% names(block_labels), .(x = mean(pos), label = block_labels[[block[1]]]), by = block]

  p_bar <- ggplot(bar, aes(pos, 1, fill = block)) +
    geom_tile(height = 1) +
    annotate("text", x = epi_lab$x, y = 2.1, label = epi_lab$label, size = (base_size - 2.5) / .pt, vjust = 0) +
    scale_fill_manual(values = c(CELLTYPE_COLORS, stats::setNames(SUPP_EPI_SHARED_COLOR, SUPP_EPI_SHARED_LABEL)),
                      guide = "none") +
    scale_x_continuous(limits = c(0.5, nrow(bar) + 0.5), expand = c(0, 0)) +
    coord_cartesian(ylim = c(0.5, 3.6), clip = "off") +
    theme_void()
  p_dot <- ggplot(dot, aes(gene, cell_type)) +
    geom_point(aes(size = pct_units, colour = median_auc)) +
    scale_colour_gradientn(colours = c("grey92", "#FDD49E", "#FC8D59", "#B30000"), limits = c(0.5, 0.85),
                           oob = scales::squish, name = "Median AUC\n(type vs rest)",
                           guide = guide_colourbar(barheight = unit(28, "pt"), barwidth = unit(4, "pt"))) +
    scale_size_area(max_size = 2.6, limits = c(0, 100), breaks = c(25, 50, 100),
                    name = sprintf("%% units\nAUC > %.1f", SUPP_MARKER_DETECT_AUC)) +
    scale_x_discrete(labels = x_lab) +
    labs(x = NULL, y = NULL) +
    theme_nature_composite(base_size) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = base_size - 2, face = "italic"),
          axis.text.y = element_text(size = base_size - 1.5),
          panel.grid.major = element_line(colour = "grey95", linewidth = 0.2),
          legend.title = element_text(size = base_size - 1), legend.text = element_text(size = base_size - 2),
          legend.key.size = unit(6, "pt"), legend.box.spacing = unit(2, "pt"), plot.margin = margin(0, 2, 2, 2))
  wrap_plots(p_bar, p_dot, ncol = 1, heights = c(0.09, 1)) +
    plot_annotation(
      title = sprintf("Marker specificity across %d units (epithelial blocks: Epi vs Malignancy contrast; * = backfill)",
                      res$n_units),
      theme = theme(plot.title = element_text(face = "bold", size = base_size, hjust = 0.5))
    )
}
