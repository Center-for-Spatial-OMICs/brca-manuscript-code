# Figure 3 panel A: cohort sankey with one flow per Patient_Sample_Unified (patient x timepoint).
# Same palettes, axes and label-fit loop as scripts/figures/cohort_sankeyplot.R; cores sharing a
# Patient_Sample_Unified are collapsed into one flow (30 cores -> 27 unified samples).
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(ggalluvial)
  library(arrow)
})
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/paper_v3_config.R"))
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/shared/paper_v3_plot_helpers.R"))

SANKEY_BASE_PARQUET <- file.path(ROUND_6_ROOT, "results/current_cellmetadata/parts/cellmetadata__base.parquet")
SANKEY_UNIFIED_MAP <- file.path(PAPER_V3_SAMPLE_UNIT_DIR, "patient_sample_unified_map.csv")
SANKEY_N_CORES <- 30L

#' One row per Patient_Sample_Unified with exposure, timepoint, RCB, n_cores and member cores.
sankey_unified_metadata <- function() {
  cores <- unique(as.data.table(arrow::read_parquet(SANKEY_BASE_PARQUET, col_select = "Samples")))
  clinical <- unique(fread(SAMPLE_METADATA_CSV), by = "Sample_ID_use")
  if ("Unnamed: 0" %in% names(clinical)) clinical[, `Unnamed: 0` := NULL]
  meta <- merge(cores, clinical, by.x = "Samples", by.y = "Sample_ID_use", all.x = TRUE)
  if (anyNA(meta$Patient_ID)) stop("Missing clinical metadata for: ", paste(meta[is.na(Patient_ID), Samples], collapse = ", "))
  if (nrow(meta) != SANKEY_N_CORES) stop("Expected ", SANKEY_N_CORES, " cores, got ", nrow(meta))

  meta[, GLP1_expo := dplyr::recode(trimws(as.character(Patient_details_drug)),
    "DPP4i exposed" = "GLP1-Exposed", "GLP1 exposed" = "GLP1-Exposed",
    "Not exposed" = "GLP1-Not-Exposed", "Not exposed (match control group)" = "GLP1-Not-Exposed",
    .default = NA_character_)]
  if (anyNA(meta$GLP1_expo)) stop("Unmapped Patient_details_drug values.")
  pp <- tolower(trimws(as.character(meta$Pre_post)))
  pp[pp == "pre (2nd foci)"] <- "pre"
  meta[, Pre_post := dplyr::recode(pp, pre = "Pre-chemotherapy", post = "Post-chemotherapy", .default = NA_character_)]
  if (anyNA(meta$Pre_post)) stop("Unmapped Pre_post values.")
  meta[, RCB := as.character(RCB_ResidualCancerBurdenScore)]

  map <- fread(SANKEY_UNIFIED_MAP)
  setnames(map, make.unique(names(map)))
  map <- unique(map[, .(Samples = Sample_ID_use, Patient_Sample_Unified)])
  meta <- merge(meta, map, by = "Samples", all.x = TRUE)
  if (anyNA(meta$Patient_Sample_Unified)) {
    stop("Cores without Patient_Sample_Unified: ", paste(meta[is.na(Patient_Sample_Unified), Samples], collapse = ", "))
  }

  bad <- meta[, .(n = max(uniqueN(Patient_ID), uniqueN(Pre_post), uniqueN(GLP1_expo), uniqueN(RCB))),
              by = Patient_Sample_Unified][n > 1L]
  if (nrow(bad)) stop("Inconsistent clinical labels within: ", paste(bad$Patient_Sample_Unified, collapse = ", "))

  meta[, .(Patient_ID = Patient_ID[1], Pre_post = Pre_post[1], GLP1_expo = GLP1_expo[1], RCB = RCB[1],
           n_cores = .N, Samples = paste(sort(Samples), collapse = ";")), by = Patient_Sample_Unified]
}

#' Sankey ggplot sized for fig_w x fig_h inches; stratum labels use the largest font in fontsize_grid that fits.
build_panel_a_sankey_unified <- function(units = sankey_unified_metadata(), fig_w = 12, fig_h = 6,
                                         ref_fontsize = 10, fontsize_grid = seq(9, 5, by = -0.25),
                                         base_size = 11, axis_title_pt = 12.8, x_expand = 0.65) {
  d <- as.data.frame(units)
  exposed <- sort(unique(d$Patient_ID[d$GLP1_expo == "GLP1-Exposed"]))
  not_exposed <- sort(unique(d$Patient_ID[d$GLP1_expo == "GLP1-Not-Exposed"]))
  pt <- setNames(paste0("Pt. ", sub("^patient_", "", c(exposed, not_exposed))), c(exposed, not_exposed))
  pal <- c(
    setNames(grDevices::colorRampPalette(c("#FEE0D2", "#FCBBA1", "#FC9272", "#FB6A4A", "#EF3B2C", "#CB181D", "#A50F15"))(
      max(length(exposed), 1L)), pt[exposed]),
    setNames(grDevices::colorRampPalette(c("#DEEBF7", "#C6DBEF", "#9ECAE1", "#6BAED6", "#4292C6", "#2171B5", "#08519C"))(
      max(length(not_exposed), 1L)), pt[not_exposed])
  )
  d$Patient_ID <- factor(unname(pt[d$Patient_ID]), levels = unname(pt))
  d$Pre_post <- factor(d$Pre_post, levels = c("Post-chemotherapy", "Pre-chemotherapy"))
  d$GLP1_expo <- factor(d$GLP1_expo, levels = c("GLP1-Exposed", "GLP1-Not-Exposed"))
  d$RCB <- factor(d$RCB, levels = c("0", "1", "2", "3"))

  x_limits <- c("Patient_ID", "Pre_post", "GLP1_expo", "RCB")
  rotated_axes <- c(2, 3)
  pad_x_in <- 0.045
  pad_y_in <- 0.012
  sankey_theme <- theme_minimal(base_size = base_size) +
    theme(panel.grid = element_blank(), axis.text = element_blank(), axis.title = element_blank(),
          axis.ticks = element_blank(), plot.margin = margin(4, 8, 4, 8),
          legend.key.size = unit(base_size * 0.9, "pt"))
  base_plot <- function(width) {
    ggplot(d, aes(axis1 = Patient_ID, axis2 = Pre_post, axis3 = GLP1_expo, axis4 = RCB)) +
      geom_alluvium(aes(fill = Patient_ID), width = width) +
      geom_stratum(width = width, fill = "white", color = "black", linewidth = 0.3) +
      scale_fill_manual(values = pal, name = "Patient ID") +
      scale_x_discrete(limits = x_limits, expand = expansion(add = c(x_expand, x_expand))) +
      sankey_theme +
      guides(fill = guide_legend(ncol = 2))
  }

  draft <- base_plot(1 / 10)
  strata <- layer_data(draft, 2)
  pp <- ggplot_build(draft)$layout$panel_params[[1]]
  x_span <- diff(pp$x.range)
  y_span <- diff(pp$y.range)
  pdf(file = NULL, width = fig_w, height = fig_h)
  g <- ggplotGrob(draft)
  panel_w_in <- fig_w - sum(grid::convertWidth(g$widths, "in", valueOnly = TRUE))
  panel_h_in <- fig_h - sum(grid::convertHeight(g$heights, "in", valueOnly = TRUE))
  labs_df <- data.frame(x = strata$x, label = as.character(strata$stratum), ymin = strata$ymin, ymax = strata$ymax)
  labs_df$angle <- ifelse(labs_df$x %in% rotated_axes, 90, 0)
  labs_df$y <- (labs_df$ymin + labs_df$ymax) / 2
  labs_df$box_h_in <- (labs_df$ymax - labs_df$ymin) * (panel_h_in / y_span)
  tg <- lapply(labs_df$label, function(s) grid::textGrob(s, gp = grid::gpar(fontsize = ref_fontsize)))
  labs_df$text_w_in <- vapply(tg, function(x) grid::convertWidth(grid::grobWidth(x), "in", valueOnly = TRUE), numeric(1))
  labs_df$text_h_in <- vapply(tg, function(x) grid::convertHeight(grid::grobHeight(x), "in", valueOnly = TRUE), numeric(1))
  dev.off()

  in_per_x <- panel_w_in / x_span
  label_fontsize <- NA_real_
  stratum_width <- NA_real_
  for (candidate in fontsize_grid) {
    s <- candidate / ref_fontsize
    along <- ifelse(labs_df$angle == 90, labs_df$text_w_in, labs_df$text_h_in) * s
    across <- ifelse(labs_df$angle == 90, labs_df$text_h_in, labs_df$text_w_in) * s
    if (any(along + 2 * pad_y_in > labs_df$box_h_in)) next
    cand_w <- (max(across) + 2 * pad_x_in) / in_per_x
    if (cand_w > 0.45) next
    label_fontsize <- candidate
    stratum_width <- cand_w
    break
  }
  if (is.na(label_fontsize)) stop("No font size fits every stratum at ", fig_w, " x ", fig_h, " in.")

  y_mid <- nrow(d) / 2
  p <- base_plot(stratum_width) +
    geom_text(data = labs_df, aes(x = x, y = y, label = label, angle = angle),
              size = label_fontsize / .pt, inherit.aes = FALSE) +
    annotate("text", x = 1.1 - x_expand, y = y_mid, label = "Patient ID", angle = 90,
             size = axis_title_pt / .pt, fontface = "bold") +
    annotate("text", x = 3.9 + x_expand, y = y_mid, label = "Treatment Response (RCB)", angle = 90,
             size = axis_title_pt / .pt, fontface = "bold") +
    coord_cartesian(clip = "off")
  attr(p, "sankey_fit") <- list(label_fontsize = label_fontsize, stratum_width = stratum_width,
                                n_flows = nrow(d), n_cores = sum(units$n_cores))
  p
}

#' Plot table: one row per Patient_Sample_Unified (flow) with its strata, n_cores and member cores.
sankey_unified_table <- function(units = sankey_unified_metadata()) {
  tab <- copy(as.data.table(units))
  setnames(tab, "GLP1_expo", "Patient_details_drug_2")
  tab[, Patient_ID := paste0("Pt. ", sub("^patient_", "", Patient_ID))]
  setcolorder(tab, c("Patient_Sample_Unified", "Patient_ID", "Pre_post", "Patient_details_drug_2", "RCB", "n_cores", "Samples"))
  setorder(tab, Patient_Sample_Unified)
  tab[]
}

#' Standalone (large-format) panel outputs: figure.{pdf,png}, tables/table_from_plot.csv, QUERY.txt.
#' The paper_v4 composite does not use this; assemble_figure_03.R writes panel_A at composite size.
write_panel_a_sankey_unified <- function(panel_dir, units = sankey_unified_metadata(), fig_w = 12, fig_h = 6) {
  dir.create(file.path(panel_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
  p <- build_panel_a_sankey_unified(units, fig_w = fig_w, fig_h = fig_h)
  grDevices::cairo_pdf(file.path(panel_dir, "figure.pdf"), width = fig_w, height = fig_h)
  print(p)
  dev.off()
  ggsave(file.path(panel_dir, "figure.png"), p, width = fig_w, height = fig_h, dpi = 300, bg = "white")

  fwrite(sankey_unified_table(units), file.path(panel_dir, "tables", "table_from_plot.csv"))

  fit <- attr(p, "sankey_fit")
  writeLines(paper_display_path(c(
    "Panel: fig_03 panel A, cohort sankey (one flow per Patient_Sample_Unified)",
    "Script: scripts/figures/paper_v3/fig_03/build_panel_a_sankey_unified.R",
    paste0("Unified samples (flows): ", fit$n_flows, " from ", fit$n_cores, " cores"),
    paste0("Unified-sample map: ", SANKEY_UNIFIED_MAP),
    paste0("Clinical metadata: ", SAMPLE_METADATA_CSV),
    paste0("Size: ", fig_w, " x ", fig_h, " in; stratum label font ", fit$label_fontsize, " pt"),
    paste0("Generated: ", format(Sys.time(), tz = "UTC", usetz = TRUE))
  )), file.path(panel_dir, "QUERY.txt"))
  invisible(p)
}
