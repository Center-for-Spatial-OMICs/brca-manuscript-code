# Figure 3 supplement panels a (QC flag) and b (nCount vs nFeature), one unit per Patient_Sample_Unified.
# Source: results/data_qc/cellmetadata_all_samples.parquet (all segmented cells, before QC filtering).
suppressPackageStartupMessages(library(arrow))
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/fig_03_supp/fig03_supp_common.R"))

SUPP_QC_PARQUET <- file.path(ROUND_6_ROOT, "results/data_qc/cellmetadata_all_samples.parquet")
SUPP_QC_N_BINS <- 50L

#' Per-unit QC counts and log10 2D bins; written to tables/ and reused on later runs unless force = TRUE.
supp_qc_tables <- function(force = FALSE) {
  dir.create(FIG03_SUPP_TABLES_DIR, recursive = TRUE, showWarnings = FALSE)
  flag_csv <- file.path(FIG03_SUPP_TABLES_DIR, "qc_flag_by_unit.csv")
  bins_csv <- file.path(FIG03_SUPP_TABLES_DIR, "qc_scatter_bins_by_unit.csv.gz")
  map_dt <- supp_unit_map()
  if (!force && file.exists(flag_csv) && file.exists(bins_csv)) {
    return(list(flag = fread(flag_csv), bins = fread(bins_csv), map = map_dt))
  }
  cells <- as.data.table(read_parquet(SUPP_QC_PARQUET, col_select = c("Samples", "qc", "nCount_RNA", "nFeature_RNA")))
  cells[, Sample := sub("\\.qs$", "", sub("^Sobj_", "", Samples))]
  cells <- merge(cells[, .(Sample, qc, nCount_RNA, nFeature_RNA)], map_dt[, .(Sample, Patient_Sample_Unified)],
                 by = "Sample")
  low <- cells$nCount_RNA < SUPP_QC_NCOUNT_MIN | cells$nFeature_RNA < SUPP_QC_NFEATURE_MIN
  stored_low <- cells$qc == "Low quality"
  if (!identical(low, stored_low)) {
    stop("Stored qc column disagrees with nCount_RNA < ", SUPP_QC_NCOUNT_MIN, " | nFeature_RNA < ",
         SUPP_QC_NFEATURE_MIN, " for ", sum(low != stored_low), " cells")
  }
  units_dt <- unique(map_dt[, .(Patient_Sample_Unified, GLP1_expo, Pre_post)])
  cores_dt <- map_dt[, .(n_cores = .N, Samples = paste(Sample, collapse = ";")), by = Patient_Sample_Unified]

  flag <- cells[, .(n_cells = .N, n_low = sum(qc == "Low quality")), by = Patient_Sample_Unified]
  flag[, `:=`(n_good = n_cells - n_low, pct_low = 100 * n_low / n_cells)]
  flag <- merge(merge(flag, units_dt, by = "Patient_Sample_Unified"), cores_dt, by = "Patient_Sample_Unified")
  fwrite(flag, flag_csv)

  lx <- log10(cells$nCount_RNA)
  ly <- log10(cells$nFeature_RNA)
  bx <- seq(0, ceiling(max(lx) * 10) / 10, length.out = SUPP_QC_N_BINS + 1L)
  by <- seq(0, ceiling(max(ly) * 10) / 10, length.out = SUPP_QC_N_BINS + 1L)
  cells[, `:=`(ix = findInterval(lx, bx, all.inside = TRUE), iy = findInterval(ly, by, all.inside = TRUE))]
  bins <- cells[, .(n = .N), by = .(Patient_Sample_Unified, ix, iy)]
  bins[, `:=`(x_lo = bx[ix], x_hi = bx[ix + 1L], y_lo = by[iy], y_hi = by[iy + 1L])]
  bins[, c("ix", "iy") := NULL]
  fwrite(bins, bins_csv)
  list(flag = flag, bins = bins, map = map_dt)
}

.supp_stratum_label <- function(expo, prepost) {
  factor(paste0(sub("GLP1-", "", expo), "\n", prepost),
         levels = c("Not-Exposed\nPre", "Not-Exposed\nPost", "Exposed\nPre", "Exposed\nPost"))
}

build_supp_panel_a_qc_flag <- function(qc, base_size = NATURE_COMPOSITE_BASE_SIZE) {
  flag <- copy(qc$flag)
  units <- supp_unit_levels(qc$map)
  flag[, Patient_Sample_Unified := factor(Patient_Sample_Unified, levels = rev(units))]
  flag[, stratum := .supp_stratum_label(GLP1_expo, Pre_post)]
  long <- melt(flag, id.vars = c("Patient_Sample_Unified", "stratum"), measure.vars = c("n_good", "n_low"),
               variable.name = "qc", value.name = "n")
  long[, qc := factor(ifelse(qc == "n_good", "Good quality", "Low quality"), levels = c("Low quality", "Good quality"))]
  x_max <- max(flag$n_cells) / 1e3
  ggplot(long, aes(x = n / 1e3, y = Patient_Sample_Unified, fill = qc)) +
    geom_col(width = 0.75) +
    geom_text(data = flag, aes(x = n_cells / 1e3, y = Patient_Sample_Unified, label = sprintf("%.1f%%", pct_low)),
              inherit.aes = FALSE, hjust = -0.15, size = (base_size - 1.5) / .pt) +
    facet_grid(rows = vars(stratum), scales = "free_y", space = "free_y", switch = "y") +
    scale_fill_manual(values = c("Good quality" = "gold", "Low quality" = "salmon"), name = NULL,
                      breaks = c("Good quality", "Low quality")) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.02)), limits = c(0, x_max * 1.28)) +
    labs(x = "Cells (thousands)", y = NULL,
         subtitle = sprintf("Low quality (%%): nCount_RNA < %d\nor nFeature_RNA < %d",
                            SUPP_QC_NCOUNT_MIN, SUPP_QC_NFEATURE_MIN)) +
    theme_nature_composite(base_size) +
    theme(axis.text.y = element_text(size = base_size - 2),
          strip.placement = "outside", strip.background = element_blank(),
          strip.text.y.left = element_text(size = base_size - 1.5, angle = 0, hjust = 1),
          panel.spacing.y = unit(2, "pt"),
          legend.position = "bottom", legend.key.size = unit(6, "pt"),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
          plot.title.position = "plot", plot.subtitle = element_text(size = base_size - 1, hjust = 0),
          plot.margin = margin(12, 4, 4, 4))
}

build_supp_panel_b_qc_scatter <- function(qc, base_size = NATURE_COMPOSITE_BASE_SIZE, ncol = 6L) {
  bins <- copy(qc$bins)
  bins[, Patient_Sample_Unified := factor(Patient_Sample_Unified, levels = supp_unit_levels(qc$map))]
  lx <- log10(SUPP_QC_NCOUNT_MIN)
  ly <- log10(SUPP_QC_NFEATURE_MIN)
  brk <- c(1, 2, 3, 4)
  ggplot(bins) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = ly, fill = "salmon", alpha = 0.15) +
    annotate("rect", xmin = -Inf, xmax = lx, ymin = ly, ymax = Inf, fill = "salmon", alpha = 0.15) +
    geom_rect(aes(xmin = x_lo, xmax = x_hi, ymin = y_lo, ymax = y_hi, fill = n)) +
    geom_vline(xintercept = lx, linetype = "dashed", linewidth = 0.25, colour = "firebrick") +
    geom_hline(yintercept = ly, linetype = "dashed", linewidth = 0.25, colour = "firebrick") +
    facet_wrap(~Patient_Sample_Unified, ncol = ncol) +
    scale_fill_gradient(low = "lightblue", high = "darkblue", trans = "log10", name = "Cells",
                        guide = guide_colourbar(barheight = unit(30, "pt"), barwidth = unit(4, "pt"))) +
    scale_x_continuous(breaks = brk, labels = function(b) parse(text = paste0("10^", b)), expand = c(0, 0)) +
    scale_y_continuous(breaks = brk, labels = function(b) parse(text = paste0("10^", b)), expand = c(0, 0)) +
    labs(x = "nCount_RNA", y = "nFeature_RNA",
         subtitle = sprintf("Dashed: nCount_RNA = %d, nFeature_RNA = %d (shaded = low quality)",
                            SUPP_QC_NCOUNT_MIN, SUPP_QC_NFEATURE_MIN)) +
    theme_nature_composite(base_size) +
    theme(strip.background = element_blank(), strip.text = element_text(size = base_size - 2.5, margin = margin(1, 0, 1, 0)),
          axis.text = element_text(size = base_size - 2.5), panel.spacing = unit(2, "pt"),
          axis.line = element_line(linewidth = 0.2), axis.ticks = element_line(linewidth = 0.2),
          legend.title = element_text(size = base_size - 1), legend.text = element_text(size = base_size - 2),
          legend.box.spacing = unit(2, "pt"),
          plot.subtitle = element_text(size = base_size - 1, hjust = 0))
}
