# Shared paths, cohort map and styling for the Figure 3 supplement (paper_v4/fig_03_supp).
# Every panel is reported at the 27 Patient_Sample_Unified level (30 paper cores; Core_3975_slide1 excluded).
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
FIG03_SUPP_SCRIPT_DIR <- file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3")
source(file.path(FIG03_SUPP_SCRIPT_DIR, "paper_v3_config.R"))
source(file.path(FIG03_SUPP_SCRIPT_DIR, "shared/paper_v3_plot_helpers.R"))
source(file.path(FIG03_SUPP_SCRIPT_DIR, "fig_prepost_combined/shared/nature_composite_theme.R"))
source(file.path(ROUND_6_ROOT, "scripts/utils/spatial_vis_helpers.R"))

PAPER_V4_FIGURES_ROOT <- file.path(ROUND_6_ROOT, "results/figures/paper_v4")
FIG03_SUPP_OUTPUT_ROOT <- Sys.getenv("FIG03_SUPP_OUTPUT_ROOT",
                                     unset = file.path(PAPER_V4_FIGURES_ROOT, "fig_03_supp"))
# Final one-page figure: composite + panel_A ... panel_E at FIG03_SUPP_OUTPUT_ROOT.
# Draft pages (a-i), their staging PNGs, the cached tables and the legacy staged assets live under draft/.
FIG03_SUPP_DRAFT_ROOT <- file.path(FIG03_SUPP_OUTPUT_ROOT, "draft")
FIG03_SUPP_TABLES_DIR <- file.path(FIG03_SUPP_DRAFT_ROOT, "tables")
FIG03_SUPP_PARTS_DIR <- file.path(ROUND_6_ROOT, "results/current_cellmetadata/parts")

SUPP_EXPO_LEVELS <- c("GLP1-Not-Exposed", "GLP1-Exposed")
SUPP_PREPOST_LEVELS <- c("Pre", "Post")
SUPP_EXPO_COLORS <- c("GLP1-Not-Exposed" = "#7f7f7f", "GLP1-Exposed" = "#C9A227")
SUPP_QC_NCOUNT_MIN <- 60
SUPP_QC_NFEATURE_MIN <- 30

#' Paper cores -> Patient_Sample_Unified, with exposure and timepoint; units ordered by exposure, Pre/Post, patient.
supp_unit_map <- function() {
  map_dt <- unique(fread(file.path(PAPER_V3_SAMPLE_UNIT_DIR, "patient_sample_unified_map.csv")),
                   by = "Sample_ID_use")
  map_dt <- map_dt[Used_in_paper == PAPER_COHORT_USED_IN_PAPER & !Sample_ID_use %in% PAPER_SAMPLES_TO_EXCLUDE]
  map_dt <- map_dt[, .(Sample = Sample_ID_use, Patient_Sample_Unified, Patient_ID, Pre_post,
                       GLP1_expo = ifelse(Patient_details_drug_2 == "Exposed", "GLP1-Exposed", "GLP1-Not-Exposed"))]
  map_dt[, patient_num := as.integer(sub("patient_", "", Patient_ID))]
  setorderv(map_dt, c("GLP1_expo", "Pre_post", "patient_num"), order = c(-1L, -1L, 1L))
  map_dt[, Patient_Sample_Unified := factor(Patient_Sample_Unified, levels = unique(Patient_Sample_Unified))]
  map_dt[, GLP1_expo := factor(GLP1_expo, levels = SUPP_EXPO_LEVELS)]
  map_dt[, Pre_post := factor(Pre_post, levels = SUPP_PREPOST_LEVELS)]
  map_dt[, patient_num := NULL]
  map_dt[]
}

supp_unit_levels <- function(map_dt = supp_unit_map()) levels(map_dt$Patient_Sample_Unified)

# Same assignment as scripts/UMAP/03_save_part_and_plot.py: tab20 + tab20b over units sorted by patient number.
supp_unit_colors <- function(units) {
  pal <- c("#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78", "#2ca02c", "#98df8a", "#d62728", "#ff9896",
           "#9467bd", "#c5b0d5", "#8c564b", "#c49c94", "#e377c2", "#f7b6d2", "#7f7f7f", "#c7c7c7",
           "#bcbd22", "#dbdb8d", "#17becf", "#9edae5",
           "#393b79", "#5254a3", "#6b6ecf", "#9c9ede", "#637939", "#8ca252", "#b5cf6b", "#cedb9c",
           "#8c6d31", "#bd9e39", "#e7ba52", "#e7cb94", "#843c39", "#ad494a", "#d6616b", "#e7969c")
  units <- as.character(units)
  sorted <- units[order(as.integer(sub("^patient_(\\d+)__.*", "\\1", units)), units, method = "radix")]
  stats::setNames(pal[seq_along(sorted)], sorted)[units]
}

supp_relabel_celltype <- function(x) {
  x[x %in% c("Neutrophil", "Epithelial_Maligancy_Adj")] <- "Epithelial_Malignancy_Adj"
  x
}

#' Folder under draft/ (created if needed).
supp_dir <- function(...) {
  d <- file.path(FIG03_SUPP_DRAFT_ROOT, ...)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}
