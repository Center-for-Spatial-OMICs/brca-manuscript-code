# Canonical paths and cohort filters for paper_v3 figure scripts.
# Source from wrappers under scripts/figures/paper_v3/fig_*/ .

ROUND_6_ROOT <- Sys.getenv("BRCA_GLP1_ROOT", ".")

PAPER_V3_SCRIPTS_DIR <- file.path(ROUND_6_ROOT, "scripts/figures/paper_v3")
PAPER_V3_FIGURES_ROOT <- file.path(ROUND_6_ROOT, "results/figures/paper_v3")
PAPER_V3_SAMPLE_UNIT_DIR <- file.path(PAPER_V3_FIGURES_ROOT, "sample_unit")

SAMPLE_METADATA_CSV <- file.path(
  ROUND_6_ROOT,
  "metadata/in_use/sample_metadata_20260812.csv"
)

CURRENT_CELLMETADATA_PARQUET <- file.path(
  ROUND_6_ROOT,
  "results/current_cellmetadata/cellmetadata.parquet"
)

PAPER_SAMPLE_UNIT_PART <- file.path(
  ROUND_6_ROOT,
  "results/current_cellmetadata/parts/cellmetadata__paper_sample_unit.parquet"
)

# Paper cohort defaults (match README and querying_sample_metadata rule).
PAPER_SAMPLES_TO_EXCLUDE <- c("Core_3975_slide1")
PAPER_COHORT_USED_IN_PAPER <- "Yes"

PAPER_V3_FIG_DIRS <- list(
  fig_03 = file.path(PAPER_V3_FIGURES_ROOT, "fig_03"),
  fig_04 = file.path(PAPER_V3_FIGURES_ROOT, "fig_04"),
  fig_05 = file.path(PAPER_V3_FIGURES_ROOT, "fig_05"),
  # Previous Post-treatment Figure 5 (superseded by fig_prepost_combined).
  fig_05_legacy = file.path(PAPER_V3_FIGURES_ROOT, "fig_05", "outdated", "post_v1"),
  fig_prepost_combined = file.path(PAPER_V3_FIGURES_ROOT, "fig_prepost_combined")
)

PAPER_SPLIT_OBJECTS_DIR <- file.path(
  ROUND_6_ROOT,
  "results/organize_objects/Split_objects"
)

# Not in paper cohort (Used_in_paper == No): Her2 control (3975); failed CosMx (8059, not in base parquet).
PAPER_CORES_NOT_IN_PAPER <- c("Core_3975_slide1", "Core_8059_slide1")

#' Paper map cores that have Sobj_*.qs (after exclude list).
paper_cohort_core_ids_with_objects <- function(metadata = NULL) {
  map_path <- file.path(PAPER_V3_SAMPLE_UNIT_DIR, "patient_sample_unified_map.csv")
  map_dt <- unique(data.table::fread(map_path), by = "Sample_ID_use")
  ids <- map_dt$Sample_ID_use
  ids <- ids[!ids %in% PAPER_SAMPLES_TO_EXCLUDE]
  helpers <- file.path(ROUND_6_ROOT, "scripts/utils/load_sample_helpers.R")
  source(helpers, local = TRUE)
  available <- names(
    discover_sample_files(qs_dir = PAPER_SPLIT_OBJECTS_DIR, metadata = metadata)
  )
  missing <- setdiff(ids, available)
  if (length(missing) > 0L) {
    message(
      "Paper cohort cores without Sobj .qs (skipped): ",
      paste(missing, collapse = ", ")
    )
  }
  intersect(ids, available)
}
