#!/usr/bin/env Rscript
# Build Figure 5 (paper_v4, GLP1R+ association): composite at the fig_05 root + panel_A ... panel_E folders.
# Output root: FIG05_OUTPUT_ROOT (default results/figures/paper_v4/fig_05).
# Panel a uses the cached spatial plots (fig_05/panel_A/cache); FORCE_SPATIAL=1 redraws them (slow).
PAPER_V4_SCRIPT_ROOT <- Sys.getenv(
  "PAPER_V4_SCRIPT_ROOT",
  unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v4")
)
source(file.path(PAPER_V4_SCRIPT_ROOT, "fig_05/assemble_figure_05.R"))

required <- file.path(FIG05_GLP1R_RESULTS, c(
  "panel_F/tables/composition_celltype.csv",
  "panel_F/tables/composition_niche.csv",
  "panel_G/tables/association_stats.csv",
  "tables/unit_level_metrics.csv",
  "progression/fig1_overall/tables/unit_values.csv",
  "progression/fig1_overall/tables/contrasts.csv",
  "progression/fig2_celltype_niche/tables/tile_stats.csv"
))
missing <- required[!file.exists(required)]
if (length(missing) > 0L) {
  stop(
    "Missing GLP1R tables (run scripts/GLP1R/glp1r_association_panels.R then ",
    "glp1r_progression_panels.R):\n", paste(paper_display_path(missing), collapse = "\n")
  )
}

assemble_figure_05()
message("\nDone.")
