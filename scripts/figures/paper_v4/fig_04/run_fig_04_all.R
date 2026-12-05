#!/usr/bin/env Rscript
# Build Figure 4 (paper_v4): composite at the fig_04 root + panel_A ... panel_D folders (figure + tables).
# Output root: FIG04_OUTPUT_ROOT (default results/figures/paper_v4/fig_04).
# Panel b uses the cached spatial plots (fig_04/panel_B/cache); FORCE_SPATIAL=1 redraws them (slow).
PAPER_V4_SCRIPT_ROOT <- Sys.getenv(
  "PAPER_V4_SCRIPT_ROOT",
  unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v4")
)
source(file.path(PAPER_V4_SCRIPT_ROOT, "fig_04/assemble_figure_04.R"))

assemble_figure_04()
message("\nDone.")
