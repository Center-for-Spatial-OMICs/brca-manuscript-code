#!/usr/bin/env Rscript
# Build the supplementary spatial maps (paper_v4): one composite per page at the fig_supp root + panel_A, panel_B.
# Output root: FIG_SUPP_OUTPUT_ROOT (default results/figures/paper_v4/fig_supp).
PAPER_V4_SCRIPT_ROOT <- Sys.getenv(
  "PAPER_V4_SCRIPT_ROOT",
  unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v4")
)
source(file.path(PAPER_V4_SCRIPT_ROOT, "fig_supp/assemble_figure_supp.R"))

assemble_figure_supp()
message("\nDone.")
