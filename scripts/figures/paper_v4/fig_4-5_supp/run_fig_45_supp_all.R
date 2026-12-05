#!/usr/bin/env Rscript
# Build Supplementary Figure 4-5 (paper_v4): composite at the fig_4-5_supp root + panel_A ... panel_F folders.
# Output root: FIG45_SUPP_OUTPUT_ROOT (default results/figures/paper_v4/fig_4-5_supp).
# Panels c-f are re-rendered from the CN interface map pickles with the SPACEc Python (spacec_MM env).
PAPER_V4_SCRIPT_ROOT <- Sys.getenv(
  "PAPER_V4_SCRIPT_ROOT",
  unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v4")
)
source(file.path(PAPER_V4_SCRIPT_ROOT, "fig_4-5_supp/assemble_figure_45_supp.R"))

assemble_figure_45_supp()
message("\nDone.")
