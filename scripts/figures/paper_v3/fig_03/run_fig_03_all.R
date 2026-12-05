#!/usr/bin/env Rscript
# Build Figure 3 (paper_v4): one-page composite at the fig_03 root + panel_A ... panel_E folders.
# Output root: FIG03_OUTPUT_ROOT (default results/figures/paper_v4/fig_03).
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/fig_03/assemble_figure_03.R"))

assemble_figure_03()
message("\nDone.")
