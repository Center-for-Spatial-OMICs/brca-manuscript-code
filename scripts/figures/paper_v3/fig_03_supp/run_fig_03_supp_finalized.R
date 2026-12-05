#!/usr/bin/env Rscript
# Build the final one-page Figure 3 supplement (paper_v4/fig_03_supp: composite + panel_A ... panel_E) from the
# cached tables in fig_03_supp/draft/tables (written by run_fig_03_supp_all.R).
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/fig_03_supp/assemble_figure_03_supp_finalized.R"))

assemble_figure_03_supp_finalized()
message("\nDone.")
