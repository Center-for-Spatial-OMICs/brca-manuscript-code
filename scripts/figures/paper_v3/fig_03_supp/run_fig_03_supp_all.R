#!/usr/bin/env Rscript
# Build the Figure 3 supplement (paper_v4) under FIG03_SUPP_OUTPUT_ROOT (default results/figures/paper_v4/fig_03_supp):
# draft/page_1 (a-e), draft/page_2 (f-i), draft/tables (cache), then the final one-page figure (a-e) with
# panel_A ... panel_E at the root. FORCE_TABLES=1 recomputes cached QC / replication tables.
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/fig_03_supp/assemble_figure_03_supp.R"))

assemble_figure_03_supp()
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/fig_03_supp/assemble_figure_03_supp_finalized.R"))
assemble_figure_03_supp_finalized()
message("\nDone.")
