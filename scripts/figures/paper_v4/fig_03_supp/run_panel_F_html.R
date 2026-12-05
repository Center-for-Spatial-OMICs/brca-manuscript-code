#!/usr/bin/env Rscript
# Rebuild only panel_F/interactive.html of Supplementary Figure 3 (paper_v4) from the cached panel_F tables
# (seconds). FORCE_TABLES=1 recounts the tables from the cell metadata first (about 1 min).
PAPER_V4_SCRIPT_ROOT <- Sys.getenv(
  "PAPER_V4_SCRIPT_ROOT",
  unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v4")
)
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/fig_03_supp/fig03_supp_common.R"))
source(file.path(PAPER_V4_SCRIPT_ROOT, "fig_03_supp/fig03s_glp1r_common.R"))
source(file.path(PAPER_V4_SCRIPT_ROOT, "fig_03_supp/build_malig_glp1r_html.R"))

build_malig_glp1r_html()
message("\nDone.")
