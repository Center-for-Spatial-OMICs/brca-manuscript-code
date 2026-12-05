# CN interface pre/post heatmaps (v2_with_C only).
PREPOST_SCRIPT_ROOT <- Sys.getenv(
  "PREPOST_SCRIPT_ROOT",
  unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3")
)
source(file.path(PREPOST_SCRIPT_ROOT, "paper_v3_config.R"))
source(file.path(PREPOST_SCRIPT_ROOT, "fig_prepost_combined/shared/cn_interface_prepost_heatmap.R"))

build_panel_c_prepost <- function() {
  pre_inp <- file.path(
    ROUND_6_ROOT,
    "results/figures/cn_interface_niche/pre/reproduce_plot/cn_interface_niche_plot_input.rds"
  )
  post_inp <- file.path(
    ROUND_6_ROOT,
    "results/figures/cn_interface_niche/post/reproduce_plot/cn_interface_niche_plot_input.rds"
  )
  if (!file.exists(pre_inp) || !file.exists(post_inp)) {
    stop(
      "Missing cn_interface reproduce_plot RDS. ",
      "Run cn_interface_niche_figures.R for Pre and Post."
    )
  }
  inp_pre <- readRDS(pre_inp)
  inp_post <- readRDS(post_inp)
  cn_interface_prepost_heatmap(
    table_pre = inp_pre$table_from_plot,
    table_post = inp_post$table_from_plot,
    cn_label_by_id = inp_pre$cn_label_by_id,
    niche_colors = inp_pre$niche_colors
  )
}
