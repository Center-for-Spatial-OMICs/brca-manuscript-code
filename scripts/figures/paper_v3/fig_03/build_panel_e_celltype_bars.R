# Figure 3 panel E: 100% stacked cell-type bars, GLP1-Not-Exposed vs GLP1-Exposed (all cells; GLP1R+ cells).
# Plotting only; run_panel_E_unified_glp1r_bars.R computes tables/proportion_by_exposure.csv from cell metadata.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/utils/spatial_vis_helpers.R"))

PANEL_E_EXPO_LEVELS <- c("GLP1-Not-Exposed", "GLP1-Exposed")
PANEL_E_SUBSET_TITLES <- c(all = "All cells", GLP1R_pos = "GLP1R+")

panel_e_proportion_plot <- function(df, title, show_legend = FALSE, base_size = 12) {
  df <- as.data.frame(df)
  df$GLP1_expo <- factor(df$GLP1_expo, levels = PANEL_E_EXPO_LEVELS)
  df$Inst_Celltype <- factor(df$Inst_Celltype, levels = CELLTYPE_ORDER)
  ggplot(df, aes(x = GLP1_expo, y = proportion, fill = Inst_Celltype)) +
    geom_col(position = "fill", width = 0.72) +
    scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), expand = c(0, 0)) +
    scale_fill_manual(values = CELLTYPE_COLORS, name = "Cell type", drop = FALSE) +
    labs(title = title, x = NULL, y = "Cell proportion") +
    theme_classic(base_size = base_size) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0.5),
      legend.position = if (isTRUE(show_legend)) "right" else "none"
    )
}

#' Two stacked subplots (all cells over GLP1R+), legend on the bottom subplot.
build_panel_e_celltype_bars <- function(prop_tab, base_size = 12, legend_key_pt = NULL) {
  prop_tab <- as.data.table(prop_tab)
  plots <- lapply(names(PANEL_E_SUBSET_TITLES), function(s) {
    d <- prop_tab[subset == s]
    if (!nrow(d)) stop("No rows for subset ", s)
    panel_e_proportion_plot(d, PANEL_E_SUBSET_TITLES[[s]], show_legend = s == "GLP1R_pos", base_size = base_size)
  })
  p <- plots[[1]] / plots[[2]]
  if (!is.null(legend_key_pt)) {
    p <- p & theme(legend.key.size = unit(legend_key_pt, "pt"))
  }
  p
}

build_panel_e_from_table <- function(csv, ...) {
  build_panel_e_celltype_bars(fread(csv), ...)
}
