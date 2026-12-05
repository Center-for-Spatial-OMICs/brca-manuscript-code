# Side-by-side Pre | Post niche proportion boxplots with matched y-axis.
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/paper_v3_config.R"))
PREPOST_SCRIPT_ROOT <- Sys.getenv(
  "PREPOST_SCRIPT_ROOT",
  unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3")
)
source(file.path(PREPOST_SCRIPT_ROOT, "fig_prepost_combined/shared/nature_composite_theme.R"))
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/utils/spatial_vis_helpers.R"))
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/utils/utils.R"))

.panel_a_pretty_niche <- function(x) {
  x <- sub("_env$", "", x)
  x <- sub("MacrophageFibroblast", "Macrophage/Fibroblast", x, fixed = TRUE)
  gsub("_", " ", x, fixed = TRUE)
}

.panel_a_pretty_expo <- function(x) {
  sub("^GLP1-", "", x)
}

.panel_a_box_plot <- function(df, title, annotations, niche_fill_colors,
                              niche_label_levels, expo_levels, dodge_width,
                              base_size, text_pt = 5.5) {
  df$comparison_group <- factor(df$comparison_group, levels = expo_levels)
  df$niche_label <- factor(df$niche_label, levels = niche_label_levels)
  dodge <- position_dodge(width = dodge_width)

  p <- ggplot(
    df,
    aes(x = .data$comparison_group, y = .data$cell_prop, fill = .data$niche_label)
  ) +
    geom_boxplot(
      outlier.shape = NA, alpha = 0.55, width = 0.7 * dodge_width,
      linewidth = 0.3, position = dodge
    ) +
    geom_point(
      position = position_jitterdodge(jitter.width = 0.1, dodge.width = dodge_width, seed = 1),
      size = 1.1, shape = 21, stroke = 0.2, colour = "black",
      show.legend = FALSE
    ) +
    labs(title = title, x = NULL, y = "Niche proportion") +
    theme_nature_composite(base_size)

  segs <- annotations$segments
  labs_df <- annotations$labels
  if (nrow(segs) > 0L) {
    p <- p +
      geom_segment(
        data = segs,
        aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend,
            linetype = .data$linetype),
        inherit.aes = FALSE, linewidth = 0.3, colour = "black"
      ) +
      scale_linetype_identity()
  }
  if (nrow(labs_df) > 0L) {
    p <- p +
      geom_text(
        data = labs_df,
        aes(x = .data$x, y = .data$y, label = .data$label),
        inherit.aes = FALSE, size = text_pt / .pt, vjust = 0, colour = "black"
      )
  }
  y_top <- max(c(df$cell_prop, labs_df$y, segs$y, annotations$y_expand_top), na.rm = TRUE)
  attr(p, "y_top") <- if (is.finite(y_top)) y_top * 1.05 else 1
  p
}

build_panel_a_prepost <- function(base_size = 6) {
  pre_rds <- file.path(
    ROUND_6_ROOT,
    "results/figures/cell_anno_prop_stats/combined_niche_within_between_stats_prepost/pre/combined_niche_stats_plot_input.rds"
  )
  post_rds <- file.path(
    ROUND_6_ROOT,
    "results/figures/cell_anno_prop_stats/combined_niche_within_between_stats_prepost/post/combined_niche_stats_plot_input.rds"
  )
  if (!file.exists(pre_rds) || !file.exists(post_rds)) {
    stop("Missing niche stats RDS. Run cell_anno_prop_stats_combined_stats_prepost.R")
  }

  niche_id_to_label <- function(x) {
    unname(CN_LABEL_BY_ID[as.character(x)])
  }

  theme_prop <- function() {
    theme_nature_composite(base_size)
  }

  make_one <- function(inp, time_label) {
    annotations <- build_combined_within_between_annotations(
      df = inp$df_plot,
      positions_df = inp$positions_df,
      within_omnibus = inp$within_omnibus,
      within_pairwise = inp$within_pairwise,
      between_arm = inp$between_arm,
      niche_id_to_label_fn = niche_id_to_label,
      composition_col = inp$annotation_col,
      pairwise_p_threshold = inp$pairwise_p_threshold,
      between_p_threshold = inp$between_p_threshold,
      omnibus_p_threshold = inp$omnibus_p_threshold,
      dodge_width = inp$dodge_width
    )
    p <- .panel_a_box_plot(
      df = inp$df_plot,
      title = time_label,
      annotations = annotations,
      niche_fill_colors = inp$niche_fill_colors,
      niche_label_levels = inp$niche_label_levels,
      expo_levels = inp$expo_levels,
      dodge_width = inp$dodge_width,
      base_size = base_size
    )
    list(p = p, inp = inp)
  }

  pre <- make_one(readRDS(pre_rds), "Pre")
  post <- make_one(readRDS(post_rds), "Post")

  y_top <- max(attr(pre$p, "y_top"), attr(post$p, "y_top"), na.rm = TRUE)

  finish <- function(obj, show_x_text) {
    inp <- obj$inp
    fill_vals <- inp$niche_fill_colors
    suppressMessages(
      obj$p +
        coord_cartesian(ylim = c(0, y_top), clip = "off") +
        scale_x_discrete(labels = .panel_a_pretty_expo) +
        scale_y_continuous(
          breaks = seq(0, 1, by = 0.25),
          labels = scales::percent_format(accuracy = 1),
          expand = expansion(mult = c(0.05, 0.08))
        ) +
        scale_fill_manual(
          values = fill_vals,
          name = "Niche",
          drop = FALSE,
          labels = .panel_a_pretty_niche
        ) +
        theme(
          plot.title = element_text(size = base_size + 1, face = "bold", hjust = 0.5),
          axis.text.x = if (isTRUE(show_x_text)) {
            element_text(angle = 0, hjust = 0.5, size = base_size)
          } else {
            element_blank()
          },
          axis.title.y = element_text(size = base_size),
          legend.position = "bottom",
          legend.title = element_text(size = base_size, face = "bold"),
          legend.text = element_text(size = 5.5),
          legend.key.size = grid::unit(0.25, "cm"),
          plot.margin = margin(1, 3, 1, 2, unit = "pt")
        ) +
        guides(fill = guide_legend(ncol = 2, title.position = "top"))
    )
  }

  patchwork::wrap_plots(
    finish(pre, FALSE),
    finish(post, TRUE),
    ncol = 1,
    guides = "collect"
  ) &
    theme(legend.position = "bottom")
}
