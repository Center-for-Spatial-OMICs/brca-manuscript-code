# Figure 5 panel c: GLP1R+ % per sample (Patient_Sample_Unified) by Pre/Post x exposure,
# with binomial GLMM odds ratios / BH q for the four group contrasts.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
FIG05_SCRIPT_ROOT <- file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3")
source(file.path(FIG05_SCRIPT_ROOT, "paper_v3_config.R"))
source(file.path(FIG05_SCRIPT_ROOT, "fig_prepost_combined/shared/nature_composite_theme.R"))
source(file.path(FIG05_SCRIPT_ROOT, "fig_05/fig05_common.R"))

FIG05_C_CONTRASTS <- data.table(
  contrast = c(
    "Exposed vs Not-Exposed (Pre)", "Exposed vs Not-Exposed (Post)",
    "Post vs Pre (Not-Exposed)", "Post vs Pre (Exposed)"
  ),
  x = c(1, 3, 1, 2),
  xend = c(2, 4, 3, 4),
  tier = c(1, 1, 2, 3)
)

build_panel_c_glp1r_rate <- function(base_size = 6, text_pt = 5) {
  tab_dir <- file.path(FIG05_GLP1R_RESULTS, "progression/fig1_overall/tables")
  uv <- fread(file.path(tab_dir, "unit_values.csv"))
  ct <- fread(file.path(tab_dir, "contrasts.csv"))
  cohort_median <- 100 * median(uv[stratum == "All", frac_pos])

  dt <- uv[stratum %in% FIG05_GROUP_LEVELS]
  dt[, group := factor(stratum, levels = FIG05_GROUP_LEVELS)]
  dt[, pct := 100 * frac_pos]
  dt[, expo := factor(expo, levels = names(FIG05_EXPO_COLORS))]
  n_by <- dt[, .N, by = group]
  x_labels <- setNames(
    paste0(FIG05_GROUP_SHORT[n_by$group], "\n(n=", n_by$N, ")"),
    as.character(n_by$group)
  )

  br <- merge(FIG05_C_CONTRASTS, ct[, .(contrast, OR, ci_lo, ci_hi, p, q_BH)], by = "contrast")
  y0 <- max(dt$pct) * 1.06
  step <- max(dt$pct) * 0.11
  br[, y := y0 + (tier - 1) * step]
  br[, sig := p < 0.05]
  br[, label := ifelse(sig, "*", "n.s.")]
  br[, label_pt := ifelse(sig, 8, text_pt)]
  br[, label_nudge := ifelse(sig, -0.25, 0.6)]
  tick <- step * 0.15

  p <- ggplot(dt, aes(x = .data$group, y = .data$pct)) +
    geom_hline(yintercept = cohort_median, linetype = "22", linewidth = 0.25, colour = "grey50") +
    geom_boxplot(
      aes(fill = .data$expo),
      outlier.shape = NA, alpha = 0.55, width = 0.6, linewidth = 0.3
    ) +
    geom_point(
      aes(fill = .data$expo),
      position = position_jitter(width = 0.12, height = 0, seed = 1),
      size = 1.1, shape = 21, stroke = 0.2, colour = "black"
    ) +
    geom_segment(
      data = br, aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$y),
      inherit.aes = FALSE, linewidth = 0.3
    ) +
    geom_segment(
      data = rbind(br[, .(x = x, y = y)], br[, .(x = xend, y = y)]),
      aes(x = .data$x, xend = .data$x, y = .data$y, yend = .data$y - tick),
      inherit.aes = FALSE, linewidth = 0.3
    ) +
    geom_text(
      data = br,
      aes(x = (.data$x + .data$xend) / 2, y = .data$y + tick * .data$label_nudge,
          label = .data$label, size = .data$label_pt / .pt),
      inherit.aes = FALSE, vjust = 0
    ) +
    scale_size_identity() +
    annotate(
      "text", x = 4.5, y = cohort_median, label = sprintf("cohort\nmedian\n%.1f%%", cohort_median),
      size = 4.5 / .pt, hjust = 0, vjust = 0.5, colour = "grey40", lineheight = 0.85
    ) +
    scale_fill_manual(values = FIG05_EXPO_COLORS, name = NULL) +
    scale_x_discrete(labels = x_labels) +
    scale_y_continuous(
      labels = function(x) paste0(x, "%"),
      limits = c(0, y0 + 2.6 * step), expand = expansion(mult = c(0, 0.02))
    ) +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = paste0(FIG05_POS_LABEL, " cells (% of sample)")) +
    theme_nature_composite(base_size) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(size = base_size - 0.5, lineheight = 0.9),
      plot.margin = margin(2, 18, 1, 10, unit = "pt")
    )
  attr(p, "stats") <- br[, .(contrast, OR, ci_lo, ci_hi, p, q_BH, label)]
  p
}
