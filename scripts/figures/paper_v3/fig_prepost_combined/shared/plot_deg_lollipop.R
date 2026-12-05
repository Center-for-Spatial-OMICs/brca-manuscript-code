# Diverging lollipop of top DE genes (Exposed vs Not-Exposed): x = log2FC,
# dot size = % cells expressing in the up-regulated group, fill = -log10 padj.
suppressPackageStartupMessages({
  library(ggplot2)
})

DEG_LOLLIPOP_DIR_COLORS <- c("Not-Exposed" = "#4393C3", "Exposed" = "#D6604D")
DEG_LOLLIPOP_P_CAP <- 300

deg_lollipop_select <- function(
  deg,
  genes_exposed,
  genes_not_exposed,
  n_per_side = 8L,
  p_cutoff = 0.05,
  genes_to_remove = c("HBA1", "HBA2", "HBB")
) {
  deg <- deg[!is.na(deg$padj) & deg$padj < p_cutoff & !deg$feature %in% genes_to_remove, ]
  pick <- function(genes, up) {
    d <- deg[deg$feature %in% genes & (if (up) deg$logFC > 0 else deg$logFC < 0), ]
    head(d[order(-abs(d$logFC)), ], n_per_side)
  }
  out <- rbind(pick(genes_not_exposed, FALSE), pick(genes_exposed, TRUE))
  out$direction <- ifelse(out$logFC > 0, "Exposed", "Not-Exposed")
  out$pct_up <- ifelse(out$logFC > 0, out$pct_in, out$pct_out)
  out$neglog10_padj <- pmin(-log10(pmax(out$padj, 10^-DEG_LOLLIPOP_P_CAP)), DEG_LOLLIPOP_P_CAP)
  out$stars <- ifelse(out$padj < 0.001, "***", ifelse(out$padj < 0.01, "**", "*"))
  out
}

plot_deg_lollipop <- function(
  sel,
  title = "",
  x_lim = NULL,
  base_size = 6.5,
  show_x_title = TRUE
) {
  sel <- sel[order(sel$logFC), ]
  sel$feature <- factor(sel$feature, levels = unique(sel$feature))
  n <- nrow(sel)
  if (is.null(x_lim)) {
    m <- max(abs(sel$logFC), na.rm = TRUE)
    x_lim <- c(-m, m) * 1.08
  }
  hdr_off <- diff(x_lim) * 0.03

  ggplot(sel, aes(y = .data$feature)) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
    geom_segment(
      aes(x = 0, xend = .data$logFC, yend = .data$feature, colour = .data$direction),
      linewidth = 0.6, show.legend = FALSE
    ) +
    geom_point(
      aes(x = .data$logFC, size = .data$pct_up, fill = .data$neglog10_padj),
      shape = 21, stroke = 0.25, colour = "black"
    ) +
    annotate(
      "text", x = -hdr_off, y = n + 0.9, label = "\u2190 Not-Exp.",
      hjust = 1, size = 5 / .pt, fontface = "italic",
      colour = DEG_LOLLIPOP_DIR_COLORS[["Not-Exposed"]]
    ) +
    annotate(
      "text", x = hdr_off, y = n + 0.9, label = "Exp. \u2192",
      hjust = 0, size = 5 / .pt, fontface = "italic",
      colour = DEG_LOLLIPOP_DIR_COLORS[["Exposed"]]
    ) +
    scale_colour_manual(values = DEG_LOLLIPOP_DIR_COLORS) +
    scale_fill_gradient(
      name = expression(-log[10] ~ adj. ~ italic(P)),
      low = "#FCE6D9", high = "#3F007D",
      trans = "log10",
      limits = c(-log10(0.05), DEG_LOLLIPOP_P_CAP),
      breaks = c(2, 10, 50, 300),
      labels = c("2", "10", "50", "\u2265300")
    ) +
    scale_size_area(
      name = "% cells expressing\n(up-regulated group)",
      max_size = 3.2,
      limits = c(0, 100),
      breaks = c(25, 50, 75)
    ) +
    scale_x_continuous(
      limits = x_lim,
      breaks = function(l) {
        b <- scales::pretty_breaks(3)(c(x_lim[1], x_lim[2]))
        b[b >= x_lim[1] & b <= x_lim[2]]
      }
    ) +
    scale_y_discrete(expand = expansion(add = c(0.6, 1.6))) +
    coord_cartesian(clip = "off") +
    labs(
      title = title,
      x = if (isTRUE(show_x_title)) expression(log[2] ~ "FC (Expo / Not-Expo)") else NULL,
      y = NULL
    ) +
    theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = base_size + 0.5),
      axis.text.y = element_text(size = 5, face = "italic", colour = "black"),
      axis.text.x = element_text(size = base_size - 0.5, colour = "black"),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.x = element_line(linewidth = 0.3),
      axis.ticks.x = element_line(linewidth = 0.3),
      panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.2),
      legend.key.height = grid::unit(0.25, "cm"),
      legend.key.width = grid::unit(0.5, "cm")
    ) +
    guides(
      fill = guide_colourbar(title.position = "top", order = 1),
      size = guide_legend(title.position = "top", order = 2)
    )
}
