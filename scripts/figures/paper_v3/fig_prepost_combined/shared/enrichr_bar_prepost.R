.enrichr_short_label <- function(x) {
  map <- c(
    "Tnf Alpha Signaling via Nf Kb" = "TNF\u03b1 via NF-\u03baB",
    "Reactive Oxygen Species Pathway" = "ROS pathway",
    "Interferon gamma signaling" = "IFN-\u03b3 signaling",
    "Interferon alpha signaling" = "IFN-\u03b1 signaling",
    "Mtorc1 Signaling" = "mTORC1 signaling",
    "G2m Checkpoint" = "G2/M checkpoint",
    "Uv Response Up" = "UV response (up)",
    "Uv Response Dn" = "UV response (down)",
    "Fatty Acid Metabolism" = "Fatty acid metabolism",
    "Cholesterol Homeostasis" = "Cholesterol homeostasis",
    "Apical Junction" = "Apical junction",
    "Apical Surface" = "Apical surface",
    "Myc Targets V1" = "MYC targets V1",
    "KRAS signaling (up)" = "KRAS signaling (up)"
  )
  hit <- x %in% names(map)
  x[hit] <- unname(map[x[hit]])
  x
}

# Diverging Enrichr bars per timepoint: Not-Exposed terms to the left (negative
# gene count), Exposed to the right; term labels sit on the empty side of zero.
plot_enrichr_diverging_timestratum <- function(
  display_ne,
  display_e,
  fill_low,
  fill_high,
  fill_name = "Combined score",
  fill_limits = NULL,
  base_size = 5.5,
  label_wrap = 24L,
  show_x_title = TRUE,
  title = NULL,
  dir_colors = c("Not-Exposed" = "#4393C3", "Exposed" = "#D6604D")
) {
  prep <- function(d, direction) {
    if (is.null(d) || nrow(d) == 0L) {
      return(NULL)
    }
    lab <- if ("pathway_label" %in% names(d)) d$pathway_label else d$Description
    lab[is.na(lab) | !nzchar(lab)] <- d$Description[is.na(lab) | !nzchar(lab)]
    lab <- .enrichr_short_label(lab)
    data.frame(
      label = vapply(lab, function(x) paste(strwrap(x, width = label_wrap), collapse = "\n"), character(1)),
      count = as.numeric(d$Count),
      score = as.numeric(d$combined_score),
      direction = direction,
      stringsAsFactors = FALSE
    )
  }
  ne <- prep(display_ne, "Not-Exposed")
  ex <- prep(display_e, "Exposed")
  if (!is.null(ne)) ne <- ne[order(ne$count, ne$score), ]
  if (!is.null(ex)) ex <- ex[order(ex$count, ex$score), ]
  df <- rbind(ne, ex)
  if (is.null(df) || nrow(df) == 0L) {
    stop("Empty Enrichr display tables for diverging bar.")
  }
  df$y <- seq_len(nrow(df))
  df$x <- ifelse(df$direction == "Exposed", df$count, -df$count)
  n_ne <- if (is.null(ne)) 0L else nrow(ne)
  n <- nrow(df)

  m <- max(df$count, na.rm = TRUE)
  x_lim <- c(-m, m) * 1.05
  lab_off <- m * 0.06

  p <- ggplot2::ggplot(df) +
    ggplot2::geom_col(
      ggplot2::aes(x = .data$x, y = .data$y, fill = .data$score),
      orientation = "y", width = 0.75
    ) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey30") +
    ggplot2::geom_text(
      ggplot2::aes(
        x = ifelse(.data$direction == "Exposed", -lab_off, lab_off),
        y = .data$y,
        label = .data$label,
        hjust = ifelse(.data$direction == "Exposed", 1, 0)
      ),
      size = 5 / ggplot2::.pt, lineheight = 0.85
    ) +
    ggplot2::annotate(
      "text", x = -lab_off, y = n + 0.95, label = "\u2190 Not-Exposed",
      hjust = 1, size = 5 / ggplot2::.pt, fontface = "italic",
      colour = dir_colors[["Not-Exposed"]]
    ) +
    ggplot2::annotate(
      "text", x = lab_off, y = n + 0.95, label = "Exposed \u2192",
      hjust = 0, size = 5 / ggplot2::.pt, fontface = "italic",
      colour = dir_colors[["Exposed"]]
    ) +
    ggplot2::scale_fill_gradient(
      name = fill_name, low = fill_low, high = fill_high, limits = fill_limits
    ) +
    ggplot2::scale_x_continuous(
      limits = x_lim,
      breaks = function(l) {
        b <- scales::breaks_pretty(4)(c(0, m))
        b <- b[b <= m & b == round(b)]
        sort(unique(c(-b, b)))
      },
      labels = function(b) abs(b)
    ) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(add = c(0.6, 1.4))) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(
      title = title,
      x = if (isTRUE(show_x_title)) "Gene count" else NULL,
      y = NULL
    ) +
    ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = base_size + 0.5),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.line.y = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(size = base_size - 0.5, colour = "black"),
      axis.line.x = ggplot2::element_line(linewidth = 0.3),
      axis.ticks.x = ggplot2::element_line(linewidth = 0.3),
      legend.key.height = grid::unit(0.25, "cm"),
      legend.key.width = grid::unit(0.6, "cm"),
      legend.title = ggplot2::element_text(size = base_size - 0.5),
      legend.text = ggplot2::element_text(size = base_size - 1),
      plot.margin = ggplot2::margin(2, 4, 2, 2)
    )
  if (n_ne > 0L && n_ne < n) {
    p <- p + ggplot2::annotate(
      "segment", x = x_lim[1], xend = x_lim[2], y = n_ne + 0.5, yend = n_ne + 0.5,
      linewidth = 0.2, linetype = "dashed", colour = "grey60"
    )
  }
  p
}

# Enrichr bar plots with Pre/Post fill gradients (composite DE panel).
# Requires scripts/utils/utils.R to be sourced by the caller.
plot_enrichr_combined_score_barplot_timestratum <- function(
  display_df,
  panel_title = NULL,
  show_legend = FALSE,
  show_x_title = TRUE,
  fill_low = "#2166AC",
  fill_high = "#B2182B",
  fill_name = "Combined Score",
  fill_limits = NULL,
  base_size = 6.5,
  label_wrap = 30L
) {
  if (is.null(display_df) || nrow(display_df) == 0L) {
    stop("Empty display_df for enrichr bar.")
  }
  plot_enrichr_combined_score_barplot(
    display_df = display_df,
    panel_title = panel_title,
    show_subtitle = FALSE,
    show_legend = show_legend,
    show_x_title = show_x_title,
    bar_length_col = "Count",
    fill_low = fill_low,
    fill_high = fill_high,
    fill_name = fill_name,
    fill_limits = fill_limits,
    base_size = base_size,
    label_wrap = label_wrap
  ) +
    ggplot2::theme(
      legend.key.height = grid::unit(0.25, "cm"),
      legend.key.width = grid::unit(0.6, "cm"),
      legend.title = ggplot2::element_text(size = base_size - 0.5),
      legend.text = ggplot2::element_text(size = base_size - 1)
    )
}
