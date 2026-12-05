# Wing volcano: optional y-filter or piecewise broken y-axis + asinh(logFC) x-axis (ggplot2).
# Gene labels sit in empty gutters left/right of the data, sized from measured
# text extents so they never overlap points, axes, or each other.
suppressPackageStartupMessages({
  library(ggplot2)
})

.paper_volcano_text_in <- function(labels, size_pt, face = "bold") {
  if (length(labels) == 0L) {
    return(c(w = 0, h = 0))
  }
  gp <- grid::gpar(fontsize = size_pt, fontface = face)
  w <- vapply(labels, function(s) {
    grid::convertWidth(
      grid::grobWidth(grid::textGrob(s, gp = gp)),
      "in",
      valueOnly = TRUE
    )
  }, numeric(1))
  h <- grid::convertHeight(
    grid::grobHeight(grid::textGrob("Ag", gp = gp)),
    "in",
    valueOnly = TRUE
  )
  c(w = max(w) * 1.1, h = h)
}

.paper_volcano_panel_in <- function(p, fig_width_in, fig_height_in) {
  g <- ggplot2::ggplotGrob(p)
  fixed_w <- sum(grid::convertWidth(g$widths, "in", valueOnly = TRUE))
  fixed_h <- sum(grid::convertHeight(g$heights, "in", valueOnly = TRUE))
  c(w = fig_width_in - fixed_w, h = fig_height_in - fixed_h)
}

.paper_volcano_fc_breaks <- function(fc_scale, x_min, x_max, min_gap) {
  priority <- c(0, 0.5, 1, 2, 0.25, 0.1, 4)
  candidates <- unlist(lapply(priority, function(v) if (v == 0) 0 else c(-v, v)))
  keep <- numeric()
  for (v in candidates) {
    xv <- asinh(v / fc_scale)
    if (xv < x_min || xv > x_max) {
      next
    }
    if (length(keep) > 0L && any(abs(asinh(keep / fc_scale) - xv) < min_gap)) {
      next
    }
    keep <- c(keep, v)
  }
  sort(keep)
}

.paper_volcano_fc_labels <- function(v) {
  out <- format(v, trim = TRUE, drop0trailing = TRUE)
  sub("^-", "\u2212", out)
}

.paper_volcano_order_labels <- function(df, data_edge) {
  if (nrow(df) == 0L) {
    return(df)
  }
  df[order(-df$neglog, abs(df$logFC_asinh - data_edge)), , drop = FALSE]
}

#' Map -log10(padj) to display units: linear up to y_break, compressed above.
.paper_volcano_y_to_disp <- function(y, y_break, k) {
  if (is.null(y_break)) {
    return(y)
  }
  ifelse(y <= y_break, y, y_break + (y - y_break) * k)
}

#' Resolve y-axis break from PAPER_VOLCANO_Y_BREAK env ("15"; "15,auto" accepted).
paper_volcano_y_break_from_env <- function() {
  raw <- Sys.getenv("PAPER_VOLCANO_Y_BREAK", unset = "")
  if (!nzchar(raw)) {
    return(NULL)
  }
  if (tolower(trimws(raw)) %in% c("off", "0", "false", "no")) {
    return(NULL)
  }
  parts <- trimws(unlist(strsplit(raw, ",", fixed = TRUE)))
  low <- suppressWarnings(as.numeric(parts[1L]))
  if (!is.finite(low) || low <= 0) {
    stop("PAPER_VOLCANO_Y_BREAK: first value must be positive numeric, got: ", raw)
  }
  low
}

plot_paper_volcano_wing <- function(
  DEG,
  pCutoff = 0.05,
  FCcutoff = 0.5,
  y_lim = NULL,
  y_break = NULL,
  y_break_frac = 0.65,
  fc_scale = NULL,
  markers_to_label_exposed = character(),
  markers_to_label_not_exposed = character(),
  title = "",
  labSize = 5,
  genes_to_remove_from_vis = c("HBA1", "HBA2", "HBB"),
  fig_width_in = 5,
  fig_height_in = 5,
  wing_titles = c("Not-Exposed", "Exposed"),
  base_size = 8,
  point_size = 0.9,
  show_legend = TRUE
) {
  DEG <- as.data.frame(DEG)
  required_cols <- c("feature", "logFC", "padj")
  missing_cols <- setdiff(required_cols, names(DEG))
  if (length(missing_cols) > 0L) {
    stop("DEG table missing columns: ", paste(missing_cols, collapse = ", "))
  }

  if (!is.null(genes_to_remove_from_vis) && length(genes_to_remove_from_vis) > 0L) {
    pattern <- paste(genes_to_remove_from_vis, collapse = "|")
    DEG <- DEG[!grepl(pattern, DEG$feature), ]
  }

  DEG$neglog <- -log10(pmax(DEG$padj, 1e-300))
  n_total <- nrow(DEG)
  y_max_data <- max(DEG$neglog, na.rm = TRUE)

  if (!is.null(y_break)) {
    y_break <- as.numeric(y_break)[1L]
    if (!is.finite(y_break) || y_break <= 0 || y_break >= y_max_data) {
      y_break <- NULL
    }
  }
  use_y_break <- !is.null(y_break)

  y_filter <- !use_y_break &&
    !is.null(y_lim) &&
    length(y_lim) >= 1L &&
    is.finite(y_lim[1L])

  if (y_filter) {
    display <- DEG[DEG$neglog >= y_lim[1L], , drop = FALSE]
  } else {
    display <- DEG
    y_lim <- c(0, y_max_data * 1.02)
  }

  n_display <- nrow(display)
  n_omitted <- n_total - n_display
  if (n_display == 0L) {
    stop("No genes pass y display filter (y_min = ", y_lim[1L], ").")
  }

  y_k <- NULL
  if (use_y_break) {
    y_k <- (y_break * (1 - y_break_frac) / y_break_frac) / (y_max_data - y_break)
    y_lim <- c(0, .paper_volcano_y_to_disp(y_max_data, y_break, y_k) * 1.02)
  }
  display$y_disp <- .paper_volcano_y_to_disp(display$neglog, y_break, y_k)

  if (use_y_break) {
    lower_br <- pretty(c(0, y_break), n = 3)
    lower_br <- lower_br[lower_br <= y_break]
    upper_br <- pretty(c(y_break, y_max_data), n = 3)
    upper_br <- upper_br[upper_br > y_break & upper_br <= y_max_data]
    gap_disp <- 0.12 * (y_lim[2L] - y_break)
    upper_br <- upper_br[.paper_volcano_y_to_disp(upper_br, y_break, y_k) - y_break > gap_disp]
    y_breaks_real <- c(lower_br, upper_br)
    y_breaks_disp <- .paper_volcano_y_to_disp(y_breaks_real, y_break, y_k)
  } else {
    y_breaks_disp <- ggplot2::waiver()
    y_breaks_real <- ggplot2::waiver()
  }

  if (is.null(fc_scale) || !is.finite(fc_scale) || fc_scale <= 0) {
    fc_scale <- median(abs(display$logFC), na.rm = TRUE)
    fc_scale <- max(0.02, fc_scale, na.rm = TRUE)
    fc_scale <- min(fc_scale, 0.06)
  }

  display$logFC_asinh <- asinh(display$logFC / fc_scale)

  sig <- !is.na(display$padj) & display$padj < pCutoff
  display$point_class <- "NS"
  display$point_class[sig] <- "SIG"
  display$point_class[sig & abs(display$logFC) >= FCcutoff] <- "FC"
  display$point_class <- factor(display$point_class, levels = c("NS", "SIG", "FC"))
  display <- display[order(display$point_class), , drop = FALSE]

  col_map <- c(NS = "grey65", SIG = "#3B6FB6", FC = "#D62728")
  legend_labels <- c(
    NS = "Not significant",
    SIG = paste0("padj < ", pCutoff),
    FC = paste0("padj < ", pCutoff, " & |log2 FC| \u2265 ", FCcutoff)
  )

  expo_genes <- unique(as.character(markers_to_label_exposed))
  expo_genes <- expo_genes[nzchar(expo_genes)]
  not_genes <- unique(as.character(markers_to_label_not_exposed))
  not_genes <- not_genes[nzchar(not_genes)]

  x_rng <- range(display$logFC_asinh, na.rm = TRUE)
  x_span <- diff(x_rng)
  if (!is.finite(x_span) || x_span <= 0) {
    x_span <- 1
  }
  data_lo <- x_rng[1L] - 0.04 * x_span
  data_hi <- x_rng[2L] + 0.04 * x_span

  label_left <- .paper_volcano_order_labels(
    display[display$feature %in% not_genes & display$logFC < 0, , drop = FALSE],
    data_lo
  )
  label_right <- .paper_volcano_order_labels(
    display[display$feature %in% expo_genes & display$logFC > 0, , drop = FALSE],
    data_hi
  )

  vline_x <- asinh(c(-FCcutoff, FCcutoff) / fc_scale)
  hline_y <- -log10(pCutoff)
  y_expand <- c(0.02, 0.04)
  y_lo_full <- y_lim[1L] - y_expand[1L] * diff(y_lim)
  y_hi_full <- y_lim[2L] + y_expand[2L] * diff(y_lim)

  wing_title_pt <- min(base_size, 0.85 * as.numeric(labSize)[1L] + 1)
  volcano_theme <- theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5,
        size = base_size + 1.5,
        margin = margin(b = 4, unit = "pt")
      ),
      axis.title = element_text(size = base_size + 0.5),
      axis.title.x = element_text(margin = margin(t = 4, unit = "pt")),
      axis.title.y = element_text(margin = margin(r = 3, unit = "pt")),
      axis.text = element_text(size = base_size - 0.5, color = "black"),
      axis.line.y = element_line(linewidth = 0.4, color = "black"),
      axis.line.x = element_blank(),
      axis.ticks = element_line(linewidth = 0.4, color = "black"),
      panel.grid = element_blank(),
      legend.position = if (isTRUE(show_legend)) "bottom" else "none",
      legend.direction = "horizontal",
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 1, margin = margin(r = 6, l = 1, unit = "pt")),
      legend.key.size = grid::unit(0.3, "cm"),
      legend.margin = margin(t = 0, b = 0, unit = "pt"),
      legend.box.spacing = grid::unit(3, "pt"),
      plot.margin = margin(4, 8, 3, 4, unit = "pt")
    )

  build_plot <- function(x_lim, fc_breaks) {
    p <- ggplot(display, aes(x = logFC_asinh, y = y_disp)) +
      annotate(
        "segment",
        x = data_lo,
        xend = data_hi,
        y = y_lo_full,
        yend = y_lo_full,
        color = "black",
        linewidth = 0.4
      ) +
      geom_vline(
        xintercept = vline_x,
        linetype = "dashed",
        color = "grey45",
        linewidth = 0.3
      ) +
      annotate(
        "segment",
        x = data_lo,
        xend = data_hi,
        y = hline_y,
        yend = hline_y,
        linetype = "dashed",
        color = "grey45",
        linewidth = 0.3
      )
    if (isTRUE(use_y_break)) {
      p <- p + annotate(
        "segment",
        x = data_lo,
        xend = data_hi,
        y = y_break,
        yend = y_break,
        linetype = "dotted",
        color = "grey55",
        linewidth = 0.3
      )
    }
    p +
      geom_point(aes(color = point_class), size = point_size, alpha = 0.7, stroke = 0) +
      scale_color_manual(
        name = NULL,
        values = col_map,
        breaks = names(legend_labels),
        labels = legend_labels,
        drop = FALSE
      ) +
      guides(color = guide_legend(override.aes = list(size = 2, alpha = 1))) +
      scale_x_continuous(
        breaks = asinh(fc_breaks / fc_scale),
        labels = .paper_volcano_fc_labels(fc_breaks),
        expand = c(0, 0),
        guide = guide_axis(check.overlap = TRUE)
      ) +
      scale_y_continuous(
        breaks = y_breaks_disp,
        labels = if (isTRUE(use_y_break)) format(y_breaks_real, trim = TRUE) else ggplot2::waiver(),
        expand = expansion(mult = y_expand)
      ) +
      coord_cartesian(xlim = x_lim, ylim = y_lim, clip = "off") +
      labs(
        title = title,
        x = expression(log[2] ~ "FC (asinh scale)"),
        y = expression(-log[10] ~ "adj." ~ italic(P))
      ) +
      volcano_theme
  }

  measure_file <- tempfile(fileext = ".pdf")
  prev_dev <- grDevices::dev.cur()
  grDevices::cairo_pdf(measure_file, width = fig_width_in, height = fig_height_in)
  measure_dev <- grDevices::dev.cur()
  on.exit({
    grDevices::dev.off(measure_dev)
    if (prev_dev > 1L) {
      grDevices::dev.set(prev_dev)
    }
    unlink(measure_file)
  }, add = TRUE)

  panel_in <- .paper_volcano_panel_in(
    build_plot(c(data_lo, data_hi), 0),
    fig_width_in,
    fig_height_in
  )

  n_max <- max(nrow(label_left), nrow(label_right), 1L)
  pad_in <- 0.04
  min_label_pt <- min(7, as.numeric(labSize)[1L])
  label_pt <- min(as.numeric(labSize)[1L], 110 / n_max)
  repeat {
    left_w <- max(
      .paper_volcano_text_in(label_left$feature, label_pt)[["w"]],
      .paper_volcano_text_in(wing_titles[1L], wing_title_pt)[["w"]]
    )
    right_w <- max(
      .paper_volcano_text_in(label_right$feature, label_pt)[["w"]],
      .paper_volcano_text_in(wing_titles[2L], wing_title_pt)[["w"]]
    )
    gutter_l_in <- left_w + 2 * pad_in
    gutter_r_in <- right_w + 2 * pad_in
    line_in <- .paper_volcano_text_in("Ag", label_pt)[["h"]] * 1.45
    title_in <- .paper_volcano_text_in("Ag", wing_title_pt)[["h"]] * 1.8
    fits_w <- (gutter_l_in + gutter_r_in) <= 0.45 * panel_in[["w"]]
    fits_h <- (title_in + n_max * line_in) <= 0.85 * panel_in[["h"]]
    if ((fits_w && fits_h) || label_pt <= min_label_pt) {
      break
    }
    label_pt <- label_pt - 0.25
  }

  data_units <- data_hi - data_lo
  total_units <- data_units / (1 - (gutter_l_in + gutter_r_in) / panel_in[["w"]])
  ux <- total_units / panel_in[["w"]]
  uy <- (y_hi_full - y_lo_full) / panel_in[["h"]]
  x_lim <- c(data_lo - gutter_l_in * ux, data_hi + gutter_r_in * ux)

  fc_breaks <- .paper_volcano_fc_breaks(fc_scale, data_lo, data_hi, 0.55 * ux)

  p <- build_plot(x_lim, fc_breaks)

  if (isTRUE(use_y_break)) {
    bx <- x_lim[1L]
    hw <- 0.05 * ux
    hh <- 0.025 * uy
    gap <- 0.035 * uy
    p <- p +
      annotate(
        "rect",
        xmin = bx - hw, xmax = bx + hw,
        ymin = y_break - gap / 2, ymax = y_break + gap / 2,
        fill = "white", color = NA
      ) +
      annotate(
        "segment",
        x = bx - hw, xend = bx + hw,
        y = y_break - gap / 2 - hh, yend = y_break - gap / 2 + hh,
        linewidth = 0.4, color = "black"
      ) +
      annotate(
        "segment",
        x = bx - hw, xend = bx + hw,
        y = y_break + gap / 2 - hh, yend = y_break + gap / 2 + hh,
        linewidth = 0.4, color = "black"
      )
  }

  y_top <- y_hi_full - 0.02 * panel_in[["h"]] * uy
  gene_top <- y_top - title_in * uy
  y_floor <- hline_y + 0.6 * line_in * uy
  step_u <- line_in * uy
  if (n_max > 1L) {
    step_u <- max(step_u, min(1.25 * step_u, (gene_top - y_floor) / (n_max - 1L)))
  }

  side_layers <- function(df, side) {
    if (nrow(df) == 0L) {
      return(list())
    }
    is_left <- identical(side, "left")
    text_x <- if (is_left) data_lo - pad_in * ux else data_hi + pad_in * ux
    hjust <- if (is_left) 1 else 0
    wing_title <- if (is_left) wing_titles[1L] else wing_titles[2L]
    lab <- data.frame(
      gene = df$feature,
      px = df$logFC_asinh,
      py = df$y_disp,
      ty = gene_top - (seq_len(nrow(df)) - 0.5) * step_u,
      stringsAsFactors = FALSE
    )
    lab$sx <- if (is_left) data_lo - 0.4 * pad_in * ux else data_hi + 0.4 * pad_in * ux
    list(
      geom_segment(
        data = lab,
        aes(x = sx, y = ty, xend = px, yend = py),
        inherit.aes = FALSE,
        color = "grey30",
        linewidth = 0.25
      ),
      geom_point(
        data = lab,
        aes(x = px, y = py),
        inherit.aes = FALSE,
        shape = 21,
        size = 1.3,
        stroke = 0.4,
        color = "black",
        fill = NA
      ),
      geom_text(
        data = lab,
        aes(x = text_x, y = ty, label = gene),
        inherit.aes = FALSE,
        hjust = hjust,
        vjust = 0.5,
        size = label_pt / .pt,
        fontface = "bold",
        color = "black"
      ),
      annotate(
        "text",
        x = text_x,
        y = y_top,
        label = wing_title,
        hjust = hjust,
        vjust = 1,
        size = wing_title_pt / .pt,
        fontface = "bold.italic",
        color = "grey25"
      )
    )
  }

  for (layer in c(side_layers(label_left, "left"), side_layers(label_right, "right"))) {
    p <- p + layer
  }

  list(
    plot = p,
    y_lim = y_lim,
    y_break = y_break,
    y_break_frac = if (isTRUE(use_y_break)) y_break_frac else NA_real_,
    y_max_data = y_max_data,
    fc_scale = fc_scale,
    n_display = n_display,
    n_omitted = n_omitted,
    x_transform = "asinh(logFC/fc_scale)",
    label_pt = label_pt,
    y_filter = y_filter,
    y_break_active = isTRUE(use_y_break)
  )
}

plot_fig04_volcano_wing <- plot_paper_volcano_wing
