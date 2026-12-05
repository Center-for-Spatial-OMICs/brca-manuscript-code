# Shared FOV / core-overview helpers for spatial zoom panels (Pre/Post combined, Figure 5).
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

# Split_objects were saved with an older SeuratObject whose FOV / Segmentation
# classes lacked slots (e.g. `misc`, `sf.data`); subset.FOV() fails without them.
.panel_b_fill_missing_slots <- function(x) {
  if (!isS4(x)) {
    return(x)
  }
  missing_slots <- setdiff(methods::slotNames(class(x)), names(attributes(x)))
  if (length(missing_slots) == 0L) {
    return(x)
  }
  proto <- methods::new(class(x))
  for (s in missing_slots) {
    methods::slot(x, s, check = FALSE) <- methods::slot(proto, s)
  }
  x
}

.panel_b_patch_fov_slots <- function(obj) {
  for (nm in names(obj@images)) {
    img <- .panel_b_fill_missing_slots(obj@images[[nm]])
    if (methods::is(img, "FOV")) {
      for (b in names(img@boundaries)) {
        attr(img, "boundaries")[[b]] <- .panel_b_fill_missing_slots(img@boundaries[[b]])
      }
    }
    obj@images[[nm]] <- img
  }
  obj
}

.panel_b_core_centroids <- function(obj, inp, row) {
  fov <- if ("FOV" %in% names(obj@images)) "FOV" else names(obj@images)[1]
  coords <- as.data.frame(
    SeuratObject::GetTissueCoordinates(obj@images[[fov]][["centroids"]])
  )
  niche <- as.character(obj@meta.data[[inp$niche_col]])
  names(niche) <- colnames(obj)
  coords$niche <- unname(niche[as.character(coords$cell)])
  list(
    cells = coords[, c("x", "y", "niche")],
    bbox = c(xmin = row$xmin, xmax = row$xmax, ymin = row$ymin, ymax = row$ymax)
  )
}

PANEL_B_FRAME_COLORS <- c(expo = "#D6604D", notexpo = "#4393C3")

.panel_b_core_overview <- function(core, niche_colors, frame_col, ylab = NULL) {
  cells <- core$cells
  if (nrow(cells) > 200000L) {
    set.seed(1)
    cells <- cells[sample.int(nrow(cells), 200000L), ]
  }
  bb <- core$bbox
  cells$niche <- ifelse(is.na(cells$niche), "NA", as.character(cells$niche))
  cols <- c(niche_colors, "NA" = "grey85")
  h_rng <- range(cells$y, na.rm = TRUE)
  v_rng <- range(cells$x, na.rm = TRUE)
  ggplot(cells, aes(x = .data$y, y = .data$x)) +
    geom_point(aes(colour = .data$niche), size = 0.08, stroke = 0, shape = 16) +
    annotate(
      "rect",
      xmin = bb[["ymin"]], xmax = bb[["ymax"]], ymin = bb[["xmin"]], ymax = bb[["xmax"]],
      fill = NA, colour = "white", linewidth = 1.4
    ) +
    annotate(
      "rect",
      xmin = bb[["ymin"]], xmax = bb[["ymax"]], ymin = bb[["xmin"]], ymax = bb[["xmax"]],
      fill = NA, colour = frame_col, linewidth = 0.7
    ) +
    annotate(
      "segment",
      x = bb[["ymax"]], y = c(bb[["xmax"]], bb[["xmin"]]),
      xend = h_rng[2] + diff(h_rng) * 0.04, yend = c(v_rng[2], v_rng[1]),
      colour = frame_col, linewidth = 0.3, linetype = "22"
    ) +
    scale_colour_manual(values = cols, guide = "none") +
    coord_fixed(clip = "off") +
    labs(x = NULL, y = ylab) +
    theme_void() +
    theme(
      axis.title.y = if (is.null(ylab)) {
        element_blank()
      } else {
        element_text(face = "bold", size = 6, angle = 90, margin = margin(r = 2))
      },
      plot.margin = margin(1, 6, 1, 1, unit = "pt")
    )
}

.panel_b_clean <- function(p, ylab = NULL, border_lw = 0.04, frame_col = "grey60", aspect = NULL) {
  if (inherits(p, "wrapped_patch") && !is.null(attr(p, "grobs")$full)) {
    p <- attr(p, "grobs")$full
  }
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom, "GeomPolygon")) {
      p$layers[[i]]$aes_params$size <- NULL
      p$layers[[i]]$aes_params$linewidth <- border_lw
    }
  }
  p <- p +
    patchwork::plot_annotation(
      title = NULL,
      theme = theme(plot.title = element_blank())
    )
  p <- p &
    labs(title = NULL, subtitle = NULL, x = NULL, y = ylab) &
    theme(
      legend.position = "none",
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      axis.title.x = element_blank(),
      axis.title.y = if (is.null(ylab)) {
        element_blank()
      } else {
        element_text(face = "bold", size = 6, angle = 90)
      },
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.line = element_blank(),
      panel.border = element_rect(fill = NA, color = frame_col, linewidth = 0.6),
      plot.margin = margin(1, 1, 1, 1, unit = "pt"),
      aspect.ratio = aspect
    )
  p
}

.panel_b_fov_aspect <- function(core) {
  if (is.null(core)) {
    return(NULL)
  }
  bb <- core$bbox
  unname((bb[["xmax"]] - bb[["xmin"]]) / (bb[["ymax"]] - bb[["ymin"]]))
}

.panel_b_header <- function(label, size = 7, face = "bold") {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = label, size = size / .pt, fontface = face) +
    xlim(0, 1) + ylim(0, 1) +
    theme_void()
}

.panel_b_legend_plot <- function(colors, labels, title, ncol,
                                 title_pt = 6.5, text_pt = 5.5, key_cm = 0.28,
                                 title_position = "left") {
  df <- data.frame(
    lab = factor(labels, levels = labels),
    x = 0, y = 0
  )
  ggplot(df, aes(x = x, y = y, fill = lab)) +
    geom_point(shape = 22, size = 0, stroke = 0) +
    scale_fill_manual(values = setNames(unname(colors), labels), name = title) +
    guides(fill = guide_legend(
      ncol = ncol,
      override.aes = list(size = key_cm * 9, stroke = 0.2),
      title.position = title_position
    )) +
    theme_void() +
    theme(
      legend.position = "inside",
      legend.position.inside = c(0.5, 0.5),
      legend.title = element_text(size = title_pt, face = "bold", margin = margin(r = 4)),
      legend.text = element_text(size = text_pt),
      legend.key.size = grid::unit(key_cm, "cm"),
      legend.spacing.y = grid::unit(1, "pt")
    )
}
