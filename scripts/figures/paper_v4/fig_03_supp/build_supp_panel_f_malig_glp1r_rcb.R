# Supplementary Figure 3f (paper_v4): % GLP1R+ among malignant cells per Patient_Sample_Unified, grouped by RCB
# (descending GLP1R+ % within each RCB group), with Pre/Post, GLP1 exposure, RCB and drug-label tracks.
# Same view as the "RCB -> GLP1R+ %" preset of panel_F/interactive.html. Track labels carry exploratory
# Kruskal-Wallis p values (malignant GLP1R+ fraction ~ track; unadjusted).
# Requires fig03s_glp1r_common.R.
suppressPackageStartupMessages(library(ggnewscale))

#' Unit table with plotting factors: RCB facet (with n) and x order within RCB.
.fig03s_f_plot_data <- function(units) {
  u <- copy(units[n_malig > 0L & is.finite(frac_pos_malig)])
  u[, RCB := factor(as.character(RCB), levels = FIG03S_F_TRACKS$rcb$levels)]
  n_rcb <- u[, .N, by = RCB]
  facet_lab <- function(r, n) paste0("RCB ", r, "\nn = ", n)
  u[, rcb_facet := factor(facet_lab(RCB, n_rcb$N[match(RCB, n_rcb$RCB)]),
                          levels = facet_lab(n_rcb[order(RCB)]$RCB, n_rcb[order(RCB)]$N))]
  setorder(u, RCB, -frac_pos_malig, Patient_ID)
  u[, Patient_Sample_Unified := factor(Patient_Sample_Unified, levels = Patient_Sample_Unified)]
  u[]
}

build_supp_panel_f_malig_glp1r_rcb <- function(tabs = supp_malig_glp1r_tables(),
                                               base_size = NATURE_COMPOSITE_BASE_SIZE) {
  u <- .fig03s_f_plot_data(tabs$units)
  kw <- tabs$kw
  track_ids <- names(FIG03S_F_TRACKS)
  track_labels <- vapply(track_ids, function(k) {
    paste0(FIG03S_F_TRACKS[[k]]$label, " (", sub("KW ", "", kw[track == k, kw_p_label]), ")")
  }, character(1))
  facet_theme <- theme(
    strip.background = element_rect(fill = "grey92", colour = NA),
    strip.text = element_text(size = base_size - 1.5, lineheight = 0.85, margin = margin(1, 0, 1, 0)),
    panel.spacing.x = unit(3, "pt")
  )

  p_bar <- ggplot(u, aes(Patient_Sample_Unified, pct_pos_malig)) +
    geom_col(fill = FIG03S_F_BAR_COLOR, colour = "grey35", linewidth = 0.1, width = 0.8) +
    facet_grid(cols = vars(rcb_facet), scales = "free_x", space = "free_x") +
    scale_y_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = NULL,
         title = "% GLP1R\u207a among malignant cells per Patient_Sample_Unified, grouped by RCB") +
    theme_nature_composite(base_size) +
    facet_theme +
    theme(plot.title = element_text(size = base_size, face = "bold"),
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.margin = margin(1, 1, 0, 1))

  # One fill column per track: each layer has its own fill scale (ggnewscale), and aes() must not refer to a
  # loop variable, which would be evaluated only after the loop.
  long <- rbindlist(lapply(track_ids, function(k) {
    data.table(Patient_Sample_Unified = u$Patient_Sample_Unified, rcb_facet = u$rcb_facet, track = k,
               value = as.character(u[[FIG03S_F_TRACKS[[k]]$col]]))
  }))
  for (k in track_ids) {
    long[, (paste0("fill_", k)) := factor(ifelse(track == k, value, NA_character_),
                                          levels = FIG03S_F_TRACKS[[k]]$levels)]
  }
  legend_ncol <- c(pre_post = 2L, expo = 2L, rcb = 4L, drug_short = 1L)
  long[, track_lab := factor(track_labels[track], levels = track_labels)]

  p_trk <- ggplot(long, aes(Patient_Sample_Unified, track_lab))
  for (i in seq_along(track_ids)) {
    k <- track_ids[i]
    tr <- FIG03S_F_TRACKS[[k]]
    if (i > 1L) p_trk <- p_trk + ggnewscale::new_scale_fill()
    p_trk <- p_trk +
      geom_tile(data = long[track == k], aes(fill = !!rlang::sym(paste0("fill_", k))),
                colour = "white", linewidth = 0.2) +
      scale_fill_manual(values = FIG03S_F_TRACK_COLORS[[k]], name = tr$label, drop = FALSE,
                        guide = guide_legend(order = i, ncol = legend_ncol[[k]], title.position = "top"))
  }
  p_trk <- p_trk +
    facet_grid(cols = vars(rcb_facet), scales = "free_x", space = "free_x") +
    scale_y_discrete(limits = rev(track_labels), expand = c(0, 0)) +
    labs(x = NULL, y = NULL) +
    theme_nature_composite(base_size) +
    facet_theme +
    theme(strip.text = element_blank(), strip.background = element_blank(),
          axis.line = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(size = base_size - 1.5),
          axis.text.x = element_text(angle = 60, hjust = 1, size = base_size - 2),
          plot.margin = margin(0, 1, 1, 1))

  p <- wrap_plots(p_bar, p_trk, ncol = 1, heights = c(1, 0.62), guides = "collect") &
    theme(legend.position = "right", legend.box = "vertical", legend.justification = "top",
          legend.key.size = unit(5, "pt"), legend.title = element_text(size = base_size - 1.5),
          legend.text = element_text(size = base_size - 2), legend.spacing.y = unit(1, "pt"),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(3, "pt"))
  attr(p, "plot_data") <- u
  p
}
