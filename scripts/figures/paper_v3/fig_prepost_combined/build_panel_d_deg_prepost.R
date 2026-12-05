# DE panel: 4 rows (Malignancy Pre/Post, Macrophage Pre/Post) x 3 cols
# (top-gene lollipop | Not-Exposed Enrichr bars | Exposed Enrichr bars).
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
PREPOST_SCRIPT_ROOT <- Sys.getenv(
  "PREPOST_SCRIPT_ROOT",
  unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3")
)
source(file.path(PREPOST_SCRIPT_ROOT, "paper_v3_config.R"))
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/utils/utils.R"))
source(file.path(PREPOST_SCRIPT_ROOT, "shared/plot_paper_volcano_wing.R"))
source(file.path(PREPOST_SCRIPT_ROOT, "fig_prepost_combined/shared/nature_composite_theme.R"))
source(file.path(PREPOST_SCRIPT_ROOT, "fig_prepost_combined/shared/enrichr_bar_prepost.R"))
source(file.path(PREPOST_SCRIPT_ROOT, "fig_prepost_combined/shared/plot_deg_lollipop.R"))

DE_PANEL_WIDTHS_IN <- rep(c(1.45, 2.15), 2)
DE_PANEL_ROW_HEIGHT_IN <- 2.0
DE_PANEL_N_ROWS <- 2L

build_panel_d_deg_prepost <- function(
  y_break = 15,
  label_n = 8L,
  base_size = 5.5
) {
  mode_dir <- file.path(ROUND_6_ROOT, "results/figures/deg_glp1_expo/cell_lv")
  export_root <- file.path(mode_dir, "enricher_external_inputs")
  pCutoff <- 0.05
  FCcutoff <- 0.5

  rows <- list(
    list(ct = "Malignancy", tp = "Pre"),
    list(ct = "Malignancy", tp = "Post"),
    list(ct = "Macrophage", tp = "Pre"),
    list(ct = "Macrophage", tp = "Post")
  )
  arms <- list(
    list(arm = "GLP1_not_expo", title = "Not-Exposed"),
    list(arm = "GLP1_expo", title = "Exposed")
  )

  .read_genes <- function(path) {
    g <- unique(trimws(readLines(path, warn = FALSE)))
    g[nzchar(g)]
  }

  .find_deg <- function(query_slug) {
    hits <- list.files(
      file.path(mode_dir, query_slug),
      pattern = "_full_DEG_table\\.csv$",
      full.names = TRUE
    )
    if (length(hits) == 0L) stop("No DEG table for ", query_slug)
    hits[[1L]]
  }

  .load_display <- function(query_slug, arm) {
    path <- file.path(export_root, query_slug, "outs", arm, "enrichr_display_terms.csv")
    if (!file.exists(path)) stop("Missing enrichr display terms: ", path)
    utils::read.csv(path, stringsAsFactors = FALSE)
  }

  displays <- list()
  for (r in rows) {
    slug <- paste0(r$ct, "_", r$tp, "_expo_vs_not")
    for (a in arms) {
      displays[[paste(slug, a$arm)]] <- .load_display(slug, a$arm)
    }
  }
  fill_limits <- lapply(c(Pre = "Pre", Post = "Post"), function(tp) {
    vals <- unlist(lapply(
      displays[grepl(paste0("_", tp, "_"), names(displays))],
      function(d) as.numeric(d$combined_score)
    ))
    c(0, max(vals, na.rm = TRUE))
  })

  sels <- list()
  for (r in rows) {
    slug <- paste0(r$ct, "_", r$tp, "_expo_vs_not")
    qexp <- file.path(export_root, slug)
    sels[[slug]] <- deg_lollipop_select(
      deg = utils::read.csv(.find_deg(slug), stringsAsFactors = FALSE),
      genes_exposed = .read_genes(file.path(qexp, "top30_Exposed_genes.txt")),
      genes_not_exposed = .read_genes(file.path(qexp, "top30_Not-Exposed_genes.txt")),
      n_per_side = label_n,
      p_cutoff = pCutoff
    )
  }
  lfc_max <- max(abs(unlist(lapply(sels, `[[`, "logFC"))), na.rm = TRUE)
  lolli_xlim <- c(-lfc_max, lfc_max) * 1.08

  n_rows <- length(rows)
  plots <- list()
  for (i in seq_len(n_rows)) {
    r <- rows[[i]]
    slug <- paste0(r$ct, "_", r$tp, "_expo_vs_not")
    is_bottom <- identical(r$ct, rows[[n_rows]]$ct)

    p_lolli <- plot_deg_lollipop(
      sels[[slug]],
      title = paste0(r$ct, " \u00b7 ", r$tp),
      x_lim = lolli_xlim,
      base_size = base_size,
      show_x_title = is_bottom
    )
    if (identical(r$tp, "Post")) {
      p_lolli <- p_lolli + theme(plot.margin = margin(2, 2, 2, 9, unit = "pt"))
    }
    plots[[length(plots) + 1L]] <- p_lolli

    fills <- PREPOST_ENRICHR_FILL[[r$tp]]
    plots[[length(plots) + 1L]] <- plot_enrichr_diverging_timestratum(
      display_ne = displays[[paste(slug, "GLP1_not_expo")]],
      display_e = displays[[paste(slug, "GLP1_expo")]],
      fill_low = fills[["low"]],
      fill_high = fills[["high"]],
      fill_name = paste0("Combined score (", r$tp, ")"),
      fill_limits = fill_limits[[r$tp]],
      base_size = base_size,
      label_wrap = 60L,
      show_x_title = is_bottom,
      title = "Hallmark enrichment",
      dir_colors = DEG_LOLLIPOP_DIR_COLORS
    )
  }

  patchwork::wrap_plots(plotlist = plots, ncol = 4, byrow = TRUE) +
    patchwork::plot_layout(
      widths = DE_PANEL_WIDTHS_IN,
      heights = rep(DE_PANEL_ROW_HEIGHT_IN, DE_PANEL_N_ROWS),
      guides = "collect"
    ) &
    theme(
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.title.position = "top",
      legend.spacing.y = grid::unit(2, "pt"),
      legend.text = element_text(size = base_size - 1),
      legend.title = element_text(size = base_size - 0.5)
    )
}

DE_PANEL_HEIGHT_IN <- function() DE_PANEL_ROW_HEIGHT_IN * DE_PANEL_N_ROWS + 0.45
