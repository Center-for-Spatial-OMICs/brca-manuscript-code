# Supplementary Figure 4-5 (paper_v4): shared paths, input loaders, panel builders and panel tables.
# Inputs: SPACEc niche-number elbow scores, niche x cell-type composition table, CN interface map pickles
# (Pre and Post). Nothing is recomputed upstream; the interface maps are re-rendered from their pickles.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

PREPOST_SCRIPT_ROOT <- Sys.getenv(
  "PREPOST_SCRIPT_ROOT",
  unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3")
)
PAPER_V4_SCRIPT_ROOT <- Sys.getenv(
  "PAPER_V4_SCRIPT_ROOT",
  unset = file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v4")
)
source(file.path(PREPOST_SCRIPT_ROOT, "paper_v3_config.R"))
source(file.path(PREPOST_SCRIPT_ROOT, "shared/paper_v3_plot_helpers.R"))
source(file.path(PREPOST_SCRIPT_ROOT, "fig_prepost_combined/shared/nature_composite_theme.R"))
source(file.path(ROUND_6_ROOT, "scripts/utils/spatial_vis_helpers.R"))

PAPER_V4_FIGURES_ROOT <- Sys.getenv(
  "PAPER_V4_FIGURES_ROOT",
  unset = file.path(ROUND_6_ROOT, "results/figures/paper_v4")
)
FIG45S_OUTPUT_ROOT <- Sys.getenv("FIG45_SUPP_OUTPUT_ROOT", unset = file.path(PAPER_V4_FIGURES_ROOT, "fig_4-5_supp"))
FIG45S_SCRIPT_DIR <- file.path(PAPER_V4_SCRIPT_ROOT, "fig_4-5_supp")
FIG45S_WIDTH_IN <- 7.2
FIG45S_BASE_SIZE <- NATURE_COMPOSITE_BASE_SIZE

FIG45S_ARM_LEVELS <- c("Exposed", "Not-Exposed")
FIG45S_TIMEPOINT_LEVELS <- c("Pre", "Post")

#' Niche ids 0-4 -> display labels used in Figure 4 (upstream spelling "Plasmoblast" kept).
fig45s_niche_label <- function(x) {
  x <- sub("_env$", "", x)
  x <- sub("MacrophageFibroblast", "Macrophage/Fibroblast", x, fixed = TRUE)
  gsub("_", " ", x, fixed = TRUE)
}
FIG45S_NICHE_LABELS <- stats::setNames(fig45s_niche_label(CN_LABEL_BY_ID[NICHE_LEVELS]), NICHE_LEVELS)
FIG45S_NICHE_COLORS <- stats::setNames(unname(NICHE_COLORS[NICHE_LEVELS]), FIG45S_NICHE_LABELS)

# ---- panel a: elbow -----------------------------------------------------------------------------------------------
FIG45S_ELBOW_CSV <- file.path(ROUND_6_ROOT, "results/spatial_analysis/spacec_cn_elbow_k20_chosen_n5_scores.csv")
FIG45S_ELBOW_CHOSEN_K <- 5L

fig45s_elbow_table <- function() {
  dt <- fread(FIG45S_ELBOW_CSV)
  dt[, chosen := k == FIG45S_ELBOW_CHOSEN_K]
  dt[]
}

build_fig45s_panel_a <- function(dt = fig45s_elbow_table(), base_size = FIG45S_BASE_SIZE) {
  ggplot(dt, aes(k, distortion / 1e8)) +
    geom_vline(xintercept = FIG45S_ELBOW_CHOSEN_K, linetype = "dashed", linewidth = 0.35, colour = "grey40") +
    geom_line(linewidth = 0.45, colour = "#2b6f97") +
    geom_point(aes(fill = chosen), shape = 23, size = 1.8, stroke = 0.3, colour = "#2b6f97") +
    annotate("text", x = FIG45S_ELBOW_CHOSEN_K + 0.25, y = max(dt$distortion) / 1e8,
             label = paste0("chosen n = ", FIG45S_ELBOW_CHOSEN_K), hjust = 0, vjust = 1,
             size = (base_size - 1) / .pt) +
    scale_fill_manual(values = c(`FALSE` = "#2b6f97", `TRUE` = "#d62728"), guide = "none") +
    scale_x_continuous(breaks = dt$k) +
    labs(x = "Number of niches (k)", y = expression("Distortion (" * 10^8 * ")"),
         title = "Choice of niche number") +
    theme_nature_composite(base_size) +
    theme(plot.title = element_text(size = base_size, face = "bold", hjust = 0))
}

# ---- panel b: niche x cell-type composition -----------------------------------------------------------------------
FIG45S_COMPOSITION_CSV <- file.path(
  ROUND_6_ROOT,
  "results/figures/paper_v3/fig_04/Supp_fig/staging/composition_niche_celltype",
  "master_niche_celltype_proportion_by_drug_table.csv"
)

fig45s_relabel_celltype <- function(x) {
  x[x %in% c("Neutrophil", "Epithelial_Maligancy_Adj")] <- "Epithelial_Malignancy_Adj"
  x
}

#' Cell counts and proportions per arm x timepoint x niche x cell type (good-quality cells, GLP1R strata pooled).
fig45s_composition_table <- function() {
  dt <- fread(FIG45S_COMPOSITION_CSV)
  dt[, cell_type := fig45s_relabel_celltype(cell_type)]
  dt <- dt[, .(n_cells = sum(n_cells)), by = .(arm = Patient_details_drug_2, timepoint = Pre_post, niche, cell_type)]
  dt[, n_cells_niche := sum(n_cells), by = .(arm, timepoint, niche)]
  dt[, cell_prop := n_cells / n_cells_niche]
  dt[, niche_label := fig45s_niche_label(niche)]
  dt[, arm := factor(arm, levels = FIG45S_ARM_LEVELS)]
  dt[, timepoint := factor(timepoint, levels = FIG45S_TIMEPOINT_LEVELS)]
  dt[, niche_label := factor(niche_label, levels = FIG45S_NICHE_LABELS)]
  dt[, cell_type := factor(cell_type, levels = CELLTYPE_ORDER)]
  setorder(dt, arm, timepoint, niche_label, cell_type)
  dt[, .(arm, timepoint, niche, niche_label, cell_type, n_cells, n_cells_niche, cell_prop)]
}

build_fig45s_panel_b <- function(dt = fig45s_composition_table(), base_size = FIG45S_BASE_SIZE) {
  totals <- unique(dt[, .(arm, timepoint, niche_label, n_cells_niche)])
  ggplot(dt, aes(niche_label, cell_prop, fill = cell_type)) +
    geom_col(width = 0.8, colour = "white", linewidth = 0.1) +
    geom_text(data = totals, aes(niche_label, 1.03, label = paste0(round(n_cells_niche / 1e3, 1), "k")),
              inherit.aes = FALSE, vjust = 0, size = (base_size - 2.5) / .pt) +
    facet_grid(rows = vars(arm), cols = vars(timepoint)) +
    scale_fill_manual(values = CELLTYPE_COLORS, name = "Cell type", drop = FALSE) +
    scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), breaks = seq(0, 1, 0.25),
                       expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 1.14), clip = "off") +
    labs(x = "Niche", y = "Cell proportion", title = "Cell-type composition of each niche") +
    theme_nature_composite(base_size) +
    theme(plot.title = element_text(size = base_size, face = "bold", hjust = 0),
          axis.text.x = element_text(angle = 40, hjust = 1, size = base_size - 1),
          strip.background = element_rect(fill = "grey92", colour = NA),
          strip.text = element_text(size = base_size - 0.5, margin = margin(1.5, 1.5, 1.5, 1.5)),
          panel.spacing = unit(4, "pt"),
          legend.key.size = unit(6, "pt"), legend.text = element_text(size = base_size - 1.5),
          legend.box.spacing = unit(3, "pt"))
}

# ---- panels c-f: CN interface maps --------------------------------------------------------------------------------
FIG45S_CN_DIR <- file.path(ROUND_6_ROOT, "results/figures/cn_interface_niche")
FIG45S_MAPS <- data.table(
  letter = c("c", "d", "e", "f"),
  timepoint = c("Pre", "Pre", "Post", "Post"),
  arm = c("Exposed", "Not-Exposed", "Exposed", "Not-Exposed"),
  pickle = file.path(
    FIG45S_CN_DIR, c("pre", "pre", "post", "post"), "reproduce_plot",
    c("cn_interface_cmap_GLP1_Exposed.pkl", "cn_interface_cmap_GLP1_Not_Exposed.pkl",
      "cn_interface_cmap_GLP1_Exposed.pkl", "cn_interface_cmap_GLP1_Not_Exposed.pkl")
  )
)
FIG45S_MAP_RENDER_W_IN <- 15
FIG45S_MAP_RENDER_H_IN <- 8.3
FIG45S_MAP_NODE_SIZE_SCALE <- 10000
FIG45S_MAP_DRAW_W_IN <- 3.4
FIG45S_MAP_SIZE_KEY <- c(0.05, 0.10, 0.20)

fig45s_map_render_dir <- function(letter, out_dir = FIG45S_OUTPUT_ROOT) {
  file.path(out_dir, paste0("panel_", toupper(letter)), "render")
}

#' Re-render the four interface maps (no legends or titles, shared axis limits, fixed size) with the SPACEc Python.
fig45s_render_maps <- function(out_dir = FIG45S_OUTPUT_ROOT) {
  python_bin <- Sys.getenv("SPACEC_PYTHON", unset = "")
  if (!nzchar(python_bin)) {
    python_bin <- readRDS(file.path(FIG45S_CN_DIR, "pre/reproduce_plot/cn_interface_niche_plot_input.rds"))$python_bin
  }
  missing <- FIG45S_MAPS$pickle[!file.exists(FIG45S_MAPS$pickle)]
  if (length(missing) > 0L) stop("Missing interface map pickles: ", paste(missing, collapse = ", "))
  map_args <- unlist(lapply(seq_len(nrow(FIG45S_MAPS)), function(i) {
    c("--map", paste0(FIG45S_MAPS$pickle[[i]], "=", fig45s_map_render_dir(FIG45S_MAPS$letter[[i]], out_dir)))
  }))
  out <- system2(
    python_bin,
    args = c(file.path(FIG45S_SCRIPT_DIR, "render_cn_interface_maps.py"),
             "--figsize", FIG45S_MAP_RENDER_W_IN, FIG45S_MAP_RENDER_H_IN,
             "--node-size-scale", FIG45S_MAP_NODE_SIZE_SCALE, map_args),
    stdout = TRUE, stderr = TRUE
  )
  status <- attr(out, "status")
  if (!is.null(status) && status != 0L) {
    cat(paste(out, collapse = "\n"), "\n")
    stop("Interface map render failed")
  }
  invisible(out)
}

fig45s_map_draw_h_in <- function() FIG45S_MAP_DRAW_W_IN * FIG45S_MAP_RENDER_H_IN / FIG45S_MAP_RENDER_W_IN

#' One interface map: the rendered PNG drawn at a fixed physical width, so node sizes match the shared size key.
build_fig45s_map_panel <- function(panel_letter, out_dir = FIG45S_OUTPUT_ROOT, base_size = FIG45S_BASE_SIZE) {
  row <- FIG45S_MAPS[letter == panel_letter]
  img <- png::readPNG(file.path(fig45s_map_render_dir(panel_letter, out_dir), "map.png"))
  grob <- grid::rasterGrob(img, width = unit(FIG45S_MAP_DRAW_W_IN, "in"), height = unit(fig45s_map_draw_h_in(), "in"))
  ggplot() +
    annotation_custom(grob) +
    labs(title = paste0(row$arm, ", ", row$timepoint)) +
    theme_void(base_size = base_size) +
    theme(plot.title = element_text(size = base_size, face = "bold", hjust = 0.5, margin = margin(0, 0, 2, 0)),
          plot.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(2, 2, 2, 2))
}

#' Shared key for c-f: niche colours (stacked squares) and node size (pooled frequency of the niche combination).
#' A one-row gtable: column widths are grobWidth units, resolved on the drawing device, so text never overlaps;
#' circles are drawn at the map scale (FIG45S_MAP_DRAW_W_IN / FIG45S_MAP_RENDER_W_IN).
build_fig45s_map_legend <- function(base_size = FIG45S_BASE_SIZE) {
  fs <- base_size - 1
  scale <- FIG45S_MAP_DRAW_W_IN / FIG45S_MAP_RENDER_W_IN
  diam_pt <- sqrt(FIG45S_MAP_SIZE_KEY * FIG45S_MAP_NODE_SIZE_SCALE) * scale
  grobs <- list()
  widths <- list()
  add <- function(grob, width, gap_pt) {
    grobs[[length(grobs) + 1L]] <<- grob
    widths[[length(widths) + 1L]] <<- width
    grobs[[length(grobs) + 1L]] <<- grid::nullGrob()
    widths[[length(widths) + 1L]] <<- unit(gap_pt, "pt")
  }
  add_txt <- function(label, gap_pt, face = "plain") {
    g <- grid::textGrob(label, x = unit(0, "npc"), hjust = 0, gp = grid::gpar(fontsize = fs, fontface = face))
    add(g, grid::grobWidth(g), gap_pt)
  }
  add_txt("Niche", 4, "bold")
  for (nm in names(FIG45S_NICHE_COLORS)) {
    add(grid::rectGrob(width = unit(6, "pt"), height = unit(6, "pt"),
                       gp = grid::gpar(fill = FIG45S_NICHE_COLORS[[nm]], col = NA)), unit(6, "pt"), 2)
    add_txt(nm, 5)
  }
  grobs[[length(grobs)]] <- grid::nullGrob()
  widths[[length(widths)]] <- unit(12, "pt")
  add_txt("Frequency", 4, "bold")
  for (i in seq_along(diam_pt)) {
    add(grid::circleGrob(r = unit(diam_pt[[i]] / 2, "pt"), gp = grid::gpar(fill = "black", col = NA)),
        unit(diam_pt[[i]], "pt"), 2)
    add_txt(paste0(round(100 * FIG45S_MAP_SIZE_KEY[[i]]), "%"), 5)
  }
  add_txt("* top 20 combinations", 0)
  grobs <- c(list(grid::nullGrob()), grobs, list(grid::nullGrob()))
  widths <- do.call(grid::unit.c, c(list(unit(1, "null")), widths, list(unit(1, "null"))))
  gt <- gtable::gtable_row("map_key", grobs, widths = widths, height = unit(1, "npc"))
  grid::grobTree(grid::rectGrob(gp = grid::gpar(fill = "white", col = NA)), gt)
}

#' Tables behind one map: frequency of every niche combination (copied from the Python render).
fig45s_map_tables <- function(letter, out_dir = FIG45S_OUTPUT_ROOT) {
  list("interface_combo_frequency.csv" = file.path(fig45s_map_render_dir(letter, out_dir), "interface_combo_frequency.csv"))
}

#' Tag a panel for the composite (bold lower-case letter, top left).
fig45s_tag_panel <- function(p, letter) {
  patchwork::wrap_elements(full = p) + labs(tag = letter) + patchwork_tag_theme()
}
