# Figure 4 (paper_v4): shared paths, cached inputs and panel tables.
# Inputs: niche proportion stats, spatial FOV plots, niche interfaces, cell-level DE + Enrichr (Pre and Post).
# The paper_v3 fig_prepost_combined builders are sourced unchanged; this file adds the paper_v4 output root,
# the spatial-plot cache location and the tables that go into each panel folder. Nothing is recomputed upstream.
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
source(file.path(PREPOST_SCRIPT_ROOT, "fig_prepost_combined/build_panel_a_prepost.R"))
source(file.path(PREPOST_SCRIPT_ROOT, "fig_prepost_combined/build_panel_b_prepost.R"))
source(file.path(PREPOST_SCRIPT_ROOT, "fig_prepost_combined/build_panel_c_prepost.R"))
source(file.path(PREPOST_SCRIPT_ROOT, "fig_prepost_combined/build_panel_d_deg_prepost.R"))

PAPER_V4_FIGURES_ROOT <- Sys.getenv(
  "PAPER_V4_FIGURES_ROOT",
  unset = file.path(ROUND_6_ROOT, "results/figures/paper_v4")
)
FIG04_OUTPUT_ROOT <- Sys.getenv("FIG04_OUTPUT_ROOT", unset = file.path(PAPER_V4_FIGURES_ROOT, "fig_04"))
FIG04_WIDTH_IN <- 7.2
PREPOST_TIMEPOINTS <- c("Pre", "Post")
PREPOST_ARM_LABELS <- c(expo = "Exposed", notexpo = "Not-Exposed")

# ---- spatial FOV plots (panel b) --------------------------------------------------------------------------------
# The drawn FOV plots are cached in the panel folder. Redefining panel_b_cache_path() points the paper_v3
# builder (build_panel_b_prepost) at that cache instead of its paper_v3 staging folder.
FIG04_SPATIAL_CACHE <- Sys.getenv(
  "FIG04_SPATIAL_CACHE",
  unset = file.path(FIG04_OUTPUT_ROOT, "panel_B", "cache", "panel_b_plots.qs")
)
panel_b_cache_path <- function() FIG04_SPATIAL_CACHE

prepost_force_spatial <- function() {
  identical(tolower(Sys.getenv("FORCE_SPATIAL", unset = "0")), "1")
}

#' Named list of FOV plots (<Pre|Post>_<expo|notexpo>_<niche|celltype|core|meta>, <Pre|Post>_colors).
#' Read from the cache; rebuilt from the per-core Seurat objects (slow, large memory) when the cache is missing
#' or FORCE_SPATIAL=1.
prepost_spatial_plots <- function(force = prepost_force_spatial()) {
  cache <- panel_b_cache_path()
  if (file.exists(cache) && !isTRUE(force)) {
    message("Spatial plots: cache ", paper_display_path(cache))
    return(qs::qread(cache))
  }
  message("Spatial plots: rebuilding from Seurat objects (slow) ...")
  pl <- .panel_b_load_plots()
  dir.create(dirname(cache), recursive = TRUE, showWarnings = FALSE)
  qs::qsave(pl, cache)
  message("Spatial plots: cached to ", paper_display_path(cache))
  pl
}

.prepost_unit_map <- function() {
  map_path <- file.path(PAPER_V3_SAMPLE_UNIT_DIR, "patient_sample_unified_map.csv")
  unique(data.table::fread(map_path, select = c("Sample_ID_use", "Patient_Sample_Unified")))
}

#' FOV selection behind the spatial exemplars: one row per timepoint x arm (no file paths).
prepost_fov_table <- function() {
  map_dt <- .prepost_unit_map()
  rbindlist(lapply(names(PANEL_B_SPATIAL_INPUTS), function(tp) {
    tab <- as.data.table(readRDS(PANEL_B_SPATIAL_INPUTS[[tp]])$table_from_plot)
    keep <- grep("^plot_stem|^whole_sample", names(tab), value = TRUE, invert = TRUE)
    tab <- tab[, ..keep]
    setnames(tab, "pre_mac_niche_frac", "mac_fibro_niche_frac_core", skip_absent = TRUE)
    tab[, arm := unname(PREPOST_ARM_LABELS[as.character(group)])]
    tab[, Patient_Sample_Unified := map_dt$Patient_Sample_Unified[match(sample, map_dt$Sample_ID_use)]]
    cbind(timepoint = tp, tab)
  }), fill = TRUE)
}

# ---- niche proportions (panel a) --------------------------------------------------------------------------------
PREPOST_NICHE_STATS_DIR <- file.path(
  ROUND_6_ROOT,
  "results/figures/cell_anno_prop_stats/combined_niche_within_between_stats_prepost"
)

#' Cached plot inputs (per-core niche proportions + test results) for Pre and Post.
prepost_niche_inputs <- function() {
  paths <- file.path(PREPOST_NICHE_STATS_DIR, c("pre", "post"), "combined_niche_stats_plot_input.rds")
  if (!all(file.exists(paths))) {
    stop("Missing niche stats RDS. Run cell_anno_prop_stats_combined_stats_prepost.R")
  }
  stats::setNames(lapply(paths, readRDS), PREPOST_TIMEPOINTS)
}

#' Tables behind the niche boxplots: per-core proportions and the within-arm / between-arm tests.
prepost_niche_tables <- function(inputs = prepost_niche_inputs()) {
  bind <- function(field) {
    rbindlist(lapply(names(inputs), function(tp) {
      cbind(timepoint = tp, as.data.table(inputs[[tp]][[field]]))
    }), fill = TRUE)
  }
  props <- bind("df_plot")
  map_dt <- .prepost_unit_map()
  props[, Patient_Sample_Unified := map_dt$Patient_Sample_Unified[match(Sample, map_dt$Sample_ID_use)]]
  list(
    "niche_proportion_by_core.csv" = props,
    "niche_tests_within_arm_friedman.csv" = bind("within_omnibus"),
    "niche_tests_within_arm_pairwise.csv" = bind("within_pairwise"),
    "niche_tests_between_arm.csv" = bind("between_arm")
  )
}

# ---- niche interfaces (panel c) ---------------------------------------------------------------------------------
#' Values drawn in the niche composition bars (CN_interface_s1) and the niche-pair heatmap (CN_interface_s2).
prepost_interface_tables <- function() {
  inp <- lapply(c(Pre = "pre", Post = "post"), function(tp) {
    readRDS(file.path(
      ROUND_6_ROOT, "results/figures/cn_interface_niche", tp, "reproduce_plot/cn_interface_niche_plot_input.rds"
    ))
  })
  long <- .cn_prepare_long(inp$Pre$table_from_plot, inp$Post$table_from_plot, inp$Pre$cn_label_by_id)
  long[, ids := NULL]
  setnames(long, "row_label", "niche_label")
  comp <- long[metric == "CN_interface_s1"]
  comp[, fraction_plotted := proportion / sum(proportion), by = .(timepoint, arm)]
  pairs <- long[metric == "CN_interface_s2"]
  pairs[, fraction_plotted := proportion]
  cols <- c("timepoint", "arm", "metric", "category_id", "niche_label", "n_cells", "proportion", "fraction_plotted")
  list(
    "niche_composition_single_niche_cells.csv" = comp[, ..cols],
    "niche_pair_interface_fraction.csv" = pairs[, ..cols]
  )
}

# ---- cell-level DE + Enrichr (panel d) --------------------------------------------------------------------------
PREPOST_DE_DIR <- file.path(ROUND_6_ROOT, "results/figures/deg_glp1_expo/cell_lv")
PREPOST_DE_EXPORT_DIR <- file.path(PREPOST_DE_DIR, "enricher_external_inputs")
PREPOST_DE_P_CUTOFF <- 0.05
PREPOST_DE_FC_CUTOFF <- 0.5
PREPOST_DE_CONTRASTS <- list(
  list(ct = "Malignancy", tp = "Pre"),
  list(ct = "Malignancy", tp = "Post"),
  list(ct = "Macrophage", tp = "Pre"),
  list(ct = "Macrophage", tp = "Post")
)
PREPOST_DE_ARMS <- c("Not-Exposed" = "GLP1_not_expo", "Exposed" = "GLP1_expo")
PREPOST_DE_GENES_HIDDEN <- c("HBA1", "HBA2", "HBB")

.prepost_read_genes <- function(path) {
  g <- unique(trimws(readLines(path, warn = FALSE)))
  g[nzchar(g)]
}

#' Everything the DE panels read, one entry per contrast (<cell type>_<timepoint>_expo_vs_not).
prepost_de_inputs <- function() {
  out <- lapply(PREPOST_DE_CONTRASTS, function(r) {
    slug <- paste0(r$ct, "_", r$tp, "_expo_vs_not")
    deg_path <- list.files(file.path(PREPOST_DE_DIR, slug), pattern = "_full_DEG_table\\.csv$", full.names = TRUE)
    if (length(deg_path) == 0L) stop("No DEG table for ", slug)
    export <- file.path(PREPOST_DE_EXPORT_DIR, slug)
    display <- lapply(PREPOST_DE_ARMS, function(arm) {
      path <- file.path(export, "outs", arm, "enrichr_display_terms.csv")
      if (!file.exists(path)) stop("Missing enrichr display terms: ", paper_display_path(path))
      utils::read.csv(path, stringsAsFactors = FALSE)
    })
    list(
      ct = r$ct, tp = r$tp, slug = slug,
      deg_path = deg_path[[1L]],
      deg = utils::read.csv(deg_path[[1L]], stringsAsFactors = FALSE),
      manifest = utils::read.csv(file.path(PREPOST_DE_DIR, slug, "run_manifest.csv"), stringsAsFactors = FALSE),
      genes = list(
        "Not-Exposed" = .prepost_read_genes(file.path(export, "top30_Not-Exposed_genes.txt")),
        "Exposed" = .prepost_read_genes(file.path(export, "top30_Exposed_genes.txt"))
      ),
      display = display
    )
  })
  stats::setNames(out, vapply(out, `[[`, character(1), "slug"))
}

#' Tables behind the DE panel: contrast summary, Enrichr terms as drawn, top-30 input gene lists, full DE tables.
prepost_de_tables <- function(de = prepost_de_inputs()) {
  summary <- rbindlist(lapply(de, function(x) {
    d <- x$deg
    sig <- !is.na(d$padj) & d$padj < PREPOST_DE_P_CUTOFF
    m <- x$manifest[1L, ]
    n_cells <- stats::setNames(c(m$n_cells_group_1, m$n_cells_group_2), c(m$group_1, m$group_2))
    data.table(
      contrast = x$slug, cell_type = x$ct, timepoint = x$tp,
      test = "cell-level Wilcoxon, Exposed vs Not-Exposed (logFC > 0 = higher in Exposed)",
      n_cells_not_exposed = unname(n_cells["Not-Exposed"]),
      n_cells_exposed = unname(n_cells["Exposed"]),
      n_genes_tested = nrow(d),
      n_padj_lt_0.05 = sum(sig),
      n_up_exposed_padj_lt_0.05_absLFC_ge_0.5 = sum(sig & d$logFC >= PREPOST_DE_FC_CUTOFF),
      n_up_not_exposed_padj_lt_0.05_absLFC_ge_0.5 = sum(sig & d$logFC <= -PREPOST_DE_FC_CUTOFF)
    )
  }))
  enrichr <- rbindlist(lapply(de, function(x) {
    rbindlist(lapply(names(x$display), function(arm) {
      d <- as.data.table(x$display[[arm]])
      if (nrow(d) == 0L) return(NULL)
      cbind(contrast = x$slug, cell_type = x$ct, timepoint = x$tp, gene_list = paste0("top-30 ", arm), d)
    }), fill = TRUE)
  }), fill = TRUE)
  top30 <- rbindlist(lapply(de, function(x) {
    rbindlist(lapply(names(x$genes), function(arm) {
      data.table(contrast = x$slug, cell_type = x$ct, timepoint = x$tp, gene_list = paste0("top-30 ", arm),
                 rank = seq_along(x$genes[[arm]]), gene = x$genes[[arm]])
    }))
  }))
  full <- stats::setNames(
    lapply(de, `[[`, "deg_path"),
    vapply(de, function(x) paste0("deg_full_", x$ct, "_", x$tp, ".csv"), character(1))
  )
  c(
    list(
      "de_contrast_summary.csv" = summary,
      "enrichr_hallmark_terms.csv" = enrichr,
      "top30_gene_lists.csv" = top30
    ),
    full
  )
}

#' Tag a panel for the composite (bold lower-case letter, top left).
prepost_tag_panel <- function(p, letter) {
  patchwork::wrap_elements(full = p) + labs(tag = letter) + patchwork_tag_theme()
}
