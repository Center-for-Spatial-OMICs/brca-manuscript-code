# Figure 3 supplement panels c (cross-unit profile similarity) and d (replication AUROC vs permutation null).
# Per-core Wilcoxon AUC signature profiles (paper-cohort replication run) are averaged over the cores of each
# Patient_Sample_Unified, then re-scored with the existing MetaNeighbor-style helpers (no Seurat reload).
suppressPackageStartupMessages(library(arrow))
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/fig_03_supp/fig03_supp_common.R"))
source(file.path(ROUND_6_ROOT, "scripts/cell_typing/celltype_replication_helpers.R"))

SUPP_REPL_PROFILES <- file.path(ROUND_6_ROOT,
                                "results/cell_typing/replication_paper_cohort/celltype_signature_profiles_auc.parquet")
SUPP_REPL_CORE_RESULT <- file.path(ROUND_6_ROOT, "results/cell_typing/replication_paper_cohort/replication_result.rds")
SUPP_REPL_N_HVG <- 2000L
SUPP_REPL_N_PERM <- 1000L

#' Unit x cell type AUC profile matrix (rows keyed "unit||cell_type"), averaged over cores within a unit.
supp_unit_auc_profiles <- function(map_dt = supp_unit_map()) {
  prof <- as.data.table(read_parquet(SUPP_REPL_PROFILES))
  key_parts <- tstrsplit(prof$profile_key, "||", fixed = TRUE)
  prof[, `:=`(Sample = key_parts[[1]], cell_type = key_parts[[2]], profile_key = NULL)]
  prof <- merge(prof, map_dt[, .(Sample, Patient_Sample_Unified = as.character(Patient_Sample_Unified))],
                by = "Sample")
  genes <- setdiff(names(prof), c("Sample", "cell_type", "Patient_Sample_Unified"))
  n_cores <- prof[, .(n_cores = .N), by = .(Patient_Sample_Unified, cell_type)]
  avg <- prof[, lapply(.SD, mean), by = .(Patient_Sample_Unified, cell_type), .SDcols = genes]
  mat <- as.matrix(avg[, ..genes])
  rownames(mat) <- profile_key(avg$Patient_Sample_Unified, avg$cell_type)
  attr(mat, "n_cores") <- n_cores
  mat
}

#' Replication statistics at the unit level; cached in tables/replication_unified.rds unless force = TRUE.
supp_replication_unified <- function(force = FALSE) {
  dir.create(FIG03_SUPP_TABLES_DIR, recursive = TRUE, showWarnings = FALSE)
  rds <- file.path(FIG03_SUPP_TABLES_DIR, "replication_unified.rds")
  if (!force && file.exists(rds)) return(readRDS(rds))
  mat <- supp_unit_auc_profiles()
  res <- run_replication_check(profiles = mat, cell_type_order = CELLTYPE_ORDER, n_hvg = SUPP_REPL_N_HVG,
                               center_by_sample = TRUE, n_perm = SUPP_REPL_N_PERM, seed = 0L,
                               label = "AUC signature (Patient_Sample_Unified)")
  res$profiles <- mat
  res$n_units <- length(unique(vapply(res$keys, function(k) k$sample, character(1))))
  core <- readRDS(SUPP_REPL_CORE_RESULT)
  res$core_level <- list(mean_auroc = core$mean_auroc, accuracy = core$accuracy, p_empirical = core$p_empirical,
                         n_profiles = length(core$keys))
  saveRDS(res, rds)

  per_ct <- data.table(cell_type = names(res$auroc_per_celltype), auroc_unit = unname(res$auroc_per_celltype))
  per_ct[, auroc_core := unname(core$auroc_per_celltype[cell_type])]
  per_ct[, n_units := vapply(cell_type, function(ct) sum(vapply(res$keys, function(k) k$cell_type == ct, TRUE)), 1L)]
  fwrite(per_ct[order(match(cell_type, CELLTYPE_ORDER))], file.path(FIG03_SUPP_TABLES_DIR, "replication_auroc_per_celltype.csv"))
  fwrite(data.table(metric = c("n_units", "n_profiles", "mean_auroc", "null_mean", "null_max", "p_empirical",
                               "best_match_accuracy", "within_mean", "between_mean",
                               "core_mean_auroc", "core_accuracy", "core_n_profiles"),
                    value = c(res$n_units, length(res$keys), res$mean_auroc, mean(res$null), max(res$null),
                              res$p_empirical, res$accuracy, res$overlap$within_mean, res$overlap$between_mean,
                              core$mean_auroc, core$accuracy, length(core$keys))),
         file.path(FIG03_SUPP_TABLES_DIR, "replication_summary.csv"))
  fwrite(attr(mat, "n_cores"), file.path(FIG03_SUPP_TABLES_DIR, "replication_profiles_n_cores.csv"))
  res
}

build_supp_panel_c_similarity <- function(res, base_size = NATURE_COMPOSITE_BASE_SIZE) {
  idx <- ordered_profile_indices(res$keys, CELLTYPE_ORDER)
  sim <- res$similarity[idx, idx]
  labels <- vapply(res$keys[idx], function(k) k$cell_type, character(1))
  present <- intersect(CELLTYPE_ORDER, unique(labels))
  n <- length(idx)
  limit <- stats::quantile(abs(sim[upper.tri(sim)]), 0.99, na.rm = TRUE)
  block_sizes <- vapply(present, function(x) sum(labels == x), integer(1))
  block_start <- cumsum(block_sizes) - block_sizes + 1L
  block_mid <- block_start + (block_sizes - 1) / 2
  hm <- data.table(x = rep(seq_len(n), each = n), y = rep(seq_len(n), times = n))
  hm[, value := sim[cbind(y, x)]]
  strip <- data.table(i = seq_len(n), cell_type = factor(labels, levels = present))

  p_main <- ggplot(hm, aes(x, y, fill = value)) +
    geom_raster() +
    geom_vline(xintercept = block_start[-1] - 0.5, linewidth = 0.15) +
    geom_hline(yintercept = block_start[-1] - 0.5, linewidth = 0.15) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                         limits = c(-limit, limit), oob = scales::squish, name = "Spearman\nsimilarity",
                         guide = guide_colourbar(barheight = unit(30, "pt"), barwidth = unit(4, "pt"))) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_reverse(expand = c(0, 0)) +
    theme_void(base_size = base_size) +
    theme(legend.title = element_text(size = base_size - 1), legend.text = element_text(size = base_size - 2))
  p_left <- ggplot(strip, aes(1, i, fill = cell_type)) +
    geom_raster() +
    scale_fill_manual(values = CELLTYPE_COLORS, guide = "none") +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_reverse(breaks = block_mid, labels = paste0(present, " (", block_sizes, ")"), expand = c(0, 0)) +
    theme_void(base_size = base_size) +
    theme(axis.text.y = element_text(size = base_size - 2, hjust = 1, margin = margin(r = 1)))
  p_top <- ggplot(strip, aes(i, 1, fill = cell_type)) +
    geom_raster() +
    scale_fill_manual(values = CELLTYPE_COLORS, guide = "none") +
    scale_x_continuous(expand = c(0, 0)) +
    theme_void()
  wrap_plots(plot_spacer(), p_top, p_left, p_main, ncol = 2, widths = c(0.035, 1), heights = c(0.035, 1),
             guides = "collect") +
    plot_annotation(
      title = sprintf("Cross-sample profile similarity\n(%d profiles, %d units)", length(res$keys), res$n_units),
      theme = theme(plot.title = element_text(face = "bold", size = base_size, hjust = 0.5))
    )
}

build_supp_panel_d_auroc <- function(res, base_size = NATURE_COMPOSITE_BASE_SIZE) {
  present <- intersect(CELLTYPE_ORDER, names(res$auroc_per_celltype))
  df <- data.table(cell_type = factor(present, levels = present), auroc = unname(res$auroc_per_celltype[present]))
  null_rng <- range(res$null)
  ref <- data.table(y = c(0.5, 0.8, res$mean_auroc),
                    ref = factor(c("Chance (0.5)", "Strong (0.8)", sprintf("Mean AUROC = %.2f", res$mean_auroc)),
                                 levels = c("Chance (0.5)", "Strong (0.8)", sprintf("Mean AUROC = %.2f", res$mean_auroc))))
  ggplot(df, aes(cell_type, auroc)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = null_rng[1], ymax = null_rng[2], fill = "grey80", alpha = 0.7) +
    geom_col(aes(fill = cell_type), colour = "black", linewidth = 0.15, width = 0.75, show.legend = FALSE) +
    geom_hline(data = ref, aes(yintercept = y, linetype = ref, colour = ref), linewidth = 0.35) +
    geom_text(aes(label = sprintf("%.2f", auroc)), vjust = -0.5, size = (base_size - 2) / .pt) +
    scale_fill_manual(values = CELLTYPE_COLORS) +
    scale_colour_manual(values = c("black", "darkgreen", "navy"), name = NULL) +
    scale_linetype_manual(values = c("dashed", "dotted", "solid"), name = NULL) +
    coord_cartesian(ylim = c(0.4, 1.03), expand = FALSE) +
    labs(x = NULL, y = "Replication AUROC",
         title = sprintf("Replication vs null (grey, %d permutations); p < %.3f",
                         length(res$null), res$p_empirical)) +
    theme_nature_composite(base_size) +
    theme(plot.title = element_text(size = base_size, face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = base_size - 1.5),
          legend.position = "top", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "pt"),
          legend.key.height = unit(5, "pt"), legend.key.width = unit(12, "pt"),
          legend.text = element_text(size = base_size - 1.5))
}
