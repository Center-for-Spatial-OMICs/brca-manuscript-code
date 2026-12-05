# Figure 3 supplement panel f: cell-type proportions, one bar per Patient_Sample_Unified, split by GLP1 exposure
# and Pre/Post. Plot data: master_celltype_proportion_by_drug_table.csv (run_supp_composition_unified_master.R;
# good-quality cells, GLP1R strata pooled).
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/fig_03_supp/fig03_supp_common.R"))

SUPP_COMPOSITION_TABLE <- file.path(
  PAPER_V3_FIG_DIRS$fig_03,
  "Supp_fig/staging/composition_all_cells/master_celltype_proportion_by_drug_table.csv"
)

supp_composition_table <- function() {
  dt <- fread(SUPP_COMPOSITION_TABLE)
  dt[, Inst_Celltype := supp_relabel_celltype(Inst_Celltype)]
  dt <- dt[, .(n_cells = sum(n_cells)), by = .(Patient_Sample_Unified, Pre_post, Patient_details_drug_2, Inst_Celltype, total_cells)]
  dt[, cell_prop := n_cells / total_cells]
  dir.create(FIG03_SUPP_TABLES_DIR, recursive = TRUE, showWarnings = FALSE)
  fwrite(dt, file.path(FIG03_SUPP_TABLES_DIR, "composition_by_unit.csv"))
  dt
}

build_supp_panel_f_composition <- function(base_size = NATURE_COMPOSITE_BASE_SIZE) {
  dt <- supp_composition_table()
  map_dt <- supp_unit_map()
  units <- supp_unit_levels(map_dt)
  missing <- setdiff(units, dt$Patient_Sample_Unified)
  if (length(missing) > 0) stop("Composition table lacks units: ", paste(missing, collapse = ", "))
  dt <- dt[Patient_Sample_Unified %in% units]
  dt[, Patient_Sample_Unified := factor(Patient_Sample_Unified, levels = units)]
  dt[, GLP1_expo := factor(paste0("GLP1-", Patient_details_drug_2), levels = SUPP_EXPO_LEVELS)]
  dt[, Pre_post := factor(Pre_post, levels = SUPP_PREPOST_LEVELS)]
  dt[, Inst_Celltype := factor(Inst_Celltype, levels = CELLTYPE_ORDER)]
  n_cells <- unique(dt[, .(Patient_Sample_Unified, GLP1_expo, Pre_post, total_cells)])
  ggplot(dt, aes(Patient_Sample_Unified, cell_prop, fill = Inst_Celltype)) +
    geom_col(width = 0.85, colour = "white", linewidth = 0.1) +
    geom_text(data = n_cells, aes(Patient_Sample_Unified, 1.01, label = format(total_cells, big.mark = ",")),
              inherit.aes = FALSE, angle = 90, hjust = 0, size = (base_size - 2.5) / .pt) +
    facet_grid(cols = vars(GLP1_expo, Pre_post), scales = "free_x", space = "free_x",
               labeller = labeller(GLP1_expo = function(x) sub("GLP1-", "", x))) +
    scale_fill_manual(values = CELLTYPE_COLORS, name = "Cell type", drop = FALSE) +
    scale_y_continuous(labels = function(x) paste0(round(100 * x), "%"), breaks = seq(0, 1, 0.25),
                       expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 1.24), clip = "off") +
    labs(x = NULL, y = "Cell proportion",
         title = "Cell-type composition per Patient_Sample_Unified (good-quality cells; n cells above bars)") +
    theme_nature_composite(base_size) +
    theme(plot.title = element_text(size = base_size, face = "bold"),
          axis.text.x = element_text(angle = 60, hjust = 1, size = base_size - 2),
          strip.background = element_rect(fill = "grey92", colour = NA),
          strip.text = element_text(size = base_size - 1, margin = margin(1.5, 0, 1.5, 0)),
          panel.spacing.x = unit(3, "pt"),
          legend.key.size = unit(6, "pt"), legend.text = element_text(size = base_size - 1.5),
          legend.box.spacing = unit(3, "pt"))
}
