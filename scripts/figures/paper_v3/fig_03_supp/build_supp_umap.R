# Figure 3 supplement panels g-i: UMAP after Harmony on Patient_Sample_Unified (UMAP1/2_smpharmony from
# cellmetadata__umap.parquet), coloured by cell type, Patient_Sample_Unified and GLP1 exposure.
suppressPackageStartupMessages({
  library(arrow)
  library(scattermore)
})
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/fig_03_supp/fig03_supp_common.R"))

supp_umap_cells <- function() {
  keys <- c("Sample", "Cell_ID")
  read_part <- function(name, cols) {
    as.data.table(read_parquet(file.path(FIG03_SUPP_PARTS_DIR, paste0("cellmetadata__", name, ".parquet")),
                               col_select = all_of(c(keys, cols))))
  }
  cells <- read_part("umap", c("UMAP1_smpharmony", "UMAP2_smpharmony"))
  cells <- merge(cells, read_part("base", c("qc", "Inst_Celltype")), by = keys)
  cells <- merge(cells, read_part("paper_sample_unit", "Patient_Sample_Unified"), by = keys)
  map_dt <- supp_unit_map()
  cells <- cells[qc == "Good quality" & Sample %in% map_dt$Sample & !is.na(UMAP1_smpharmony)]
  cells[, Inst_Celltype := factor(supp_relabel_celltype(Inst_Celltype), levels = CELLTYPE_ORDER)]
  cells <- merge(cells, map_dt[, .(Sample, GLP1_expo)], by = "Sample")
  cells[, Patient_Sample_Unified := factor(Patient_Sample_Unified, levels = supp_unit_levels(map_dt))]
  set.seed(42)
  cells <- cells[sample.int(.N)]
  cells[]
}

supp_umap_tables <- function(cells) {
  dir.create(FIG03_SUPP_TABLES_DIR, recursive = TRUE, showWarnings = FALSE)
  fwrite(cells[, .(n_cells = .N), by = .(Patient_Sample_Unified, GLP1_expo)][order(Patient_Sample_Unified)],
         file.path(FIG03_SUPP_TABLES_DIR, "umap_cells_by_unit.csv"))
  fwrite(cells[, .(n_cells = .N), by = Inst_Celltype][order(Inst_Celltype)],
         file.path(FIG03_SUPP_TABLES_DIR, "umap_cells_by_celltype.csv"))
}

.supp_umap_one <- function(cells, colour_col, colours, title, legend_ncol, base_size, pixels) {
  ggplot(cells, aes(UMAP1_smpharmony, UMAP2_smpharmony, colour = .data[[colour_col]])) +
    geom_scattermore(pointsize = 0, pixels = pixels, alpha = 0.6) +
    scale_colour_manual(values = colours, name = NULL, drop = TRUE,
                        guide = guide_legend(ncol = legend_ncol, override.aes = list(size = 1.2, alpha = 1))) +
    coord_fixed() +
    labs(x = "UMAP1", y = "UMAP2", title = title) +
    theme_nature_composite(base_size) +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title = element_text(size = base_size - 1),
          plot.title = element_text(size = base_size, face = "bold"),
          legend.position = "bottom", legend.key.size = unit(5, "pt"),
          legend.text = element_text(size = base_size - 2.5, margin = margin(l = 1)),
          legend.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(2, "pt"))
}

#' Named list g, h, i of UMAP ggplots.
build_supp_panels_umap <- function(cells = supp_umap_cells(), base_size = NATURE_COMPOSITE_BASE_SIZE,
                                   pixels = c(1400, 1400)) {
  supp_umap_tables(cells)
  n <- format(nrow(cells), big.mark = ",")
  units <- levels(droplevels(cells$Patient_Sample_Unified))
  list(
    g = .supp_umap_one(cells, "Inst_Celltype", CELLTYPE_COLORS, paste0("Cell type (n = ", n, ")"), 2, base_size, pixels),
    h = .supp_umap_one(cells, "Patient_Sample_Unified", supp_unit_colors(units),
                       sprintf("Patient_Sample_Unified (%d units)", length(units)), 3, base_size, pixels),
    i = .supp_umap_one(cells, "GLP1_expo", SUPP_EXPO_COLORS, "GLP1 exposure", 1, base_size, pixels)
  )
}
