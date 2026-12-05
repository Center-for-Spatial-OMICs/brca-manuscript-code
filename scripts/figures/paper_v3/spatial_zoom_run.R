#!/usr/bin/env Rscript
`%||%` <- function(x, y) if (is.null(x)) y else x
# Run spatial zoom from YAML; delegates to query scripts, then stages paper_v3 outputs.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("Usage: Rscript spatial_zoom_run.R <config.yaml>")
}
cfg_path <- args[[1L]]
if (!requireNamespace("yaml", quietly = TRUE)) {
  stop("Install R package 'yaml' to read config.")
}
cfg <- yaml::read_yaml(cfg_path)
round6 <- Sys.getenv("BRCA_GLP1_ROOT", ".")
source(file.path(round6, "scripts/figures/paper_v3/shared/paper_v3_plot_helpers.R"))
query_type <- cfg$query_type %||% "interface_malig_pair"
if (!identical(query_type, "interface_malig_pair")) {
  stop("Unsupported query_type: ", query_type)
}
panels <- cfg$panels
samples <- vapply(panels, function(p) p$sample, character(1L))
Sys.setenv(SPATIAL_ZOOM_ONLY_SAMPLES = paste(samples, collapse = ","))
script <- file.path(round6, "scripts/figures/spatial_zoom_query_interface_malig_pair.R")
status <- system2("Rscript", script, stdout = "", stderr = "")
if (!identical(status, 0L)) {
  stop("Spatial zoom query failed with status ", status)
}
out_dir <- cfg$output_dir
dir.create(out_dir, recursive = TRUE, showWarnings = TRUE)
dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
query_slug <- cfg$query_slug
base_plot <- file.path(round6, "results/figures/spatial_zoom_plot", query_slug)
layers <- cfg$layers
for (panel in panels) {
  group <- panel$group
  sample <- panel$sample
  stem <- paste0(
    "spatial_zoom_interface_malig_pair_", group, "_", sample
  )
  for (layer in layers) {
    suffix <- layer$stem_suffix
    src_png <- file.path(base_plot, paste0(stem, "_", suffix, ".png"))
    src_pdf <- file.path(base_plot, paste0(stem, "_", suffix, ".pdf"))
    if (!file.exists(src_png)) stop("Missing plot: ", src_png)
    file.copy(src_png, file.path(out_dir, "figure.png"), overwrite = TRUE)
    if (file.exists(src_pdf)) {
      file.copy(src_pdf, file.path(out_dir, "figure.pdf"), overwrite = TRUE)
    }
  }
}
table_path <- file.path(base_plot, "table_from_plot.csv")
if (file.exists(table_path)) {
  dt <- data.table::fread(table_path)
  dt <- dt[sample %in% samples]
  data.table::fwrite(dt, file.path(out_dir, "tables", "table_from_plot.csv"))
  data.table::fwrite(dt, file.path(out_dir, "tables", "fov_selection.csv"))
}
query_lines <- c(
  paste0("Config: ", cfg_path),
  paste0("Query slug: ", query_slug),
  paste0("Generated: ", format(Sys.time(), tz = "UTC", usetz = TRUE)),
  paste0("Samples: ", paste(samples, collapse = ", ")),
  paste0("Layers: ", paste(vapply(layers, function(l) l$feature, character(1)), collapse = ", ")),
  paste0("Upstream script: ", script)
)
# query_file (optional, relative to output_dir) moves the panel query out of the panel root, e.g. tables/.
writeLines(paper_display_path(query_lines), file.path(out_dir, cfg$query_file %||% "QUERY.txt"))
writeLines(paper_display_path(readLines(cfg_path)), file.path(out_dir, "tables", "panel_D_config.yaml"))
message("Staged panel output: ", out_dir)
