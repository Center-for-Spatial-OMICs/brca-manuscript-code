# Shared export helpers for paper_v3 figure panels.
source(file.path(Sys.getenv("BRCA_GLP1_ROOT", "."), "scripts/figures/paper_v3/paper_v3_config.R"))

PAPER_V3_PNG_DPI <- 300L

paper_v3_fig_root <- function(fig_key) {
  root <- PAPER_V3_FIG_DIRS[[fig_key]]
  if (is.null(root) || !nzchar(root)) {
    stop("Unknown fig_key: ", fig_key)
  }
  root
}

paper_v3_panel_dir <- function(fig_key, panel_id) {
  file.path(paper_v3_fig_root(fig_key), panel_id)
}

paper_v3_ensure_panel_dirs <- function(fig_key, panel_id) {
  out_dir <- paper_v3_panel_dir(fig_key, panel_id)
  dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
  out_dir
}

paper_v3_save_ggplot <- function(
  plot,
  out_dir,
  width,
  height,
  bg = "white",
  dpi = PAPER_V3_PNG_DPI
) {
  pdf_path <- file.path(out_dir, "figure.pdf")
  png_path <- file.path(out_dir, "figure.png")
  ggplot2::ggsave(
    pdf_path,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    device = grDevices::cairo_pdf,
    bg = bg,
    limitsize = FALSE
  )
  ggplot2::ggsave(
    png_path,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    bg = bg,
    limitsize = FALSE
  )
  invisible(list(pdf = pdf_path, png = png_path))
}

paper_v3_save_patchwork <- function(
  plot,
  out_dir,
  width,
  height,
  bg = "white",
  dpi = PAPER_V3_PNG_DPI
) {
  paper_v3_save_ggplot(plot, out_dir, width, height, bg = bg, dpi = dpi)
}

#' Text shipped next to figures must not expose machine-specific prefixes: paths start at BrCa_GLP1/.
paper_display_path <- function(x) {
  gsub("(/[^/[:space:]\"'`()]+)*/BrCa_GLP1/", "BrCa_GLP1/", x)
}

paper_v3_write_query <- function(out_dir, lines) {
  writeLines(paper_display_path(lines), file.path(out_dir, "QUERY.txt"))
}

#' One folder per panel: <fig_dir>/panel_<LETTER>/figure.{pdf,png} (the panel as drawn in the composite, at its
#' cell size) and tables/ with the data behind it. `tables` is a named list (file name -> data.frame, written as
#' CSV, or -> path of an existing file, copied). `plot = NULL` writes tables only.
paper_write_panel <- function(fig_dir, letter, plot = NULL, width = NULL, height = NULL, tables = list(),
                              bg = "white") {
  panel_dir <- file.path(fig_dir, paste0("panel_", toupper(letter)))
  dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
  if (length(tables) > 0L) {
    dir.create(file.path(panel_dir, "tables"), showWarnings = FALSE)
  }
  if (!is.null(plot)) {
    paper_v3_save_ggplot(plot, panel_dir, width, height, bg = bg)
  }
  for (nm in names(tables)) {
    x <- tables[[nm]]
    dest <- file.path(panel_dir, "tables", nm)
    if (is.character(x) && length(x) == 1L) {
      if (!file.exists(x)) stop("Panel ", letter, " table source missing: ", x)
      file.copy(x, dest, overwrite = TRUE, copy.date = TRUE)
    } else {
      data.table::fwrite(as.data.frame(x), dest)
    }
  }
  invisible(panel_dir)
}

paper_v3_copy_if_exists <- function(src, dest_dir, dest_name = basename(src)) {
  if (!file.exists(src)) {
    return(FALSE)
  }
  dest <- file.path(dest_dir, dest_name)
  file.copy(src, dest, overwrite = TRUE)
  dest
}

paper_v3_raster_panel_from_png <- function(png_path) {
  if (!requireNamespace("png", quietly = TRUE)) {
    stop("Install R package 'png' for cmap composites.")
  }
  img <- png::readPNG(png_path)
  ggplot2::ggplot() +
    ggplot2::annotation_raster(img, xmin = 0, xmax = 1, ymin = 0, ymax = 1) +
    ggplot2::theme_void() +
    ggplot2::coord_fixed(ratio = ncol(img) / nrow(img), expand = FALSE)
}
