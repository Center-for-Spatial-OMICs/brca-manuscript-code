# Supplementary Figure 3f (paper_v4): single-file interactive view of the malignant GLP1R+ % per
# Patient_Sample_Unified. Inlines Plotly.js, the unit table and the panel colours into
# html/malig_glp1r_interactive_template.html. The default view ("RCB -> GLP1R+ % (panel f)") is the static panel f:
# grouped by RCB, descending GLP1R+ %, all four annotation tracks on. Ported from
# test/GLP1R_cutoffs/GLP1_PerSmp_MaligOnly/build_plot4_interactive_html.R.
# Requires fig03s_glp1r_common.R.
FIG03S_F_HTML_TEMPLATE <- file.path(
  Sys.getenv("PAPER_V4_SCRIPT_ROOT", unset = file.path(ROUND_6_ROOT, "scripts/figures/paper_v4")),
  "fig_03_supp/html/malig_glp1r_interactive_template.html"
)
FIG03S_F_HTML <- file.path(FIG03_SUPP_OUTPUT_ROOT, "panel_F", "interactive.html")

# Label text colour from RCB on a white-to-red gradient; RCB 0 (near white) is printed black.
.fig03s_rcb_label_color <- function(rcb) {
  x <- suppressWarnings(as.numeric(as.character(rcb)))
  pal <- grDevices::colorRampPalette(c("#F7FBFF", "#C6DBEF", "#FD8D3C", "#A50F15"))(101)
  out <- rep("#000000", length(x))
  ok <- !is.na(x) & x > 0
  out[ok] <- pal[round(pmin(3, x[ok]) / 3 * 100) + 1L]
  out
}

.fig03s_inject <- function(text, placeholder, value) {
  at <- regexpr(placeholder, text, fixed = TRUE)
  if (at < 0L) stop("Template placeholder not found: ", placeholder)
  paste0(substr(text, 1L, at - 1L), value, substr(text, at + attr(at, "match.length"), nchar(text)))
}

# JSON is embedded in <script>; keep "</" sequences from closing the tag early.
.fig03s_json <- function(x) {
  gsub("</", "<\\/", as.character(jsonlite::toJSON(x, auto_unbox = TRUE, na = "null", digits = NA)), fixed = TRUE)
}

build_malig_glp1r_html <- function(tabs = supp_malig_glp1r_tables(), out_path = FIG03S_F_HTML,
                                   template_path = FIG03S_F_HTML_TEMPLATE) {
  u <- copy(tabs$units[n_malig > 0L & is.finite(frac_pos_malig)])
  setorder(u, rank_overall)
  rows <- data.frame(
    unit = u$Patient_Sample_Unified, samples = u$Sample_ID_use, patient = u$Patient_ID,
    pre_post = u$Pre_post, expo = u$expo, drug = u$Patient_details_drug, drug_short = u$drug_short,
    rcb = as.character(u$RCB), rcb_num = suppressWarnings(as.numeric(as.character(u$RCB))),
    rcb_label_color = .fig03s_rcb_label_color(u$RCB),
    n_malig = as.integer(u$n_malig), n_pos = as.integer(u$n_malig_pos), frac = u$frac_pos_malig,
    bar_order = as.integer(u$rank_overall), stringsAsFactors = FALSE
  )
  kw <- tabs$kw
  levels <- lapply(FIG03S_F_TRACKS, `[[`, "levels")
  config <- list(
    file_stem = "supp_fig_03f_malig_glp1r",
    subtitle = paste(
      "Bars: % GLP1R+ among malignant cells (Inst_Celltype == Malignancy, good-quality cells; production GLP1R_pos).",
      "Default view = Supplementary Figure 3f (grouped by RCB, descending GLP1R+ %, all tracks).",
      "Exploratory Kruskal-Wallis tests (malignant GLP1R+ fraction ~ track, unadjusted):",
      paste0(paste(paste0(kw$track_label, " ", sub("KW ", "", kw$kw_p_label)), collapse = "; "), ".")
    ),
    footer = paste0(
      "Generated ", format(Sys.time(), "%Y-%m-%d %H:%M %Z"), " from ",
      paper_display_path(FIG03S_F_UNIT_TABLE), " (", nrow(rows), " Patient_Sample_Unified units).",
      " Track colours match Supplementary Figure 3f; label text follows RCB (RCB 0 = black)."
    ),
    levels = levels,
    colors = c(list(gold = FIG03S_F_BAR_COLOR), lapply(FIG03S_F_TRACK_COLORS, as.list)),
    rcb_label_colors = as.list(stats::setNames(.fig03s_rcb_label_color(levels$rcb), levels$rcb))
  )

  plotly_js_path <- system.file("htmlwidgets/lib/plotlyjs/plotly-latest.min.js", package = "plotly")
  if (!nzchar(plotly_js_path)) stop("plotly.js not found; install the R package 'plotly'.")
  plotly_js <- paste(readLines(plotly_js_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  plotly_js <- gsub("</script", "<\\/script", plotly_js, fixed = TRUE)

  html <- paste(readLines(template_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  html <- .fig03s_inject(html, "/*__PLOTLY_JS__*/", plotly_js)
  html <- .fig03s_inject(html, "/*__DATA_JSON__*/null", .fig03s_json(rows))
  html <- .fig03s_inject(html, "/*__CONFIG_JSON__*/null", .fig03s_json(config))
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  writeLines(html, out_path, useBytes = TRUE)
  message("Wrote ", paper_display_path(out_path), " (single file, ", nrow(rows), " units)")
  invisible(out_path)
}
