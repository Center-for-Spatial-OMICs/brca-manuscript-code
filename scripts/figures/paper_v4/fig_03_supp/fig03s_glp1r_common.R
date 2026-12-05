# Supplementary Figure 3f (paper_v4): malignant GLP1R+ % per Patient_Sample_Unified with clinical annotations.
# Shared by the static panel (build_supp_panel_f_malig_glp1r_rcb.R) and the interactive HTML
# (build_malig_glp1r_html.R). Ported from test/GLP1R_cutoffs/GLP1_PerSmp_MaligOnly (run_glp1_per_smp_malig_only.R,
# per_smp_style.R). Counts come from the production GLP1R_pos call in the cell metadata; nothing is recomputed upstream.
# Requires fig_03_supp/fig03_supp_common.R (paper_v3) to be sourced first.
source(file.path(ROUND_6_ROOT, "scripts/utils/load_sample_helpers.R"))

FIG03S_F_TABLES_DIR <- file.path(FIG03_SUPP_OUTPUT_ROOT, "panel_F", "tables")
FIG03S_F_UNIT_TABLE <- file.path(FIG03S_F_TABLES_DIR, "malig_glp1r_by_unit.csv")
FIG03S_F_KW_TABLE <- file.path(FIG03S_F_TABLES_DIR, "kw_tests.csv")

# Annotation tracks: column in the unit table, display label, levels (in display order).
FIG03S_F_TRACKS <- list(
  pre_post = list(col = "Pre_post", label = "Pre/Post", levels = c("Pre", "Post")),
  expo = list(col = "expo", label = "GLP1 exposure", levels = c("Not-Exposed", "Exposed")),
  rcb = list(col = "RCB", label = "RCB", levels = c("0", "1", "2", "3")),
  drug_short = list(col = "drug_short", label = "Drug label",
                    levels = c("GLP1", "DPP4i", "Not exposed"))
)

# Pre/Post, RCB and drug colours as in the source plots; exposure uses the paper colours of panels a and d.
FIG03S_F_TRACK_COLORS <- list(
  pre_post = c(Pre = "#4393C3", Post = "#E6550D"),
  expo = c("Not-Exposed" = unname(SUPP_EXPO_COLORS[["GLP1-Not-Exposed"]]),
           Exposed = unname(SUPP_EXPO_COLORS[["GLP1-Exposed"]])),
  rcb = c("0" = "#2171B5", "1" = "#6BAED6", "2" = "#FD8D3C", "3" = "#CB181D"),
  drug_short = c(GLP1 = "#D62728", DPP4i = "#FF7F0E", "Not exposed" = "#BDBDBD")
)
FIG03S_F_BAR_COLOR <- GLP1R_GOLD_COLOR

.fig03s_drug_short <- function(x) {
  fcase(
    x == "GLP1 exposed", "GLP1",
    x == "DPP4i exposed", "DPP4i",
    x == "Not exposed", "Not exposed",
    x == "Not exposed (match control group)", "Not exposed",
    default = x
  )
}

#' One row per Patient_Sample_Unified: counts of malignant and GLP1R+ malignant cells, RCB and drug label.
.fig03s_count_units <- function() {
  map_dt <- supp_unit_map()
  cells <- load_current_cellmetadata(announce = FALSE, restrict_samples = map_dt$Sample)
  cells <- cells[qc == "Good quality" & Sample %in% map_dt$Sample,
                 .(Patient_Sample_Unified, Inst_Celltype, pos = GLP1R_pos %in% c(TRUE, 1L))]
  counts <- cells[, .(
    n_cells = .N,
    n_malig = sum(Inst_Celltype == "Malignancy"),
    n_malig_pos = sum(Inst_Celltype == "Malignancy" & pos)
  ), by = Patient_Sample_Unified]

  sample_meta <- prepare_sample_metadata_table(SAMPLE_METADATA_CSV)
  core <- merge(
    map_dt[, .(Sample_ID_use = Sample, Patient_Sample_Unified = as.character(Patient_Sample_Unified))],
    sample_meta[, .(Sample_ID_use, Patient_details_drug = trimws(as.character(Patient_details_drug)),
                    RCB = as.character(RCB_ResidualCancerBurdenScore))],
    by = "Sample_ID_use", all.x = TRUE
  )
  if (anyNA(core$Patient_details_drug) || anyNA(core$RCB)) {
    stop("Missing drug label or RCB for: ",
         paste(core[is.na(Patient_details_drug) | is.na(RCB), Sample_ID_use], collapse = ", "))
  }
  bad <- core[, .(n = uniqueN(paste(Patient_details_drug, RCB))), by = Patient_Sample_Unified][n > 1L]
  if (nrow(bad) > 0L) {
    stop("Inconsistent drug label or RCB within: ", paste(bad$Patient_Sample_Unified, collapse = ", "))
  }
  clin <- core[, .(
    Sample_ID_use = paste(sort(Sample_ID_use), collapse = "; "),
    Patient_details_drug = Patient_details_drug[1L],
    RCB = RCB[1L]
  ), by = Patient_Sample_Unified]

  units <- unique(map_dt[, .(Patient_Sample_Unified = as.character(Patient_Sample_Unified), Patient_ID,
                             Pre_post = as.character(Pre_post),
                             expo = sub("GLP1-", "", as.character(GLP1_expo)))])
  out <- merge(merge(units, clin, by = "Patient_Sample_Unified"), counts, by = "Patient_Sample_Unified")
  out[, drug_short := .fig03s_drug_short(Patient_details_drug)]
  out[, frac_pos_malig := fifelse(n_malig > 0L, n_malig_pos / n_malig, NA_real_)]
  out[, pct_pos_malig := 100 * frac_pos_malig]
  setorder(out, -frac_pos_malig, Patient_ID, Patient_Sample_Unified)
  out[, rank_overall := seq_len(.N)]
  setcolorder(out, c("Patient_Sample_Unified", "Patient_ID", "Sample_ID_use", "Pre_post", "expo",
                     "Patient_details_drug", "drug_short", "RCB", "n_cells", "n_malig", "n_malig_pos",
                     "frac_pos_malig", "pct_pos_malig", "rank_overall"))
  out[]
}

#' Kruskal-Wallis test of malignant GLP1R+ fraction against each annotation track (exploratory, unadjusted).
.fig03s_kw_tests <- function(units) {
  u <- units[n_malig > 0L & is.finite(frac_pos_malig)]
  rbindlist(lapply(names(FIG03S_F_TRACKS), function(k) {
    tr <- FIG03S_F_TRACKS[[k]]
    g <- factor(u[[tr$col]])
    p <- if (nlevels(g) >= 2L) suppressWarnings(stats::kruskal.test(u$frac_pos_malig ~ g)$p.value) else NA_real_
    data.table(track = k, track_label = tr$label, factor_col = tr$col, n_units = nrow(u),
               n_levels = nlevels(g), kw_p = p)
  }))[, kw_p_label := fifelse(kw_p < 0.001, "KW p < 0.001", sprintf("KW p = %.3f", kw_p))][]
}

#' Unit table + KW tests. Read from panel_F/tables; recounted from the cell metadata when missing,
#' when force = TRUE or with FORCE_TABLES=1.
supp_malig_glp1r_tables <- function(force = identical(Sys.getenv("FORCE_TABLES"), "1")) {
  if (!force && file.exists(FIG03S_F_UNIT_TABLE) && file.exists(FIG03S_F_KW_TABLE)) {
    units <- fread(FIG03S_F_UNIT_TABLE, colClasses = list(character = "RCB"))
    return(list(units = units, kw = fread(FIG03S_F_KW_TABLE)))
  }
  message("Panel f: counting malignant GLP1R+ cells per sample from the cell metadata ...")
  units <- .fig03s_count_units()
  kw <- .fig03s_kw_tests(units)
  dir.create(FIG03S_F_TABLES_DIR, recursive = TRUE, showWarnings = FALSE)
  fwrite(units, FIG03S_F_UNIT_TABLE)
  fwrite(kw, FIG03S_F_KW_TABLE)
  list(units = units, kw = kw)
}
