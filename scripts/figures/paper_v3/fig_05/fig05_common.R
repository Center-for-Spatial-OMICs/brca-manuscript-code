# Shared constants and label helpers for Figure 5 (GLP1R+ association).
FIG05_GLP1R_RESULTS <- file.path(
  Sys.getenv("BRCA_GLP1_ROOT", "."), "results/GLP1R"
)

FIG05_CELLTYPE_ORDER <- c(
  "Malignancy", "Epithelial_Malignancy_Adj", "Fibroblast", "Pericyte", "Endothelial",
  "Macrophage", "Monocyte", "Conventional dendritic cell", "Plasmacytoid dendritic cell",
  "B cell", "Plasma", "Plasmablast", "T cell CD4", "T cell CD8", "T cell regulatory",
  "NK cell"
)

# Darkest to lightest grey (same order as NICHE_GRAY_COLORS).
FIG05_NICHE_ID_ORDER <- c("3", "1", "0", "2", "4")

FIG05_GROUP_LEVELS <- c(
  "Pre \u00b7 Not-Exposed", "Pre \u00b7 Exposed",
  "Post \u00b7 Not-Exposed", "Post \u00b7 Exposed"
)
FIG05_GROUP_SHORT <- c(
  "Pre \u00b7 Not-Exposed" = "Pre\nNot-Exp.",
  "Pre \u00b7 Exposed" = "Pre\nExp.",
  "Post \u00b7 Not-Exposed" = "Post\nNot-Exp.",
  "Post \u00b7 Exposed" = "Post\nExp."
)
FIG05_EXPO_COLORS <- c("Not-Exposed" = "#4393C3", "Exposed" = "#D6604D")

FIG05_POS_LABEL <- "GLP1R\u207a"
FIG05_NEG_LABEL <- "GLP1R\u207b"

fig05_short_celltype <- function(x) {
  map <- c(
    "Epithelial_Malignancy_Adj" = "Epithelial (malig.-adj.)",
    "Conventional dendritic cell" = "cDC",
    "Plasmacytoid dendritic cell" = "pDC",
    "T cell regulatory" = "Treg",
    "T cell CD4" = "CD4 T",
    "T cell CD8" = "CD8 T"
  )
  x <- as.character(x)
  out <- ifelse(x %in% names(map), map[x], x)
  unname(gsub("_", " ", out, fixed = TRUE))
}

fig05_short_niche <- function(x) {
  map <- c(
    "Malignancy_high" = "Malignancy-high",
    "Malignancy_env" = "Malignancy env.",
    "Epithelial_env" = "Epithelial env.",
    "Plasmoblast_env" = "Plasmoblast env.",
    "MacrophageFibroblast_env" = "Mac./Fib. env."
  )
  x <- as.character(x)
  unname(ifelse(x %in% names(map), map[x], x))
}

fig05_group_label <- function(pre_post, expo) {
  factor(paste(pre_post, expo, sep = " \u00b7 "), levels = FIG05_GROUP_LEVELS)
}

fig05_fmt_p <- function(p) {
  ifelse(
    is.na(p), "NA",
    ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3))
  )
}

fig05_stars <- function(q) {
  ifelse(is.na(q), "",
    ifelse(q < 0.001, "***", ifelse(q < 0.01, "**", ifelse(q < 0.05, "*", "")))
  )
}
