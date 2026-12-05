# Nature-style theme tweaks for Pre/Post composite figure panels.
suppressPackageStartupMessages(library(ggplot2))

NATURE_COMPOSITE_BASE_SIZE <- 7

PREPOST_ENRICHR_FILL <- list(
  Pre = c(low = "#C6DBEF", high = "#08306B"),
  Post = c(low = "#FDD0A2", high = "#7F2704")
)

theme_nature_composite <- function(base_size = NATURE_COMPOSITE_BASE_SIZE) {
  theme_classic(base_size = base_size) +
    theme(
      text = element_text(color = "black"),
      plot.title = element_text(face = "bold", hjust = 0.5, size = base_size + 1),
      plot.subtitle = element_text(hjust = 0.5, size = base_size),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.5, color = "black"),
      legend.text = element_text(size = base_size - 1),
      legend.title = element_text(size = base_size),
      panel.grid = element_blank(),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(4, 4, 4, 4, unit = "pt")
    )
}

patchwork_tag_theme <- function() {
  theme(
    plot.tag = element_text(face = "bold", size = 9),
    plot.tag.position = "topleft"
  )
}
