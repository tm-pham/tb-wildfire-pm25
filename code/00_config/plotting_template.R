# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Plotting template for project
# ----------------------------------------------------------------------------
# Project plot conventions (per CLAUDE.md):
#   - No background grid lines
#   - Solid black axis lines
# Two helpers:
#   - theme_template(): big-font for posters/presentations (existing callers)
#   - theme_project():  compact drop-in replacement for theme_minimal()
# ============================================================================ #
library(ggthemes)

theme_template <- function(base_size = 14, base_family = "helvetica") {
  (theme_foundation(base_size = base_size, base_family = base_family) +
    theme_bw() +
    theme(axis.line = element_line(colour = "black"),
          axis.title = element_text(size = 18, face = "plain"),
          axis.text = element_text(size = 14),
          strip.text = element_text(size = 22, face = c("bold.italic")),
          legend.title = element_text(size = 20, face = "bold"),
          legend.text = element_text(size = 18),
          title = element_text(size = 20, face = "bold"),
          plot.background = element_rect(fill = "transparent", color = NA),
          legend.position = "none",
          legend.background = element_rect(fill = "transparent", color = NA),
          legend.box.background = element_rect(fill = "transparent"),
          panel.grid = element_blank())
  )
}

theme_project <- function(base_size = 11, base_family = "") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(panel.grid = element_blank(),
          axis.line = element_line(colour = "black"))
}
