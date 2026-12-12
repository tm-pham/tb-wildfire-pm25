# ==============================================================================
# Project: TB air pollution
# Title: Supplementary figure - average monthly RR for successive PM2.5 increases,
#        monthly 90th percentile (A) and monthly mean (B)
# Description:
#   Two-panel step-contrast figure for Supplementary Section S2.8 (replaces the
#   cumulative step-contrast figure). Each row is the AVERAGE MONTHLY relative
#   risk over lags 1-24 (cumulative log-RR / 24, CI scaled the same way) for an
#   increase from a to b ug/m3, referenced to a. Cumulative RRs are reported in
#   the S2.8 text, from the same CSVs.
#     (A) monthly 90th-percentile DLNM: 5->15, 15->25, 25->35 ug/m3
#     (B) monthly-mean DLNM:            5->10, 10->15, 15->20, 20->25 ug/m3
#   No refit and no model loading: reads the step-contrast CSVs written by
#   FigS_pm25_exposure_response_recentered.R for each run (run that script
#   first, once per run; see its header).
#
# Author: Thi Mui Pham
# ==============================================================================

Sys.setenv(PM25_SOURCE = "GFED_fire")
source(here::here("00_config/init.R"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

SUPP_DIR <- file.path(FIGURES, "manuscript", "Supplementary")
STEP_FILES <- c(
  q90  = file.path(SUPP_DIR, "FigS_pm25_exposure_response_centered15",
                   "FigS_pm25_exposure_response_step_contrasts_5_15_25_35.csv"),
  mean = file.path(SUPP_DIR, "FigS_pm25_mean_exposure_response_centered5",
                   "FigS_pm25_mean_exposure_response_step_contrasts_5_10_15_20_25.csv")
)
BASE_NAME  <- "FigS_pm25_step_contrasts_avg_monthly"
OUTPUT_DIR <- file.path(SUPP_DIR, BASE_NAME)
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

need <- c("from", "to", "rr", "lo95", "hi95",
          "avg_rr", "avg_lo80", "avg_hi80", "avg_lo95", "avg_hi95")
steps <- lapply(names(STEP_FILES), function(m) {
  f <- STEP_FILES[[m]]
  if (!file.exists(f)) stop("Missing step-contrast CSV for ", m, ": ", f,
                            "\nRun FigS_pm25_exposure_response_recentered.R for that run first.")
  d <- read.csv(f)
  miss <- setdiff(need, names(d))
  if (length(miss)) stop(f, " lacks columns: ", paste(miss, collapse = ", "),
                         " (written by an older version of the recentered script).")
  d$metric <- m
  d$label  <- factor(sprintf("%g to %g", d$from, d$to),
                     levels = rev(sprintf("%g to %g", d$from, d$to)))
  d$lab    <- sprintf("%.3f (%.3f-%.3f)", d$avg_rr, d$avg_lo95, d$avg_hi95)
  d
})
names(steps) <- names(STEP_FILES)

# Common x range so the two panels are directly comparable.
x_lo  <- min(c(unlist(lapply(steps, `[[`, "avg_lo95")), 1)) - 0.002
x_max <- max(unlist(lapply(steps, `[[`, "avg_hi95")))
lab_x <- x_max + 0.004
x_hi  <- lab_x + 0.022

x_breaks <- seq(floor(x_lo * 100) / 100, ceiling(x_max * 100) / 100, by = 0.01)

step_panel <- function(d, y_title, show_x_title = TRUE) {
  ggplot(d, aes(y = label)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
    geom_linerange(aes(xmin = avg_lo95, xmax = avg_hi95), orientation = "y",
                   linewidth = 0.6, colour = COLOR_PRIMARY) +
    geom_linerange(aes(xmin = avg_lo80, xmax = avg_hi80), orientation = "y",
                   linewidth = 1.9, colour = COLOR_PRIMARY) +
    geom_point(aes(x = avg_rr), shape = 21, fill = "white", colour = COLOR_PRIMARY,
               size = 3.1, stroke = 1.1) +
    geom_text(aes(x = lab_x, label = lab), hjust = 0, size = 3.4) +
    scale_x_continuous(breaks = x_breaks) +
    coord_cartesian(xlim = c(x_lo, x_hi)) +
    labs(x = if (show_x_title) "Average monthly relative risk of TB notification" else NULL,
         y = y_title) +
    theme_project(base_size = 12) +
    theme(panel.grid = element_blank(),
          axis.line  = element_line(colour = "black"))
}

# Two-line y titles name the metric (no in-plot panel titles).
p_q90  <- step_panel(steps$q90,
                     bquote(atop("Monthly 90th percentile:",
                                 "PM"[2.5] ~ "increase (µg/" * m^3 * ")")),
                     show_x_title = FALSE)
p_mean <- step_panel(steps$mean,
                     bquote(atop("Monthly mean:",
                                 "PM"[2.5] ~ "increase (µg/" * m^3 * ")")))

composite <- (p_q90 / p_mean) +
  plot_layout(heights = c(nrow(steps$q90), nrow(steps$mean))) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.background = element_rect(fill = "white", color = NA))
  ) &
  theme(plot.tag = element_text(face = "plain", size = 14))

fig_h <- 1.6 + 0.6 * (nrow(steps$q90) + nrow(steps$mean))
ggsave(file.path(OUTPUT_DIR, paste0(BASE_NAME, ".png")), composite,
       width = 8, height = fig_h, dpi = 320, bg = "white")
ggsave(file.path(OUTPUT_DIR, paste0(BASE_NAME, ".pdf")), composite,
       width = 8, height = fig_h, device = cairo_pdf, bg = "white")
message("Saved: ", file.path(OUTPUT_DIR, BASE_NAME), ".{png,pdf}")

# Numbers for the S2.8 text (cumulative and average monthly), kept out of the caption.
out <- do.call(rbind, lapply(steps, function(d) d[, c("metric", "from", "to",
  "rr", "lo95", "hi95", "avg_rr", "avg_lo80", "avg_hi80", "avg_lo95", "avg_hi95")]))
write.csv(out, file.path(OUTPUT_DIR, paste0(BASE_NAME, "_values.csv")), row.names = FALSE)

writeLines(c(
  "Supplementary Fig. S. Average monthly relative risk of tuberculosis notification for successive increases in monthly wildfire-related PM2.5 in Brazil, Jan 1, 2005 - Dec 31, 2023.",
  "",
  paste0("Each row shows the average monthly relative risk of TB notification over lags 1-24 months ",
         "(the cumulative log relative risk divided by 24) for an increase in PM2.5, referenced to the ",
         "lower bound of the increase, for (A) the monthly 90th percentile and (B) the monthly mean of ",
         "GFED4.1s wildfire-related PM2.5. Open points mark the central estimates; thick and thin bars ",
         "show the 80% and 95% confidence intervals (Conley spatial HAC, 300 km cutoff); the vertical ",
         "dashed line marks the null. Estimates are from two penalized distributed-lag non-linear models ",
         "of monthly TB notification counts (Poisson, log-population offset), one per exposure metric, with ",
         "municipality, state-by-year, state-by-month, and state-by-pandemic-phase fixed effects, adjusted ",
         "for temperature and precipitation cross-bases, and GeneXpert diagnostic-test coverage.")
), file.path(OUTPUT_DIR, paste0(BASE_NAME, "_caption.txt")))
message("Saved values CSV and caption.")
