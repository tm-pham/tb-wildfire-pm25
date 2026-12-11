# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-06-14
# Title: Supplementary - PM2.5 lag-response robustness to NO2 co-pollutant
#        adjustment (primary penalized-spline DLM)
# ---------------------------------------------------------------------------- #
# Description:
#   Single-panel supplementary figure for the NO2 co-pollutant adjustment of the
#   primary penalized-spline distributed-lag model (GFED4.1s wildfire PM2.5,
#   high-exposure threshold 25 µg/m³, lag 1-24 months, Poisson).
#
#   PM2.5 lag-response curve from the primary model (PM2.5 high-exposure +
#   climate, Stage B) overlaid against the same curve after additionally
#   adjusting for NO2 high-exposure days (>25 µg/m³, Stage C). The two curves are
#   drawn on a shared axis so the reader can see that the PM2.5 lag-response is
#   essentially unchanged by NO2 adjustment - i.e. the wildfire-PM2.5 signal is
#   not confounded by co-varying traffic/combustion NO2. The panel carries no
#   in-plot title; it is described in the accompanying caption.
#
#   This is a robustness companion to the main lag-response figure (Figure 3 /
#   FigS_threshold_lag_response_curves), restricted to the primary 25 µg/m³
#   threshold but adding the NO2-adjusted comparison.
#
# Inputs (one penalized-spline DLM threshold run folder, RUN_DIR):
#   results/lag_response_stageB.rds      PM2.5 lag-response, climate-adjusted
#                                        (primary; no NO2)
#   results/lag_response_stageC_pm25.rds PM2.5 lag-response after NO2 adjustment
#   results/cumulative_effects.rds       cumulative effects per stage (caption)
#   Each lag-response object has columns lag / pct_change / pct_change_lower /
#   pct_change_upper and a scale_per attribute (the +N high-exposure-day
#   contrast used for the y-axis).
#
# Outputs (FIGURES/manuscript/Supplementary/<base_name>/):
#   <base_name>.{png,pdf}
#   <base_name>_caption.txt
# ============================================================================ #

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

# ==============================================================================
# USER CONFIGURATION
# ==============================================================================
FOLDER <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized")

# Most recent primary-spec run (GFED4.1s, >25 µg/m³, k=6, lag 1-24, Poisson +
# phase FE) that also ran the NO2 co-pollutant adjustment (Stage C, NO2 > 25).
if (!exists("RUN_DIR")) {
    RUN_DIR <- file.path(
        FOLDER,
        "20261123_183230_GFED_fire_penalized_poisson_exceed25_k8_lag1_24_feSY_SM_no2C_phaseFE"
    )
}

# Stage result files within the run.
if (!exists("FILE_PM25_PRIMARY")) FILE_PM25_PRIMARY <- "lag_response_stageB.rds"
if (!exists("FILE_PM25_ADJUSTED")) FILE_PM25_ADJUSTED <- "lag_response_stageC_pm25.rds"
if (!exists("FILE_CUMULATIVE"))    FILE_CUMULATIVE    <- "cumulative_effects.rds"

# Exposure metadata (for axis / caption text). Pulled from the run README spec.
if (!exists("PM25_THRESHOLD")) PM25_THRESHOLD <- 25  # µg/m³ (primary)
if (!exists("NO2_THRESHOLD"))  NO2_THRESHOLD  <- 25  # µg/m³ (Stage C)

# Colours: PM2.5 primary in the signature dark pink; the NO2-adjusted PM2.5 curve
# recedes in dark grey (the robustness overlay).
if (!exists("COLOR_PM25_PRIMARY"))  COLOR_PM25_PRIMARY  <- "#B5002B"
if (!exists("COLOR_PM25_ADJUSTED")) COLOR_PM25_ADJUSTED <- "#404040"

# Output canvas (inches). Single lag-response panel over a 1-24 month lag axis.
OUT_WIDTH  <- 9
OUT_HEIGHT <- 4.5

stopifnot(dir.exists(RUN_DIR))

# ==============================================================================
# Helpers
# ==============================================================================
read_run_file <- function(filename) {
    fp <- locate_in_run(RUN_DIR, filename, required = FALSE)
    if (is.na(fp)) stop(filename, " not found in ", RUN_DIR)
    readRDS(fp)
}

# Pretty average-monthly-effect string from a cumulative_effects.rds row
# (avg_* columns = cumulative RR^(1/n_lags); the paper reports these, not the
# cumulative sum over lags).
fmt_avg <- function(row) {
    sprintf("%+.1f%% [%+.1f%%, %+.1f%%]",
            row$avg_pct_change, row$avg_pct_change_lower, row$avg_pct_change_upper)
}

# ==============================================================================
# Load lag-response curves
# ==============================================================================
lc_pm25_primary  <- read_run_file(FILE_PM25_PRIMARY)
lc_pm25_adjusted <- read_run_file(FILE_PM25_ADJUSTED)
cumulative       <- read_run_file(FILE_CUMULATIVE)

# Per-month high-exposure-day contrast for the y-axis label (P25->P95 = 14 days).
# Shared across stages; fall back to the primary curve if a stage ever disagrees.
scale_pers    <- c(attr(lc_pm25_primary, "scale_per"),
                   attr(lc_pm25_adjusted, "scale_per"))
scale_per_val <- attr(lc_pm25_primary, "scale_per")
if (length(unique(scale_pers[!is.na(scale_pers)])) > 1) {
    warning("scale_per differs between PM2.5 stages (",
            paste(scale_pers, collapse = ", "),
            "); y-axis label uses the primary PM2.5 curve's value (",
            scale_per_val, ").")
}
scale_days <- as.integer(round(scale_per_val))

# ------------------------------------------------------------------------------
# PM2.5 lag-response, primary vs NO2-adjusted (long data frame)
# ------------------------------------------------------------------------------
pm25_levels <- c("primary", "adjusted")
pm25_labels <- setNames(
    c("Primary model (PM2.5 + climate)",
      sprintf("Adjusted for NO2 (>%d µg/m³)", NO2_THRESHOLD)),
    pm25_levels
)
pm25_colors <- setNames(c(COLOR_PM25_PRIMARY, COLOR_PM25_ADJUSTED), pm25_levels)

pm25_df <- rbind(
    data.frame(model = "primary",  lag = lc_pm25_primary$lag,
               pct = lc_pm25_primary$pct_change,
               lo  = lc_pm25_primary$pct_change_lower,
               hi  = lc_pm25_primary$pct_change_upper),
    data.frame(model = "adjusted", lag = lc_pm25_adjusted$lag,
               pct = lc_pm25_adjusted$pct_change,
               lo  = lc_pm25_adjusted$pct_change_lower,
               hi  = lc_pm25_adjusted$pct_change_upper)
)
pm25_df$model <- factor(pm25_df$model, levels = pm25_levels)

# X-axis breaks: endpoints (1 and 24) plus regular 4-month interior ticks.
lag_rng    <- range(pm25_df$lag)
lag_breaks <- sort(unique(c(lag_rng[1],
                            seq(4, lag_rng[2] - 1, by = 4),
                            lag_rng[2])))

# Effects over lags 1-24 (cumulative + average monthly) for the caption.
cum_B      <- cumulative[cumulative$stage == "B", ]
cum_C_pm25 <- cumulative[cumulative$stage == "C_PM25", ]
cum_C_no2  <- cumulative[grepl("^C_NO2", cumulative$stage), ]

# ==============================================================================
# Shared theme (matches the sibling lag-response supplementary figure)
# ==============================================================================
theme_lagresp <- theme_template() +
    theme(
        panel.background  = element_rect(fill = "white", color = NA),
        plot.background   = element_rect(fill = "white", color = NA),
        legend.background = element_rect(fill = "white", color = NA),
        panel.grid.minor  = element_blank(),
        panel.grid.major  = element_blank(),
        panel.border      = element_rect(fill = NA, color = "black",
                                         linewidth = 0.5),
        axis.line         = element_blank(),
        axis.title        = element_text(size = 13, face = "plain"),
        axis.text         = element_text(size = 12, face = "plain"),
        plot.title        = element_text(size = 13, face = "bold"),
        plot.subtitle     = element_text(size = 10.5, face = "plain",
                                         color = "grey25"),
        plot.margin       = margin(t = 6, r = 12, b = 6, l = 8)
    )

# Wrapped onto two lines: a single-line label is longer than the panel height
# and overflows the rotated y-axis (clips above/below the panel).
y_lab <- sprintf("%% change in TB notification rate\nper +%d high-exposure days",
                 scale_days)

# ==============================================================================
# PM2.5 lag-response, primary vs NO2-adjusted
# ==============================================================================
p_pm25 <- ggplot(pm25_df, aes(x = lag, y = pct)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = model), alpha = 0.18,
                color = NA) +
    geom_line(aes(color = model), linewidth = 1.1) +
    geom_point(aes(color = model), size = 1.6) +
    scale_color_manual(values = pm25_colors, labels = pm25_labels,
                       name = NULL) +
    scale_fill_manual(values = pm25_colors, labels = pm25_labels,
                      name = NULL) +
    scale_x_continuous(breaks = lag_breaks) +
    labs(x = "Lag (months)", y = y_lab) +
    theme_lagresp +
    theme(
        legend.position      = c(0.98, 0.98),
        legend.justification = c(1, 1),
        legend.text          = element_text(size = 11),
        legend.key           = element_rect(fill = "white", color = NA),
        legend.key.height    = unit(14, "pt")
    )

# ==============================================================================
# Save
# ==============================================================================
src_tag    <- extract_pm_source(RUN_DIR)
OUTPUT_TAG <- if (!is.na(src_tag) && nzchar(src_tag)) {
    paste0(src_tag, "_exceed", PM25_THRESHOLD)
} else {
    paste0("exceed", PM25_THRESHOLD)
}
base_name  <- paste0("FigS_PM25_lagresponse_NO2_copollutant_", OUTPUT_TAG)
output_dir <- file.path(FIGURES, "manuscript", "Supplementary", base_name)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(file.path(output_dir, paste0(base_name, ".png")), p_pm25,
       width = OUT_WIDTH, height = OUT_HEIGHT, dpi = FIGURE_DPI, bg = "white")
ggsave(file.path(output_dir, paste0(base_name, ".pdf")), p_pm25,
       width = OUT_WIDTH, height = OUT_HEIGHT, device = cairo_pdf, bg = "white")

cat("\n✓ NO2 co-pollutant supplementary figure saved to:", output_dir, "\n")

# ==============================================================================
# Figure caption (saved alongside as .txt)
# ==============================================================================
caption_lines <- c(
    paste0(
        "Figure SX. Robustness of the wildfire-PM2.5 lag-response to NO2 ",
        "co-pollutant adjustment, Brazil, Jan 1, 2003 - Dec 31, 2023."
    ),
    "",
    paste0(
        "Estimated percent change in the TB notification rate per +",
        scale_days, " high-exposure days per month (the P25-to-P95 exposure ",
        "contrast) as a function of lag (in months), from the primary ",
        "penalized-spline distributed-lag model for wildfire-related PM2.5 ",
        "high-exposure days (>", PM25_THRESHOLD, " µg/m³). The dark-pink curve ",
        "is the primary model adjusted for temperature and precipitation only; ",
        "the grey curve is the same PM2.5 lag-response after additionally ",
        "adjusting for NO2 high-exposure days (>", NO2_THRESHOLD, " µg/m³) ",
        "entered as a second penalized distributed-lag term (NO2 average monthly ",
        "effect over lags 1-24 months: ", fmt_avg(cum_C_no2), "). The two PM2.5 ",
        "curves are nearly indistinguishable, indicating the PM2.5 signal is not ",
        "confounded by co-varying NO2. Average monthly PM2.5 effect over lags 1-24 ",
        "months: ", fmt_avg(cum_B), " (primary) versus ", fmt_avg(cum_C_pm25),
        " (NO2-adjusted)."
    ),
    "",
    paste0(
        "Lines are posterior point estimates with points at each integer lag; ",
        "shaded bands are pointwise 95% credible intervals. Models are ",
        "penalized-spline distributed-lag Poisson models (mgcv::bam, fREML) ",
        "with municipality, state-by-year, and state-by-month fixed effects, a ",
        "log-population offset, and bespoke Conley spatial HAC standard errors ",
        "(300 km)."
    ),
    "",
    paste0(
        "Data source: wildfire-related PM2.5 from the Global Fire Emissions ",
        "Database (GFED4.1s; Hu et al. 2025, ",
        "https://doi.org/10.5194/essd-17-3741-2025). Source run: ",
        basename(RUN_DIR), "."
    )
)
writeLines(caption_lines,
           con = file.path(output_dir, paste0(base_name, "_caption.txt")))
cat("✓ Caption written to:",
    file.path(output_dir, paste0(base_name, "_caption.txt")), "\n")
