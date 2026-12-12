# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-06-16
# Title: Supplementary - PM2.5 lag-response robustness to gas-phase O3
#        co-pollutant adjustment (primary penalized-spline DLM)
# ---------------------------------------------------------------------------- #
# Description:
#   PM2.5 lag-response from the primary penalized-spline DLM (GFED4.1s
#   wildfire-related PM2.5, threshold 25 ug/m3, lags 1-24, Poisson, Stage B)
#   overlaid with the same curve after also adjusting for CAMS ozone
#   high-exposure days (> 60 ug/m3, Stage C). Shows whether the PM2.5
#   lag-response is confounded by co-varying ozone. Companion to
#   FigS_PM25_lagresponse_NO2_copollutant.
#
# Inputs (one O3-adjusted run folder, RUN_DIR):
#   results/lag_response_stageB.rds      PM2.5 lag-response, climate-adjusted
#   results/lag_response_stageC_pm25.rds PM2.5 lag-response, also O3-adjusted
#   results/cumulative_effects.rds       cumulative effects per stage (caption)
#   Lag-response objects have columns lag, pct_change, pct_change_lower,
#   pct_change_upper and a scale_per attribute (high-exposure-day contrast).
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
FOLDER <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_go3")

# O3 co-pollutant run (GFED4.1s, PM2.5 > 25 ug/m3, k = 8, lag 1-24, Poisson,
# phase FE) with O3 exceedance > 60 ug/m3 in Stage C. Higher O3 cutoffs are
# almost never exceeded in this panel.
if (!exists("RUN_DIR")) {
    RUN_DIR <- file.path(
        FOLDER,
        "20261123_210339_GFED_fire_penalized_go3_poisson_exceed25_k8_lag1_24_go3adj60_feSY_SM_phaseFE"
    )
}

if (!exists("FILE_PM25_PRIMARY")) FILE_PM25_PRIMARY <- "lag_response_stageB.rds"
if (!exists("FILE_PM25_ADJUSTED")) FILE_PM25_ADJUSTED <- "lag_response_stageC_pm25.rds"
if (!exists("FILE_CUMULATIVE"))    FILE_CUMULATIVE    <- "cumulative_effects.rds"

# Exposure thresholds for axis and caption text (from the run README)
if (!exists("PM25_THRESHOLD")) PM25_THRESHOLD <- 25  # ug/m3 (primary)
if (!exists("O3_THRESHOLD"))   O3_THRESHOLD   <- 60  # ug/m3 (Stage C)

# Colours: primary PM2.5 in dark pink, O3-adjusted in dark grey, as in the
# NO2 co-pollutant figure.
if (!exists("COLOR_PM25_PRIMARY"))  COLOR_PM25_PRIMARY  <- "#B5002B"
if (!exists("COLOR_PM25_ADJUSTED")) COLOR_PM25_ADJUSTED <- "#404040"

# Output size (inches)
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

# Cumulative-effect string from a cumulative_effects.rds row
fmt_cum <- function(row) {
    sprintf("%+.0f%% [%+.0f%%, %+.0f%%]",
            row$pct_change, row$pct_change_lower, row$pct_change_upper)
}

# ==============================================================================
# Load lag-response curves
# ==============================================================================
lc_pm25_primary  <- read_run_file(FILE_PM25_PRIMARY)
lc_pm25_adjusted <- read_run_file(FILE_PM25_ADJUSTED)
cumulative       <- read_run_file(FILE_CUMULATIVE)

# High-exposure-day contrast for the y-axis label (P25 -> P95 = 14 days).
# Uses the primary curve's value if the stages disagree.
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
# PM2.5 lag-response, primary vs O3-adjusted (long data frame)
# ------------------------------------------------------------------------------
pm25_levels <- c("primary", "adjusted")
pm25_labels <- setNames(
    c("Primary model (PM2.5 + climate)",
      sprintf("Adjusted for O3 (>%d µg/m³)", O3_THRESHOLD)),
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

# X-axis breaks: 1, 24 and every 4 months between
lag_rng    <- range(pm25_df$lag)
lag_breaks <- sort(unique(c(lag_rng[1],
                            seq(4, lag_rng[2] - 1, by = 4),
                            lag_rng[2])))

# Cumulative effects (lags 1-24) for the caption
cum_B      <- cumulative[cumulative$stage == "B", ]
cum_C_pm25 <- cumulative[cumulative$stage == "C_PM25", ]
cum_C_o3   <- cumulative[grepl("^C_O3", cumulative$stage), ]

# ==============================================================================
# Shared theme (as in the other lag-response supplementary figures)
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

# Two lines, since one line is longer than the panel height
y_lab <- sprintf("%% change in TB notification rate\nper +%d high-exposure days",
                 scale_days)

# ==============================================================================
# PM2.5 lag-response, primary vs O3-adjusted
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
base_name  <- paste0("FigS_PM25_lagresponse_O3_copollutant_", OUTPUT_TAG)
output_dir <- file.path(FIGURES, "manuscript", "Supplementary", base_name)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(file.path(output_dir, paste0(base_name, ".png")), p_pm25,
       width = OUT_WIDTH, height = OUT_HEIGHT, dpi = FIGURE_DPI, bg = "white")
ggsave(file.path(output_dir, paste0(base_name, ".pdf")), p_pm25,
       width = OUT_WIDTH, height = OUT_HEIGHT, device = cairo_pdf, bg = "white")

cat("\n✓ O3 co-pollutant supplementary figure saved to:", output_dir, "\n")

# ==============================================================================
# Figure caption (.txt)
# ==============================================================================
caption_lines <- c(
    paste0(
        "Figure SX. Robustness of the wildfire-PM2.5 lag-response to gas-phase ",
        "ozone (O3) co-pollutant adjustment, Brazil, Jan 1, 2003 - Dec 31, 2023."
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
        "adjusting for gas-phase ozone high-exposure days (>",
        O3_THRESHOLD, " µg/m³) entered as a second penalized distributed-lag ",
        "term (O3 cumulative effect over lags 1-24 months: ", fmt_cum(cum_C_o3),
        "). The two PM2.5 curves are nearly indistinguishable, indicating the ",
        "PM2.5 signal is not confounded by co-varying ozone. Cumulative PM2.5 ",
        "effect over lags 1-24 months: ", fmt_cum(cum_B), " (primary) versus ",
        fmt_cum(cum_C_pm25), " (O3-adjusted)."
    ),
    "",
    paste0(
        "Note: in this panel, gaseous O3 exceedances are sparse and concentrate ",
        "at the lowest available threshold (mean ~0.5 days/month above ",
        O3_THRESHOLD, " µg/m³; exceedances of higher cutoffs are near-absent), ",
        "so the O3 adjustment is set at the >", O3_THRESHOLD, " µg/m³ cutoff and ",
        "the O3 distributed-lag term is only weakly identified. The PM2.5 ",
        "lag-response is nonetheless unchanged."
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
        "Data sources: wildfire-related PM2.5 from the Global Fire Emissions ",
        "Database (GFED4.1s; Hu et al. 2025, ",
        "https://doi.org/10.5194/essd-17-3741-2025); gas-phase O3 from the ",
        "Copernicus Atmosphere Monitoring Service (CAMS) global reanalysis ",
        "(EAC4). Source run: ", basename(RUN_DIR), "."
    )
)
writeLines(caption_lines,
           con = file.path(output_dir, paste0(base_name, "_caption.txt")))
cat("✓ Caption written to:",
    file.path(output_dir, paste0(base_name, "_caption.txt")), "\n")

# ==============================================================================
# Accompanying text with numbers, one paragraph per line, saved as
# <base_name>_accompanying_text.txt.
# ==============================================================================
fmt_pm   <- function(est, lo, hi)
    sprintf("%+.1f%% (95%% CI %.1f to %.1f)", est, lo, hi)
fmt_cum  <- function(row)
    sprintf("%+.0f%% (95%% CI %.0f to %.0f)",
            row$pct_change, row$pct_change_lower, row$pct_change_upper)
fmt_cum1 <- function(row)
    sprintf("%+.1f%%, 95%% CI %+.1f to %+.1f",
            row$pct_change, row$pct_change_lower, row$pct_change_upper)

# Primary peak and the adjusted curve at the same lag, plus the largest
# absolute gap between the curves.
peak_i   <- which.max(lc_pm25_primary$pct_change)
peak_lag <- lc_pm25_primary$lag[peak_i]
peak_B   <- fmt_pm(lc_pm25_primary$pct_change[peak_i],
                   lc_pm25_primary$pct_change_lower[peak_i],
                   lc_pm25_primary$pct_change_upper[peak_i])
peak_C   <- fmt_pm(lc_pm25_adjusted$pct_change[peak_i],
                   lc_pm25_adjusted$pct_change_lower[peak_i],
                   lc_pm25_adjusted$pct_change_upper[peak_i])
max_gap  <- max(abs(lc_pm25_primary$pct_change - lc_pm25_adjusted$pct_change))
lag_lo   <- lag_rng[1]
lag_hi   <- lag_rng[2]

# O3 exceedance sparsity, computed from the municipal O3 file so the text
# follows the cutoff.
o3_sparsity <- local({
    f   <- file.path(DATA_PROCESSED, "O3", "Brazil_go3_data_municip_monthly.rds")
    col <- paste0("go3_days_above_", O3_THRESHOLD)
    if (!file.exists(f)) return(NULL)
    d <- readRDS(f)
    if (!col %in% names(d)) return(NULL)
    list(mean_days  = mean(d[[col]], na.rm = TRUE),
         pct_months = 100 * mean(d[[col]] > 0, na.rm = TRUE))
})
sparsity_clause <- if (!is.null(o3_sparsity)) {
    sprintf(paste0("O3 exceedances are sparse in this panel -- on average %.2f ",
                   "days per month above %d µg/m³, with only %.1f%% of ",
                   "municipality-months recording any such day -- so the O3 ",
                   "distributed-lag term is only weakly identified and is ",
                   "included to probe confounding of the PM2.5 signal rather ",
                   "than to estimate an ozone-TB effect"),
            o3_sparsity$mean_days, O3_THRESHOLD, o3_sparsity$pct_months)
} else {
    sprintf(paste0("O3 exceedances above %d µg/m³ are sparse in this panel, so ",
                   "the O3 distributed-lag term is only weakly identified and ",
                   "is included to probe confounding of the PM2.5 signal rather ",
                   "than to estimate an ozone-TB effect"), O3_THRESHOLD)
}

# Notified-case count from the run README, if available
n_cases <- local({
    rd <- locate_in_run(RUN_DIR, "README.txt", required = FALSE)
    if (is.na(rd)) return(NA_character_)
    ln <- grep("N_TB_CASES", readLines(rd, warn = FALSE), value = TRUE)
    if (!length(ln)) return(NA_character_)
    trimws(sub(".*=", "", ln[1]))
})
cases_clause <- if (!is.na(n_cases)) sprintf(" (%s notified cases)", n_cases) else ""

acc_lines <- c(
    paste0(
        "Sensitivity analysis: gas-phase ozone (O3) co-pollutant adjustment. ",
        "Wildfire smoke is a chemically complex mixture, and ozone is formed ",
        "photochemically downwind of fires from co-emitted precursors (nitrogen ",
        "oxides and volatile organic compounds). Because gas-phase O3 shares ",
        "meteorological and emission drivers with wildfire smoke, we examined ",
        "whether the estimated PM2.5-TB association might partly reflect ",
        "co-varying ozone rather than particulate matter itself."
    ),
    "",
    paste0(
        "We re-fitted the primary penalized-spline distributed-lag model -- ",
        "wildfire-related PM2.5 high-exposure days (days per month with PM2.5 > ",
        PM25_THRESHOLD, " µg/m³) entered through a penalized P-spline lag basis ",
        "over lags ", lag_lo, "-", lag_hi, " months, with municipality, ",
        "state-by-year and state-by-month fixed effects, a log-population ",
        "offset, the proportion of GeneXpert diagnoses and a pandemic-phase ",
        "term -- and added a second penalized distributed-lag term for monthly ",
        "gas-phase O3 high-exposure days (days with O3 > ", O3_THRESHOLD,
        " µg/m³, the lowest cutoff with non-negligible occurrence). Gas-phase ",
        "O3 was taken from the Copernicus Atmosphere Monitoring Service (CAMS) ",
        "global reanalysis (EAC4). Standard errors use the same bespoke Conley ",
        "spatial HAC (300 km) across the PM2.5 and O3 blocks. Models were ",
        "fitted to TB notifications over Jan 1, 2003 - Dec 31, 2023", cases_clause,
        ". ", sparsity_clause, "."
    ),
    "",
    paste0(
        "The wildfire-PM2.5 lag-response was essentially unchanged by O3 ",
        "adjustment (Figure S__). The hump-shaped curve retained its peak at a ",
        peak_lag, "-month lag, at ", peak_B, " per +", scale_days,
        " high-exposure days per month (the P25-to-P95 exposure contrast) in ",
        "the primary model and ", peak_C, " after O3 adjustment; the two curves ",
        "differed by at most ", sprintf("%.2f", max_gap),
        " percentage points at any lag. The cumulative PM2.5 effect over lags ",
        lag_lo, "-", lag_hi, " months was ", fmt_cum(cum_B), " in the primary ",
        "model and ", fmt_cum(cum_C_pm25), " after O3 adjustment -- if anything ",
        "marginally larger. The O3 term itself was small and statistically ",
        "indistinguishable from the null (cumulative effect over lags ", lag_lo,
        "-", lag_hi, " months ", fmt_cum1(cum_C_o3), "), consistent with its ",
        "weak identification. Adjustment for co-varying gas-phase ozone ",
        "therefore does not attenuate the wildfire-PM2.5 association, ",
        "indicating that the estimated effect is not confounded by ",
        "photochemical ozone."
    )
)
acc_path <- file.path(output_dir, paste0(base_name, "_accompanying_text.txt"))
writeLines(acc_lines, con = acc_path)
cat("✓ Accompanying text written to:", acc_path, "\n")
