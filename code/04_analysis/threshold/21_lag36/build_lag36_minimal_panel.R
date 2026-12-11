# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: BUILD: Minimal panel for the 36-month lag sensitivity analysis
# ------------------------------------------------------------------------------
# Description:
# The primary regression panel
#   brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds
# only carries distributed exposure/climate lag columns out to MAX_LAG = 24
# months (MAX_PM25_LAG_MONTHS / MAX_TEMP_LAG_MONTHS / MAX_PRECIP_LAG_MONTHS in
# 00_config/config.R). The 36-month lag sensitivity analysis needs the same lag
# families extended to 36 months:
#   pm25_exceed25_dist_lag{1..36}mo   (PM2.5 > 25 exceedance days at lag k)
#   avg_temp_mean_lag{1..36}mo        (rolling mean temperature over lags 1..k)
#   avg_precip_mean_lag{1..36}mo      (rolling mean precipitation over lags 1..k)
#
# These are NOT stored in the panel, but the base monthly source columns that
# generate them ARE retained:
#   days_above_25   -> distributed exceedance lags   (create_exceedance_lags)
#   avg_temp        -> rolling-mean climate lags      (create_mean_lag)
#   avg_precip      -> rolling-mean climate lags      (create_mean_lag)
#
# This script reproduces the exact lag-construction idiom used in
# 02_data_processing/create_panel_data/02_prepare_panel_TB_pm25_data.R, but with
# lag_months / lag_periods = 1:36 instead of 1:24, and keeps ONLY the columns
# the penalized Stage B fit touches. The result is a compact panel (~120 cols
# vs. several hundred in the full file) that supports the 36-month lag run while
# staying well under the memory footprint of the full panel.
#
# All ~5,500 municipalities are kept: small municipalities carry ~half of the
# national case load, so the analytic sample is NOT subset for this build.
# "Minimal" here means minimal COLUMNS, not minimal rows.
#
# Output:
#   {DATA_PROCESSED}/panel_regression_data/
#       brazil_tb_pm25_GFED_fire_lag36_minimal_analysis_data.rds
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================
# Match the primary GFED4.1s wildfire PM2.5 source, then load the shared config
# + helper functions (create_exceedance_lags, add_dose_metrics_all, etc.).
Sys.setenv(PM25_SOURCE = "GFED_fire")
PM25_SOURCE <- Sys.getenv("PM25_SOURCE")

source(here::here("00_config/init.R"))

# ------------------------------------------------------------------------------
# Configuration
# ------------------------------------------------------------------------------
MAX_LAG_36 <- 36L
THRESHOLD  <- 25L   # PM2.5 exceedance threshold (primary spec, WHO interim target)

IN_FILE <- file.path(DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA)
OUT_FILE <- file.path(
    DATA_PROCESSED, "panel_regression_data",
    "brazil_tb_pm25_GFED_fire_lag36_minimal_analysis_data.rds"
)

cat("==============================================================\n")
cat("BUILD minimal 36-month-lag panel\n")
cat("  Source panel :", basename(IN_FILE), "\n")
cat("  Output       :", basename(OUT_FILE), "\n")
cat("  Max lag      :", MAX_LAG_36, "months\n")
cat("==============================================================\n\n")

stopifnot(file.exists(IN_FILE))

# Base monthly columns that GENERATE the lag families (must be present).
BASE_LAG_SOURCES <- c(
    paste0("days_above_", THRESHOLD), # -> pm25_exceed{THRESHOLD}_dist_lag{k}mo
    "avg_temp",                       # -> avg_temp_mean_lag{k}mo
    "avg_precip"                      # -> avg_precip_mean_lag{k}mo
)

# Columns the Stage B fit + cleaning + Conley SEs + covariates require.
# (year is derived below from date_month, so it is not required on input.)
KEEP_COLS <- c(
    # keys / fixed-effect factors
    "code_municip", "date_month", "abbrev_state", "state_year", "state_month",
    # outcome + offset
    OUTCOME_VAR, "population",
    # Conley spatial SEs
    "lat", "lon",
    # time-varying covariate
    "prop_geneXpert",
    # PM2.5 coverage variable used by clean_panel_data()
    "avg_pm25",
    # base monthly lag sources
    BASE_LAG_SOURCES
)


# ==============================================================================
# 1. LOAD FULL PANEL, RESTRICT DATE RANGE, SELECT MINIMAL COLUMNS
# ==============================================================================
cat("Reading full panel (this is the heavy step)...\n")
raw <- readRDS(IN_FILE)
cat(sprintf("  loaded: %s rows x %d cols\n",
    format(nrow(raw), big.mark = ","), ncol(raw)))

# Same analysis window the run scripts use (config START_DATE / END_DATE).
raw <- raw %>% filter(date_month >= START_DATE & date_month <= END_DATE)

# Fail loudly and early if any required input column is absent, rather than
# producing a silently incomplete minimal panel.
missing_cols <- setdiff(KEEP_COLS, names(raw))
if (length(missing_cols) > 0) {
    stop("Required columns missing from source panel: ",
         paste(missing_cols, collapse = ", "),
         "\nAvailable (first 40): ",
         paste(head(names(raw), 40), collapse = ", "))
}

df <- raw %>% dplyr::select(dplyr::all_of(KEEP_COLS))
rm(raw)
invisible(gc())

# Derive year (clean_panel_data() and diagnostics key on it).
df$year <- as.integer(format(as.Date(df$date_month), "%Y"))

cat(sprintf("  minimal frame: %s rows x %d cols\n",
    format(nrow(df), big.mark = ","), ncol(df)))
cat(sprintf("  municipalities: %d | date range: %s to %s\n",
    dplyr::n_distinct(df$code_municip),
    as.character(min(df$date_month)), as.character(max(df$date_month))))


# ==============================================================================
# 2. REGENERATE LAG FAMILIES OUT TO 36 MONTHS
# ==============================================================================
# get_lag_matrix() (called inside both builders) keys lags on code_municip and
# requires same-municipality rows to be CONTIGUOUS, so arrange first. It does
# its own within-municipality grouping, so an explicit dplyr group_by() is not
# needed (and is avoided here to keep peak memory down).
df <- df %>% arrange(code_municip, date_month)

# --- PM2.5 > THRESHOLD distributed exceedance lags (single-month value at lag k)
# Mirrors pollutant_specs_distributed in config.R (var_name = "days_above_"),
# producing pm25_exceed{THRESHOLD}_dist_lag{k}mo. Restricted to the primary
# threshold only (25); other thresholds are not needed for this sensitivity.
cat("\nBuilding PM2.5 >", THRESHOLD, "distributed exceedance lags 1..",
    MAX_LAG_36, "...\n", sep = "")
pm_spec_36 <- list(
    PM25 = list(
        type = "PM2.5", var_name = "days_above_",
        thresholds = THRESHOLD, lag_months = 1:MAX_LAG_36
    )
)
df <- add_exceedance_lags_all(df, pm_spec_36, mode = "distributed")

# --- Temperature + precipitation rolling-mean climate lags -------------------
# Mirrors dose_specs (metric = "mean") in config.R, producing
# avg_temp_mean_lag{k}mo / avg_precip_mean_lag{k}mo. NOTE: create_mean_lag()
# computes the ROLLING MEAN over lags 1..k (not the single-month value at lag k)
# -- this matches the climate cross-basis columns used by the primary fit.
cat("Building temperature + precipitation rolling-mean lags 1..",
    MAX_LAG_36, "...\n", sep = "")
dose_specs_36 <- list(
    TEMP   = list(var = "avg_temp",   lag_periods = 1:MAX_LAG_36),
    PRECIP = list(var = "avg_precip", lag_periods = 1:MAX_LAG_36)
)
df <- add_dose_metrics_all(df, dose_specs_36, metrics = "mean", direction = "lag")


# ==============================================================================
# 3. VALIDATE + SAVE
# ==============================================================================
exp_pm     <- paste0("pm25_exceed", THRESHOLD, "_dist_lag", 1:MAX_LAG_36, "mo")
exp_temp   <- paste0("avg_temp_mean_lag",   1:MAX_LAG_36, "mo")
exp_precip <- paste0("avg_precip_mean_lag", 1:MAX_LAG_36, "mo")
expected_lag_cols <- c(exp_pm, exp_temp, exp_precip)

missing_lag <- setdiff(expected_lag_cols, names(df))
if (length(missing_lag) > 0) {
    stop("Lag construction failed to produce: ",
         paste(head(missing_lag, 20), collapse = ", "),
         if (length(missing_lag) > 20) " ..." else "")
}

# Spot-check that the 36-month lag is not entirely NA (i.e. the panel really has
# >=36 months of history for at least some municipalities).
n_nonNA_lag36 <- sum(!is.na(df[[paste0("pm25_exceed", THRESHOLD, "_dist_lag36mo")]]))
cat(sprintf("\nLag-36 PM2.5 column: %s non-NA rows (warm-up NAs expected in the first 36 months per muni)\n",
    format(n_nonNA_lag36, big.mark = ",")))
stopifnot(n_nonNA_lag36 > 0)

cat(sprintf("Final minimal panel: %s rows x %d cols\n",
    format(nrow(df), big.mark = ","), ncol(df)))

cat("Saving...\n")
saveRDS(df, OUT_FILE)
cat("Saved:", OUT_FILE, "\n")
cat(sprintf("  size on disk: %.0f MB\n",
    file.info(OUT_FILE)$size / 1024^2))
cat("\nDONE. Point run_spline_threshold_penalized_lag36.R at this file.\n")
