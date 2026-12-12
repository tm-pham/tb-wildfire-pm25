# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: BUILD: Minimal panel for the 36-month lag sensitivity analysis
# ------------------------------------------------------------------------------
# Description:
# The main panel (brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds) has
# lag columns up to 24 months (MAX_*_LAG_MONTHS in 00_config/config.R). The
# 36-month lag sensitivity analysis needs:
#   pm25_exceed25_dist_lag{1..36}mo   (PM2.5 > 25 exceedance days at lag k)
#   avg_temp_mean_lag{1..36}mo        (rolling mean temperature over lags 1..k)
#   avg_precip_mean_lag{1..36}mo      (rolling mean precipitation over lags 1..k)
# They are rebuilt from days_above_25, avg_temp and avg_precip with the same
# helpers as 02_data_processing/create_panel_data/02_prepare_panel_TB_pm25_data.R.
# Only the columns used by the Stage B fit are kept (about 120), which keeps
# memory use low.
#
# All municipalities are kept. Small municipalities carry about half of the
# cases, so "minimal" refers to columns, not rows.
#
# Output:
#   {DATA_PROCESSED}/panel_regression_data/
#       brazil_tb_pm25_GFED_fire_lag36_minimal_analysis_data.rds
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================
# Primary exposure source: GFED4.1s wildfire-related PM2.5
Sys.setenv(PM25_SOURCE = "GFED_fire")
PM25_SOURCE <- Sys.getenv("PM25_SOURCE")

source(here::here("00_config/init.R"))

# ------------------------------------------------------------------------------
# Configuration
# ------------------------------------------------------------------------------
MAX_LAG_36 <- 36L
THRESHOLD  <- 25L   # PM2.5 exceedance threshold (primary)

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

# Monthly source columns for the lag families
BASE_LAG_SOURCES <- c(
    paste0("days_above_", THRESHOLD), # -> pm25_exceed{THRESHOLD}_dist_lag{k}mo
    "avg_temp",                       # -> avg_temp_mean_lag{k}mo
    "avg_precip"                      # -> avg_precip_mean_lag{k}mo
)

# Columns needed for cleaning, the Stage B fit and Conley SEs. year is added
# below.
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

# Analysis window from config.R
raw <- raw %>% filter(date_month >= START_DATE & date_month <= END_DATE)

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

# year is used by clean_panel_data() and the diagnostics
df$year <- as.integer(format(as.Date(df$date_month), "%Y"))

cat(sprintf("  minimal frame: %s rows x %d cols\n",
    format(nrow(df), big.mark = ","), ncol(df)))
cat(sprintf("  municipalities: %d | date range: %s to %s\n",
    dplyr::n_distinct(df$code_municip),
    as.character(min(df$date_month)), as.character(max(df$date_month))))


# ==============================================================================
# 2. REGENERATE LAG FAMILIES OUT TO 36 MONTHS
# ==============================================================================
# get_lag_matrix() lags within code_municip and needs each municipality's
# rows to be contiguous. It groups internally, so no group_by() is needed.
df <- df %>% arrange(code_municip, date_month)

# --- PM2.5 > THRESHOLD distributed exceedance lags (value at lag k) ----------
# As pollutant_specs_distributed in config.R, primary threshold only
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
# As dose_specs (metric = "mean") in config.R. create_mean_lag() gives the
# rolling mean over lags 1..k, as in the main fit.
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

# Lag 36 must not be entirely NA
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
