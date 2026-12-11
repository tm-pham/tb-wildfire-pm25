# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Date: 2026-04-23
# Title: Create GFED fire PM2.5 datasets (state / municipality aggregates)
# ---------------------------------------------------------------------------- #
# Description:
# Mirrors 02_create_wildfire_pm25_datasets.R but for GFED fire-attributable
# PM2.5. Input is the municipality-monthly GFED file produced by
# 02_extract_muni_gfed_fire_pm25.R. Outputs three RDS files with column
# names aligned to the wildfire aggregates so downstream scripts (e.g.
# 09d_GFED_composite_map_timeseries_exceedance.R) can swap sources with
# minimal changes.
#
# Outputs (all in DATA_PROCESSED/GFED_pm25/):
#   1. pm25_gfed_municip_daily.parquet
#        Per municipality × day: date, abbrev_state, name_state,
#        code_municip7, name_municip, mean_pm25, code_municip.
#        Schema mirrors pm25_wildfire_municip_daily.rds. Stored as
#        parquet (rather than RDS) since the daily table is large.
#
#   2. pm25_gfed_municip_monthly.rds
#        Per municipality × month: abbrev_state, code_municip7, date_month,
#        year, avg_pm25, q90_pm25, q95_pm25, min_pm25, max_pm25, sd_pm25,
#        days_above_15, days_above_25, days_above_35.
#
#   3. pm25_gfed_state_monthly.rds
#        Per state × month: abbrev_state, name_state, date_month, year,
#        month, min_pm25, avg_pm25, median_pm25, q90_pm25, q95_pm25,
#        max_pm25, sd_pm25 — computed across all municipality-day daily
#        means within the state-month.
#
#   4. pm25_gfed_state_yearly.rds
#        Per state × year: abbrev_state, name_state, year, min_pm25,
#        avg_pm25, median_pm25, q90_pm25, q95_pm25, max_pm25, sd_pm25 —
#        computed across all municipality-day daily means within the
#        state-year.
#
# State-level summaries match the wildfire pipeline's semantics: each
# observation that enters the percentile is a daily area-weighted PM2.5
# mean for one municipality on one day.
# ============================================================================ #
remove(list = ls())

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

# ==============================================================================
# 1. Paths
# ==============================================================================
GFED_DIR <- file.path(DATA_PROCESSED, "GFED_pm25")
stopifnot(dir.exists(GFED_DIR))

input_path       <- file.path(GFED_DIR, "fire_pm25_monthly_municipality.rds")
input_path_daily <- file.path(GFED_DIR, "fire_pm25_daily_municipality.parquet")

# ==============================================================================
# 2. Load municipality-monthly GFED data
# ==============================================================================
cat("Loading municipality-monthly GFED data...\n")
gfed_raw <- as.data.table(readRDS(input_path))

# Derive date_month (Date) and state code
gfed_raw[, date_month := as.Date(paste0(year_month, "-01"))]
gfed_raw[, code_state := as.integer(substr(as.character(code_muni), 1, 2))]

# State abbrev / name lookup via geobr
cat("Loading state lookup from geobr...\n")
states_sf <- geobr::read_state(year = 2020, simplified = TRUE, showProgress = FALSE)
state_lookup <- data.table(
    code_state   = as.integer(states_sf$code_state),
    abbrev_state = as.character(states_sf$abbrev_state),
    name_state   = as.character(states_sf$name_state)
)
gfed_raw <- merge(gfed_raw, state_lookup, by = "code_state", all.x = TRUE)

# Municipality lookup (for name_municip in the daily output)
cat("Loading municipality lookup from geobr...\n")
munis_sf <- geobr::read_municipality(
    year = 2020, simplified = TRUE, showProgress = FALSE
)
muni_lookup <- data.table(
    code_muni    = as.character(munis_sf$code_muni),
    name_municip = as.character(munis_sf$name_muni)
)

# ==============================================================================
# 3. Municipality × day (renamed to match wildfire column layout)
# ==============================================================================
cat("Loading municipality-daily GFED data...\n")
gfed_daily_raw <- as.data.table(arrow::read_parquet(input_path_daily))
# Normalize code_muni to character so merges line up regardless of whether
# the parquet column was stored as numeric or character.
gfed_daily_raw[, code_muni  := as.character(code_muni)]
gfed_daily_raw[, code_state := as.integer(substr(code_muni, 1, 2))]
gfed_daily_raw <- merge(gfed_daily_raw, state_lookup, by = "code_state", all.x = TRUE)
gfed_daily_raw <- merge(
    gfed_daily_raw, muni_lookup,
    by = "code_muni", all.x = TRUE
)

cat("Building pm25_gfed_municip_daily...\n")
pm25_gfed_municip_daily <- gfed_daily_raw[, .(
    date,
    abbrev_state,
    name_state,
    code_municip7 = as.numeric(code_muni),
    name_municip,
    mean_pm25     = fire_pm25_mean,
    code_municip  = as.numeric(substr(as.character(code_muni), 1, 6))
)][order(date, code_municip7)]

arrow::write_parquet(
    pm25_gfed_municip_daily,
    sink = file.path(GFED_DIR, "pm25_gfed_municip_daily.parquet")
)

# ==============================================================================
# 4. Municipality × month (renamed to match wildfire column layout)
# ==============================================================================
cat("Building pm25_gfed_municip_monthly...\n")
pm25_gfed_municip_monthly <- gfed_raw[, .(
    abbrev_state,
    name_state,
    code_municip7 = as.numeric(code_muni),
    date_month,
    year,
    month,
    avg_pm25      = fire_pm25_month_mean,
    q90_pm25      = fire_pm25_month_q90,
    q95_pm25      = fire_pm25_month_q95,
    min_pm25      = fire_pm25_month_min,
    max_pm25      = fire_pm25_month_max,
    sd_pm25       = fire_pm25_month_sd,
    days_above_15 = fire_exceed_15,
    days_above_25 = fire_exceed_25,
    days_above_35 = fire_exceed_35,
    n_days        = n_days,
    n_days_month  = n_days_month
)][order(year, date_month, code_municip7)]

saveRDS(
    pm25_gfed_municip_monthly,
    file = file.path(GFED_DIR, "pm25_gfed_municip_monthly.rds")
)

# ==============================================================================
# 5. State × month aggregates (from daily municipality means)
# ==============================================================================
cat("Building pm25_gfed_state_monthly...\n")

# Add year/month/date_month to the daily table before aggregating
pm25_gfed_municip_daily[, `:=`(
    year       = year(date),
    month      = month(date),
    date_month = floor_date(date, unit = "month")
)]

pm25_gfed_state_monthly <- pm25_gfed_municip_daily[, .(
    min_pm25    = min(mean_pm25, na.rm = TRUE),
    avg_pm25    = mean(mean_pm25, na.rm = TRUE),
    median_pm25 = as.numeric(median(mean_pm25, na.rm = TRUE)),
    q90_pm25    = as.numeric(quantile(mean_pm25, 0.90, na.rm = TRUE)),
    q95_pm25    = as.numeric(quantile(mean_pm25, 0.95, na.rm = TRUE)),
    max_pm25    = max(mean_pm25, na.rm = TRUE),
    sd_pm25     = sd(mean_pm25, na.rm = TRUE)
), by = .(abbrev_state, name_state, year, month, date_month)][
    order(year, month, abbrev_state)
]

saveRDS(
    pm25_gfed_state_monthly,
    file = file.path(GFED_DIR, "pm25_gfed_state_monthly.rds")
)

# ==============================================================================
# 6. State × year aggregates (from daily municipality means)
# ==============================================================================
cat("Building pm25_gfed_state_yearly...\n")
pm25_gfed_state_yearly <- pm25_gfed_municip_daily[, .(
    min_pm25    = min(mean_pm25, na.rm = TRUE),
    avg_pm25    = mean(mean_pm25, na.rm = TRUE),
    median_pm25 = as.numeric(median(mean_pm25, na.rm = TRUE)),
    q90_pm25    = as.numeric(quantile(mean_pm25, 0.90, na.rm = TRUE)),
    q95_pm25    = as.numeric(quantile(mean_pm25, 0.95, na.rm = TRUE)),
    max_pm25    = max(mean_pm25, na.rm = TRUE),
    sd_pm25     = sd(mean_pm25, na.rm = TRUE)
), by = .(abbrev_state, name_state, year)][order(year, abbrev_state)]

saveRDS(
    pm25_gfed_state_yearly,
    file = file.path(GFED_DIR, "pm25_gfed_state_yearly.rds")
)

cat("\n✓ GFED PM2.5 aggregates saved to:", GFED_DIR, "\n")
cat("  - pm25_gfed_municip_daily.parquet\n")
cat("  - pm25_gfed_municip_monthly.rds\n")
cat("  - pm25_gfed_state_monthly.rds\n")
cat("  - pm25_gfed_state_yearly.rds\n")
