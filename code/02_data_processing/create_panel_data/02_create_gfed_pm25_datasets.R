# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Date: 2026-04-23
# Title: Create GFED fire PM2.5 datasets (state / municipality aggregates)
# ---------------------------------------------------------------------------- #
# Description:
# GFED version of 02_create_wildfire_pm25_datasets.R for wildfire-related
# PM2.5. Reads the municipality files from 02_extract_muni_gfed_fire_pm25.R
# and writes aggregates with the same column names as the wildfire versions,
# so downstream scripts can switch source.
#
# Outputs (all in DATA_PROCESSED/GFED_pm25/):
#   1. pm25_gfed_municip_daily.parquet (parquet because it is large)
#        Per municipality × day: date, abbrev_state, name_state,
#        code_municip7, name_municip, mean_pm25, code_municip.
#   2. pm25_gfed_municip_monthly.rds
#        Per municipality × month: abbrev_state, name_state, code_municip7,
#        date_month, year, month, avg/q90/q95/min/max/sd_pm25,
#        days_above_{15,25,35}, n_days, n_days_month.
#   3. pm25_gfed_state_monthly.rds
#        Per state × month: min/avg/median/q90/q95/max/sd_pm25.
#   4. pm25_gfed_state_yearly.rds
#        Per state × year: the same statistics.
#
# State statistics are taken over all municipality-day values (daily
# area-weighted means) in the state-month or state-year, as in the wildfire
# pipeline.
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

gfed_raw[, date_month := as.Date(paste0(year_month, "-01"))]
gfed_raw[, code_state := as.integer(substr(as.character(code_muni), 1, 2))]

cat("Loading state lookup from geobr...\n")
states_sf <- geobr::read_state(year = 2020, simplified = TRUE, showProgress = FALSE)
state_lookup <- data.table(
    code_state   = as.integer(states_sf$code_state),
    abbrev_state = as.character(states_sf$abbrev_state),
    name_state   = as.character(states_sf$name_state)
)
gfed_raw <- merge(gfed_raw, state_lookup, by = "code_state", all.x = TRUE)

# Municipality names for the daily output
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
# code_muni may be stored as numeric or character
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
