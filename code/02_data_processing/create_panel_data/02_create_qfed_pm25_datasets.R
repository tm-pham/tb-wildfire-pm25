# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Date: 2026-04-24
# Title: Create QFED fire PM2.5 datasets (state / municipality aggregates)
# ---------------------------------------------------------------------------- #
# Description:
# QFED counterpart of 02_create_gfed_pm25_datasets.R. Input is the
# municipality-monthly QFED file produced by
# 02_extract_muni_qfed_fire_pm25.R. Outputs three RDS files with column
# names aligned to the wildfire / GFED aggregates so downstream scripts (e.g.
# 09f_QFED_composite_map_timeseries_exceedance.R) can swap sources with
# minimal changes.
#
# Outputs (all in DATA_PROCESSED/QFED_pm25/):
#   1. pm25_qfed_municip_monthly.rds
#   2. pm25_qfed_state_monthly.rds
#   3. pm25_qfed_state_yearly.rds
#
# As with the GFED pipeline, the monthly municipality input is already a
# summary of daily values, so state-level quantiles are means of monthly
# municipality quantiles (a summary of summaries, not a true quantile of
# daily values).
# ============================================================================ #
remove(list = ls())

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

# ==============================================================================
# 1. Paths
# ==============================================================================
QFED_DIR <- file.path(DATA_PROCESSED, "QFED_pm25")
stopifnot(dir.exists(QFED_DIR))

input_path <- file.path(QFED_DIR, "fire_pm25_monthly_municipality.rds")

# ==============================================================================
# 2. Load municipality-monthly QFED data
# ==============================================================================
cat("Loading municipality-monthly QFED data...\n")
qfed_raw <- as.data.table(readRDS(input_path))

# Derive date_month (Date) and state code
qfed_raw[, date_month := as.Date(paste0(year_month, "-01"))]
qfed_raw[, code_state := as.integer(substr(as.character(code_muni), 1, 2))]

# State abbrev / name lookup via geobr
cat("Loading state lookup from geobr...\n")
states_sf <- geobr::read_state(year = 2020, simplified = TRUE, showProgress = FALSE)
state_lookup <- data.table(
    code_state   = as.integer(states_sf$code_state),
    abbrev_state = as.character(states_sf$abbrev_state),
    name_state   = as.character(states_sf$name_state)
)
qfed_raw <- merge(qfed_raw, state_lookup, by = "code_state", all.x = TRUE)

# ==============================================================================
# 3. Municipality × month (renamed to match wildfire column layout)
# ==============================================================================
cat("Building pm25_qfed_municip_monthly...\n")
pm25_qfed_municip_monthly <- qfed_raw[, .(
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
    pm25_qfed_municip_monthly,
    file = file.path(QFED_DIR, "pm25_qfed_municip_monthly.rds")
)

# ==============================================================================
# 4. State × month aggregates (mean across municipalities)
# ==============================================================================
cat("Building pm25_qfed_state_monthly...\n")
pm25_qfed_state_monthly <- pm25_qfed_municip_monthly[, .(
    avg_pm25 = mean(avg_pm25, na.rm = TRUE),
    q90_pm25 = mean(q90_pm25, na.rm = TRUE),
    q95_pm25 = mean(q95_pm25, na.rm = TRUE)
), by = .(abbrev_state, name_state, year, month, date_month)][
    order(year, month, abbrev_state)
]

saveRDS(
    pm25_qfed_state_monthly,
    file = file.path(QFED_DIR, "pm25_qfed_state_monthly.rds")
)

# ==============================================================================
# 5. State × year aggregates (mean across municipality-months)
# ==============================================================================
cat("Building pm25_qfed_state_yearly...\n")
pm25_qfed_state_yearly <- pm25_qfed_municip_monthly[, .(
    avg_pm25 = mean(avg_pm25, na.rm = TRUE),
    q90_pm25 = mean(q90_pm25, na.rm = TRUE),
    q95_pm25 = mean(q95_pm25, na.rm = TRUE)
), by = .(abbrev_state, name_state, year)][order(year, abbrev_state)]

saveRDS(
    pm25_qfed_state_yearly,
    file = file.path(QFED_DIR, "pm25_qfed_state_yearly.rds")
)

cat("\n✓ QFED PM2.5 aggregates saved to:", QFED_DIR, "\n")
cat("  - pm25_qfed_municip_monthly.rds\n")
cat("  - pm25_qfed_state_monthly.rds\n")
cat("  - pm25_qfed_state_yearly.rds\n")
