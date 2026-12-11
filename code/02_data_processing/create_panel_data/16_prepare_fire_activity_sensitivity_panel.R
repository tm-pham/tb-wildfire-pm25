# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Build local-fire-activity lag sidecar for the fire-vs-smoke sensitivity
# Description:
#   Produces a small sidecar keyed by (code_municip, date_month) carrying local
#   fire activity (Global Fire Atlas) and its 1-24 month distributed-lag
#   columns, so the fire-vs-smoke sensitivity run can left_join it onto the
#   primary regression panel without rebuilding it.
#
#   Two transformed monthly fire measures (burned area is extremely skewed and
#   ~88% of municipality-months are zero):
#     avg_fire  = log(1 + % of municipality area burned)   (primary; scale-free
#                 across municipalities of very different size)
#     avg_nfire = log(1 + number of fires ignited)
#   Lags use the SAME machinery and naming as the model's temperature /
#   precipitation lags (add_dose_metrics_all + metric "mean"):
#     avg_fire_mean_lag{1..24}mo, avg_nfire_mean_lag{1..24}mo
#
# Input:  data/processed/fire_activity/gfa_fire_municip_monthly.rds
#         (from 02_data_processing/climate_land_use/04_extract_muni_gfa_fire_activity.R)
# Output: data/processed/panel_regression_data/brazil_fire_activity_lags_municip_monthly.rds
# ============================================================================ #
remove(list = ls())

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

MAX_FIRE_LAG <- 24                       # months; matches MAX_LAG in the DLM
LAG_PERIODS  <- seq_len(MAX_FIRE_LAG)
SIDECAR_START <- START_DATE              # 2003-01-01 (config.R)
SIDECAR_END   <- END_DATE                # 2023-12-31 (config.R)

# ==============================================================================
# 1. LOAD FIRE ACTIVITY MONTHLY
# ==============================================================================
cat("Loading GFA fire-activity municipality-monthly data...\n")
fire_path <- file.path(DATA_PROCESSED, "fire_activity", "gfa_fire_municip_monthly.rds")
fire <- readRDS(fire_path) %>%
  as.data.frame() %>%
  mutate(
    code_municip = as.numeric(code_municip),
    avg_fire  = log1p(burned_pct),
    avg_nfire = log1p(n_fires)
  ) %>%
  select(code_municip, date_month, n_fires, burned_km2, burned_pct, avg_fire, avg_nfire) %>%
  arrange(code_municip, date_month)      # contiguity required by get_lag_matrix()

cat(sprintf("  %s muni-months, %s municipalities, %s to %s\n",
            format(nrow(fire), big.mark = ","),
            format(dplyr::n_distinct(fire$code_municip), big.mark = ","),
            as.character(min(fire$date_month)), as.character(max(fire$date_month))))

# ==============================================================================
# 2. BUILD 1-24 MONTH FIRE LAGS (mirrors temp/precip dose-metric construction)
# ==============================================================================
cat("Building fire distributed lags (avg_{fire,nfire}_mean_lag{1..24}mo)...\n")

reset_lag_cache()
fire_lagged <- add_dose_metrics_all(
  fire,
  specs = list(
    FIRE  = list(var = "avg_fire",  lag_periods = LAG_PERIODS),
    NFIRE = list(var = "avg_nfire", lag_periods = LAG_PERIODS)
  ),
  metrics   = "mean",
  direction = "lag"
)

fire_lag_cols  <- sprintf("avg_fire_mean_lag%dmo",  LAG_PERIODS)
nfire_lag_cols <- sprintf("avg_nfire_mean_lag%dmo", LAG_PERIODS)
stopifnot(all(c(fire_lag_cols, nfire_lag_cols) %in% names(fire_lagged)))

# ==============================================================================
# 3. TRIM TO REGRESSION WINDOW
# ==============================================================================
sidecar <- fire_lagged %>%
  filter(date_month >= SIDECAR_START & date_month <= SIDECAR_END) %>%
  select(code_municip, date_month, n_fires, burned_km2, burned_pct,
         avg_fire, avg_nfire, all_of(fire_lag_cols), all_of(nfire_lag_cols))

# ==============================================================================
# 4. QUALITY CHECKS
# ==============================================================================
cat("\n--- Quality checks ---\n")

# (a) lag-1 rolling mean over a single month == previous month's value.
chk <- fire_lagged %>%
  group_by(code_municip) %>%
  arrange(date_month, .by_group = TRUE) %>%
  mutate(prev_fire = dplyr::lag(avg_fire, 1)) %>%
  ungroup() %>%
  filter(!is.na(prev_fire), !is.na(avg_fire_mean_lag1mo))
max_abs_diff <- max(abs(chk$avg_fire_mean_lag1mo - chk$prev_fire), na.rm = TRUE)
cat(sprintf("(a) lag1 vs previous-month fire: max |diff| = %.3e (expect ~0)\n", max_abs_diff))
if (max_abs_diff > 1e-8) {
  warning("lag-1 rolling mean does not equal previous-month value — check ordering/contiguity.")
}

# (b) key uniqueness (no fan-out on the downstream join).
n_dup <- sidecar %>% count(code_municip, date_month) %>% filter(n > 1) %>% nrow()
cat(sprintf("(b) duplicate (code_municip, date_month) keys: %d (expect 0)\n", n_dup))
stopifnot(n_dup == 0)

# (c) lag-24 completeness from 2005-01 (first month the PM2.5 lags are complete).
cat(sprintf("(c) lag24 NA from 2005-01: %.2f%% (expect 0)\n",
            100 * mean(is.na(sidecar$avg_fire_mean_lag24mo[sidecar$date_month >= as.Date("2005-01-01")]))))

# ==============================================================================
# 5. SAVE
# ==============================================================================
out_path <- file.path(DATA_PROCESSED, "panel_regression_data",
                      "brazil_fire_activity_lags_municip_monthly.rds")
saveRDS(sidecar, out_path)
cat(sprintf("\nSaved %s rows x %d cols to %s\n",
            format(nrow(sidecar), big.mark = ","), ncol(sidecar), basename(out_path)))

cat("\n================================================================\n")
cat("Fire-activity lag sidecar ready\n")
cat("================================================================\n")
