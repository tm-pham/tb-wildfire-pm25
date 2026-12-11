# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Build relative-humidity lag sidecar for the humidity sensitivity
# Description:
#   Produces a small sidecar keyed by (code_municip, date_month) carrying monthly
#   mean relative humidity and its 1-24 month distributed-lag columns, so the
#   humidity sensitivity run can left_join it onto the primary regression panel
#   without rebuilding the ~1.5M-row panel or touching shared config.
#
#   Humidity is the CAMS municipality-daily RH (same product as temperature,
#   02_brazil_climate_data_prep.R), so RH and temperature are internally
#   consistent. The lag columns are built with the SAME machinery and naming as
#   the model's temperature/precipitation lags (add_dose_metrics_all + metric
#   "mean"):
#     avg_hum_mean_lag{1..24}mo
#   CAMS starts 2003-01, the same as temperature, so the 2003-2004 lag warm-up
#   is NA on exactly the rows where the temperature lags are already NA.
#
# Input:  data/processed/relative_humidity/Brazil_hum_data_municip_monthly.rds
#         (from 02_data_processing/climate_land_use/02_brazil_climate_data_prep.R)
# Output: data/processed/panel_regression_data/brazil_humidity_lags_municip_monthly.rds
# ============================================================================ #
remove(list = ls())

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

MAX_HUM_LAG <- 24                        # months; matches MAX_LAG in the DLM
LAG_PERIODS <- seq_len(MAX_HUM_LAG)
SIDECAR_START <- START_DATE              # 2003-01-01 (config.R)
SIDECAR_END   <- END_DATE                # 2023-12-31 (config.R)

# ==============================================================================
# 1. LOAD HUMIDITY MONTHLY
# ==============================================================================
cat("Loading relative-humidity municipality-monthly data...\n")
hum_path <- file.path(DATA_PROCESSED, "relative_humidity", "Brazil_hum_data_municip_monthly.rds")
# CD_MUN 4300001/4300002 are the RS lagoon "Areas Operacionais" (Lagoa Mirim,
# Lagoa dos Patos): water bodies, not municipalities, and both truncate to the
# 6-digit code 430000. Not in the TB panel; drop to keep keys unique.
hum <- readRDS(hum_path) %>%
  filter(code_municip != 430000) %>%
  select(code_municip, date_month, avg_hum) %>%
  arrange(code_municip, date_month)      # contiguity required by get_lag_matrix()

n_dup_src <- hum %>% count(code_municip, date_month) %>% filter(n > 1) %>% nrow()
stopifnot(n_dup_src == 0)

cat(sprintf("  %s muni-months, %s municipalities, %s to %s\n",
            format(nrow(hum), big.mark = ","),
            format(dplyr::n_distinct(hum$code_municip), big.mark = ","),
            as.character(min(hum$date_month)), as.character(max(hum$date_month))))

# ==============================================================================
# 2. BUILD 1-24 MONTH HUMIDITY LAGS (mirrors temp/precip dose-metric construction)
# ==============================================================================
cat("Building humidity distributed lags (avg_hum_mean_lag{1..24}mo)...\n")

reset_lag_cache()
hum_lagged <- add_dose_metrics_all(
  hum,
  specs     = list(HUM = list(var = "avg_hum", lag_periods = LAG_PERIODS)),
  metrics   = "mean",
  direction = "lag"
)

hum_lag_cols <- sprintf("avg_hum_mean_lag%dmo", LAG_PERIODS)
stopifnot(all(hum_lag_cols %in% names(hum_lagged)))

# ==============================================================================
# 3. TRIM TO REGRESSION WINDOW
# ==============================================================================
sidecar <- hum_lagged %>%
  filter(date_month >= SIDECAR_START & date_month <= SIDECAR_END) %>%
  select(code_municip, date_month, avg_hum, all_of(hum_lag_cols))

# ==============================================================================
# 4. QUALITY CHECKS
# ==============================================================================
cat("\n--- Quality checks ---\n")

# (a) lag-1 rolling mean over a single month == previous month's RH.
chk <- hum_lagged %>%
  group_by(code_municip) %>%
  arrange(date_month, .by_group = TRUE) %>%
  mutate(prev_hum = dplyr::lag(avg_hum, 1)) %>%
  ungroup() %>%
  filter(!is.na(prev_hum), !is.na(avg_hum_mean_lag1mo))
max_abs_diff <- max(abs(chk$avg_hum_mean_lag1mo - chk$prev_hum), na.rm = TRUE)
cat(sprintf("(a) lag1 vs previous-month RH: max |diff| = %.3e (expect ~0)\n", max_abs_diff))
if (max_abs_diff > 1e-8) {
  warning("lag-1 rolling mean does not equal previous-month value — check ordering/contiguity.")
}

# (b) key uniqueness (no fan-out on the downstream join).
n_dup <- sidecar %>% count(code_municip, date_month) %>% filter(n > 1) %>% nrow()
cat(sprintf("(b) duplicate (code_municip, date_month) keys: %d (expect 0)\n", n_dup))
stopifnot(n_dup == 0)

# (c) NA accounting: only the 2003-2004 warm-up should be NA at lag 24.
cat(sprintf("(c) contemporaneous NA: %.2f%% | lag24 NA from 2005-01: %.2f%%\n",
            100 * mean(is.na(sidecar$avg_hum)),
            100 * mean(is.na(sidecar$avg_hum_mean_lag24mo[sidecar$date_month >= as.Date("2005-01-01")]))))

# ==============================================================================
# 5. SAVE
# ==============================================================================
out_path <- file.path(DATA_PROCESSED, "panel_regression_data",
                      "brazil_humidity_lags_municip_monthly.rds")
saveRDS(sidecar, out_path)
cat(sprintf("\nSaved %s rows x %d cols to %s\n",
            format(nrow(sidecar), big.mark = ","), ncol(sidecar), basename(out_path)))

cat("\n================================================================\n")
cat("Humidity lag sidecar ready\n")
cat("================================================================\n")
