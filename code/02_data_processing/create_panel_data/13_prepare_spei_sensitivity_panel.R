# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Build SPEI drought-index lag sidecar for the drought sensitivity
# Description:
#   Produces a small sidecar keyed by (code_municip, date_month) carrying SPEI-03
#   and SPEI-12 plus their 1-24 month distributed-lag columns, so the drought
#   sensitivity run can left_join it onto the primary regression panel without
#   rebuilding the ~1.5M-row panel or touching shared config.
#
#   The lag columns are built with the SAME machinery and naming as the model's
#   temperature/precipitation lags (add_dose_metrics_all + metric "mean"), so the
#   downstream cross-basis helper consumes them with zero special-casing:
#     avg_spei12_mean_lag{1..24}mo   (== rolling mean of SPEI-12 over lags 1..k)
#     avg_spei03_mean_lag{1..24}mo
#   This matches exactly how avg_temp_mean_lag{k}mo / avg_precip_mean_lag{k}mo
#   are constructed in 02_prepare_panel_TB_pm25_data.R.
#
# Input:  data/processed/SPEI/spei_municip_monthly.rds  (from
#         02_data_processing/climate_land_use/03_extract_muni_spei_drought.R)
# Output: data/processed/panel_regression_data/brazil_spei_lags_municip_monthly.rds
# ============================================================================ #
remove(list = ls())

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

MAX_SPEI_LAG <- 24                       # months; matches MAX_LAG in the DLM
LAG_PERIODS  <- seq_len(MAX_SPEI_LAG)
# Keep the sidecar to the regression window; lags need a 24-month warm-up, which
# the extraction file provides back to 2000-01.
SIDECAR_START <- START_DATE              # 2003-01-01 (config.R)
SIDECAR_END   <- END_DATE                # 2023-12-31 (config.R)

# ==============================================================================
# 1. LOAD SPEI MONTHLY
# ==============================================================================
cat("Loading SPEI municipality-monthly data...\n")
spei_path <- file.path(DATA_PROCESSED, "SPEI", "spei_municip_monthly.rds")
if (!file.exists(spei_path)) {
  stop("SPEI monthly file not found: ", spei_path,
       "\nRun 02_data_processing/climate_land_use/03_extract_muni_spei_drought.R first.")
}
spei <- readRDS(spei_path)

# add_dose_metrics_all() expects the source variable named like the model's
# climate vars (avg_*). Rename SPEI columns accordingly.
spei <- spei %>%
  rename(avg_spei03 = spei03, avg_spei12 = spei12) %>%
  arrange(code_municip, date_month)      # contiguity required by get_lag_matrix()

cat(sprintf("  %s muni-months, %s municipalities, %s to %s\n",
            format(nrow(spei), big.mark = ","),
            format(dplyr::n_distinct(spei$code_municip), big.mark = ","),
            as.character(min(spei$date_month)), as.character(max(spei$date_month))))

# ==============================================================================
# 2. BUILD 1-24 MONTH SPEI LAGS (mirrors temp/precip dose-metric construction)
# ==============================================================================
cat("Building SPEI distributed lags (avg_spei{03,12}_mean_lag{1..24}mo)...\n")

spei_dose_specs <- list(
  SPEI12 = list(var = "avg_spei12", lag_periods = LAG_PERIODS),
  SPEI03 = list(var = "avg_spei03", lag_periods = LAG_PERIODS)
)

reset_lag_cache()                         # start clean (shared cache in lag_helpers)
spei_lagged <- add_dose_metrics_all(
  spei,
  specs   = spei_dose_specs,
  metrics = "mean",                       # rolling-mean lags, like avg_temp_mean_lag{k}mo
  direction = "lag"
)

spei12_lag_cols <- sprintf("avg_spei12_mean_lag%dmo", LAG_PERIODS)
spei03_lag_cols <- sprintf("avg_spei03_mean_lag%dmo", LAG_PERIODS)
stopifnot(all(c(spei12_lag_cols, spei03_lag_cols) %in% names(spei_lagged)))

# ==============================================================================
# 3. TRIM TO REGRESSION WINDOW + KEEP ONLY KEYS, CONTEMPORANEOUS, AND LAGS
# ==============================================================================
sidecar <- spei_lagged %>%
  filter(date_month >= SIDECAR_START & date_month <= SIDECAR_END) %>%
  select(
    code_municip, code_municip7, date_month, year, month,
    avg_spei03, avg_spei12,
    all_of(spei12_lag_cols), all_of(spei03_lag_cols)
  )

# ==============================================================================
# 4. QUALITY CHECKS
# ==============================================================================
cat("\n--- Quality checks ---\n")

# (a) lag-1 rolling mean over a single month == previous month's SPEI value.
chk <- spei_lagged %>%
  group_by(code_municip) %>%
  arrange(date_month, .by_group = TRUE) %>%
  mutate(prev_spei12 = dplyr::lag(avg_spei12, 1)) %>%
  ungroup() %>%
  filter(!is.na(prev_spei12), !is.na(avg_spei12_mean_lag1mo))
max_abs_diff <- max(abs(chk$avg_spei12_mean_lag1mo - chk$prev_spei12), na.rm = TRUE)
cat(sprintf("(a) lag1 vs previous-month SPEI-12: max |diff| = %.3e (expect ~0)\n",
            max_abs_diff))
if (max_abs_diff > 1e-8) {
  warning("lag-1 rolling mean does not equal previous-month value — check ordering/contiguity.")
}

# (b) key uniqueness (no fan-out on the downstream join).
n_dup <- sidecar %>% count(code_municip, date_month) %>% filter(n > 1) %>% nrow()
cat(sprintf("(b) duplicate (code_municip, date_month) keys: %d (expect 0)\n", n_dup))
stopifnot(n_dup == 0)

# (c) NA accounting on contemporaneous SPEI (coastal/ocean munis).
cat(sprintf("(c) contemporaneous NA: spei03 %.2f%%, spei12 %.2f%%\n",
            100 * mean(is.na(sidecar$avg_spei03)),
            100 * mean(is.na(sidecar$avg_spei12))))

# ==============================================================================
# 5. SAVE
# ==============================================================================
out_path <- file.path(DATA_PROCESSED, "panel_regression_data",
                      "brazil_spei_lags_municip_monthly.rds")
saveRDS(sidecar, out_path)
cat(sprintf("\nSaved %s rows x %d cols to %s\n",
            format(nrow(sidecar), big.mark = ","), ncol(sidecar), basename(out_path)))

cat("\n================================================================\n")
cat("SPEI lag sidecar ready\n")
cat("================================================================\n")
