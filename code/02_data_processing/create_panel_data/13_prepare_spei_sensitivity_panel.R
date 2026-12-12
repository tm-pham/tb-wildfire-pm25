# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Build SPEI drought-index lag sidecar for the drought sensitivity
# Description:
#   Writes a small table keyed by (code_municip, date_month) with SPEI-03 and
#   SPEI-12 and their 1-24 month lag columns. The drought sensitivity run
#   joins it onto the main regression panel, so the panel need not be rebuilt.
#
#   The lags use the same helper and naming as the temperature and
#   precipitation lags in 02_prepare_panel_TB_pm25_data.R
#   (add_dose_metrics_all, metric "mean"), so the cross-basis helper reads
#   them unchanged:
#     avg_spei12_mean_lag{1..24}mo   (rolling mean of SPEI-12 over lags 1..k)
#     avg_spei03_mean_lag{1..24}mo
#
# Input:  data/processed/SPEI/spei_municip_monthly.rds  (from
#         02_data_processing/climate_land_use/03_extract_muni_spei_drought.R)
# Output: data/processed/panel_regression_data/brazil_spei_lags_municip_monthly.rds
# ============================================================================ #
remove(list = ls())

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

MAX_SPEI_LAG <- 24                       # months, as MAX_LAG in the DLM
LAG_PERIODS  <- seq_len(MAX_SPEI_LAG)
# Restrict to the regression window. The extraction file starts in 2000-01,
# which covers the 24-month lag warm-up.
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

# add_dose_metrics_all() expects variables named like the model's climate
# variables (avg_*).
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

reset_lag_cache()                         # clear the shared lag cache in lag_helpers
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
# 3. TRIM TO REGRESSION WINDOW, KEEP KEYS, CURRENT VALUES AND LAGS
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

# (a) A lag-1 rolling mean should equal the previous month's SPEI value.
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

# (b) Unique keys, so the downstream join does not duplicate rows.
n_dup <- sidecar %>% count(code_municip, date_month) %>% filter(n > 1) %>% nrow()
cat(sprintf("(b) duplicate (code_municip, date_month) keys: %d (expect 0)\n", n_dup))
stopifnot(n_dup == 0)

# (c) Share of missing current-month SPEI (coastal municipalities).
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
