# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Relative-humidity sensitivity for the penalized threshold DLM
# ------------------------------------------------------------------------------
# Description:
# Humidity-adjusted sensitivity of the headline penalized P-spline threshold DLM
# (PM2.5 > 25 exceedance -> TB), in response to Reviewer 4 (comment 6). Fits a
# SINGLE model that mirrors the headline Stage B (PM2.5 + temperature +
# precipitation) and ADDS monthly mean relative humidity as a 1-24 month
# natural-spline distributed-lag cross-basis (df=3) -- the same form
# temperature/precipitation already take.
#
#   Model: total_cases ~ PM2.5 exceedance (penalized P-spline over lag)
#                        + temp (ns df=3) + precip (ns df=3)
#                        + relative humidity (ns df=3)   <-- the adjustment
#                        + prop_geneXpert + pandemic phase
#                        + muni + state×year + state×month FE
#                        + offset(log(population)),  Poisson log-link
#
# Unlike SPEI, humidity is not on the drought -> fire -> smoke pathway in any
# strong sense, so this is a plain confounding check, not a lower bound.
#
# This script does NOT refit the non-humidity baseline -- compare the PM2.5
# lag-response saved here to the EXISTING main-analysis output
# (run_spline_threshold_penalized.R Stage B: results/lag_response_stageB.rds)
# with FigS_humidity_sensitivity.R. The PM2.5 lag-response is saved in the
# identical structure.
#
# Prereqs:
#   data/processed/panel_regression_data/brazil_humidity_lags_municip_monthly.rds
#     <- 02_data_processing/create_panel_data/15_prepare_humidity_sensitivity_panel.R
#
# Outputs: {PANEL_RESULTS}/spline_dlm_threshold_penalized_humidity/{ts}_.../
#          README.txt, models/, results/, plots/, log/
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================

Sys.setenv(PM25_SOURCE = "GFED_fire")
PM25_SOURCE <- Sys.getenv("PM25_SOURCE")

source(here::here("00_config/init.R"))


# ==============================================================================
# USER CONFIGURATION  (held at headline-model primary settings)
# ==============================================================================

THRESHOLD      <- 25         # PM2.5 exceedance threshold
POLLUTANT_TYPE <- "PM2.5"
TYPE_CLEAN     <- "pm25"
MAX_LAG        <- 24
MIN_LAG        <- 1
LAG_K          <- 8          # PM2.5 penalized P-spline basis dim (headline k=8)
LAG_RANGE      <- c(MIN_LAG, MAX_LAG)
SCALE_PER      <- 14         # report PM2.5 effect per +14 high-exposure days
TEMP_LAG_DF    <- 3          # unpenalized ns df for climate / humidity cross-bases
PRECIP_LAG_DF  <- 3
HUM_LAG_DF     <- 3
SCALE_PER_HUM  <- 10         # report humidity effect per +10 percentage points RH
CONLEY_CUTOFF  <- 300        # km; primary spatial-HAC cutoff
NTHREADS       <- 1
INCLUDE_PANDEMIC_PHASE <- TRUE
ADDITIONAL_COVARS <- c(
  "prop_geneXpert",
  if (INCLUDE_PANDEMIC_PHASE) "state_pandemic_phase"
)
FE_TERMS   <- c("code_municip", "state_year", "state_month")
FE_LABEL   <- "muni+state×year+state×month"
family_obj <- poisson(link = "log")

# Wiring smoke-test knob: comma-separated state abbreviations restrict the panel
# to those states (e.g. "MT,PA,RO") to validate the pipeline cheaply before the
# national run. "" (default) = full national sample.
SUBSET_STATES <- Sys.getenv("HUM_SUBSET_STATES", "")

RUN_SUFFIX <- sprintf("rh_addon_exceed%d_k%d_lag%d_%d", THRESHOLD, LAG_K, MIN_LAG, MAX_LAG)
RUN_DESCRIPTION <- sprintf(
  "Relative-humidity-adjusted penalized threshold DLM: %s > %d, k=%d, lags %d-%d, FE=%s",
  POLLUTANT_TYPE, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG, FE_LABEL
)

cat("==============================================================\n")
cat(sprintf("RELATIVE HUMIDITY SENSITIVITY: %s > %d EXCEEDANCE -> TB\n", POLLUTANT_TYPE, THRESHOLD))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_humidity")
if (nzchar(SUBSET_STATES)) output_base <- file.path(output_base, "_smoke_tests")
run_dirs <- create_run_output_dir(
  base_dir       = output_base,
  run_label      = "humidity",
  suffix         = RUN_SUFFIX,
  pandemic_phase = INCLUDE_PANDEMIC_PHASE,
  description    = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(run_dirs$log_dir, paste0("humidity_sensitivity_run_", run_timestamp, ".txt"))
log_lines <- character()


# ==============================================================================
# 2. LOAD, CLEAN, JOIN HUMIDITY LAGS
# ==============================================================================

log_msg("Loading analysis data...")
analysis_data <- readRDS(file.path(DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA)) %>%
  filter(date_month >= START_DATE & date_month <= END_DATE)

if (nzchar(SUBSET_STATES)) {
  keep_states <- trimws(strsplit(SUBSET_STATES, ",")[[1]])
  analysis_data <- analysis_data %>% filter(abbrev_state %in% keep_states)
  log_msg(sprintf("SUBSET_STATES smoke-test: %s -> %s rows (NOT a production run)",
                  paste(keep_states, collapse = ","),
                  format(nrow(analysis_data), big.mark = ",")))
}

# Headline cleaning (identical settings to run_spline_threshold_penalized.R).
log_msg("Applying clean_panel_data() — full sample restrictions (headline settings).")
cleaned_result <- clean_panel_data(
  data = analysis_data,
  min_population = 1000,
  max_zero_frac = 1.0,
  min_pm25_coverage = 0.5,
  max_lag = 24,
  require_full_panel = TRUE,
  analysis_start_year = 2003
)
analysis_df <- cleaned_result$data
rm(analysis_data, cleaned_result); invisible(gc())

# --- Join humidity lags (keyed by code_municip + date_month) ---
hum_sidecar_path <- file.path(DATA_PROCESSED, "panel_regression_data",
                              "brazil_humidity_lags_municip_monthly.rds")
if (!file.exists(hum_sidecar_path)) {
  stop("Humidity lag sidecar not found: ", hum_sidecar_path,
       "\nRun 02_data_processing/create_panel_data/15_prepare_humidity_sensitivity_panel.R first.")
}
HUM_LAG_VARS <- sprintf("avg_hum_mean_lag%dmo", 1:MAX_LAG)
hum_sidecar <- readRDS(hum_sidecar_path) %>%
  select(code_municip, date_month, all_of(HUM_LAG_VARS))

n_before_join <- nrow(analysis_df)
analysis_df <- analysis_df %>%
  left_join(hum_sidecar, by = c("code_municip", "date_month"))
stopifnot(nrow(analysis_df) == n_before_join)   # left join must not fan out
log_msg(sprintf("Joined humidity lags: +%d columns, rows unchanged (%s)",
                length(HUM_LAG_VARS), format(nrow(analysis_df), big.mark = ",")))

ACTUAL_START_DATE <- as.Date(min(analysis_df$date_month))
ACTUAL_END_DATE   <- as.Date(max(analysis_df$date_month))

# Factors for FEs + pandemic phase (same as headline).
analysis_df <- prepare_bam_factors(analysis_df)
if (INCLUDE_PANDEMIC_PHASE) analysis_df <- add_pandemic_phase(analysis_df)

# Derived PM2.5 / climate distributed-lag columns (same as headline Stage B).
EXCEED_LAG_VARS <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo")
TEMP_LAG_VARS   <- paste0("avg_temp_mean_lag",   1:MAX_LAG, "mo")
PRECIP_LAG_VARS <- paste0("avg_precip_mean_lag", 1:MAX_LAG, "mo")
stopifnot(all(EXCEED_LAG_VARS %in% names(analysis_df)),
          all(TEMP_LAG_VARS   %in% names(analysis_df)),
          all(PRECIP_LAG_VARS %in% names(analysis_df)))

# Keep only the columns the fit needs (the panel carries ~1,050; dropping the
# rest frees most of the memory before the cross-bases are built).
analysis_df <- analysis_df %>%
  select(all_of(c(OUTCOME_VAR, "population", "lat", "lon", "date_month",
                  "abbrev_state", FE_TERMS, ADDITIONAL_COVARS,
                  EXCEED_LAG_VARS, TEMP_LAG_VARS, PRECIP_LAG_VARS, HUM_LAG_VARS)))
invisible(gc())

# Collinearity of the new term with the existing climate terms (lag-1 and the
# 24-month mean, which is the longest rolling-mean window).
cor_tbl <- data.frame(
  window   = c("lag 1", "lag 1", "1-24 mo mean", "1-24 mo mean"),
  pair     = rep(c("RH vs temperature", "RH vs precipitation"), 2),
  pearson_r = c(
    cor(analysis_df$avg_hum_mean_lag1mo,  analysis_df$avg_temp_mean_lag1mo,    use = "complete.obs"),
    cor(analysis_df$avg_hum_mean_lag1mo,  analysis_df$avg_precip_mean_lag1mo,  use = "complete.obs"),
    cor(analysis_df$avg_hum_mean_lag24mo, analysis_df$avg_temp_mean_lag24mo,   use = "complete.obs"),
    cor(analysis_df$avg_hum_mean_lag24mo, analysis_df$avg_precip_mean_lag24mo, use = "complete.obs")
  )
)
log_msg("Collinearity of RH with existing climate covariates (Pearson r):")
for (i in seq_len(nrow(cor_tbl))) {
  log_msg(sprintf("  %-12s %-22s r = %+.3f", cor_tbl$window[i], cor_tbl$pair[i], cor_tbl$pearson_r[i]))
}

write_run_readme(
  run_dir     = run_dirs$run_dir,
  script_name = "run_humidity_sensitivity.R",
  description = RUN_DESCRIPTION,
  params = list(
    "PM25_SOURCE" = PM25_SOURCE, "THRESHOLD" = THRESHOLD,
    "MIN_LAG" = MIN_LAG, "MAX_LAG" = MAX_LAG, "LAG_K" = LAG_K,
    "SCALE_PER" = SCALE_PER, "SCALE_PER_HUM" = SCALE_PER_HUM,
    "TEMP_LAG_DF" = TEMP_LAG_DF, "PRECIP_LAG_DF" = PRECIP_LAG_DF,
    "HUM_LAG_DF" = HUM_LAG_DF, "CONLEY_CUTOFF" = CONLEY_CUTOFF,
    "ADDITIONAL_COVARS" = ADDITIONAL_COVARS, "FE" = FE_LABEL,
    "OUTCOME_VAR" = OUTCOME_VAR,
    "START_DATE" = as.character(ACTUAL_START_DATE),
    "END_DATE"   = as.character(ACTUAL_END_DATE)
  ),
  sections = list(
    "Model structure" = c(
      "Single fit: PM2.5 exceedance (penalized P-spline over lag)",
      "  + temperature (ns df=3) + precipitation (ns df=3)",
      "  + relative humidity (CAMS monthly mean RH, ns df=3, lags 1-24)   <-- the adjustment",
      "Fixed effects: muni + state×year + state×month",
      "Conley spatial-HAC SEs (cutoff = 300 km) on the PM2.5 block",
      "No baseline refit here -- compare the saved PM2.5 lag-response to the",
      "existing main-analysis output (Stage B: lag_response_stageB.rds)."
    )
  )
)
append_run_readme_section(run_dirs$run_dir, "Data extent (observed)",
                          summarize_data_extent(analysis_df))
append_run_readme_section(run_dirs$run_dir, "Collinearity (Pearson r)",
                          sprintf("%-12s %-22s r = %+.3f", cor_tbl$window, cor_tbl$pair, cor_tbl$pearson_r))


# ==============================================================================
# 3. BUILD CROSS-BASIS BLOCKS
# ==============================================================================
# Only the PM2.5 block is penalized (paraPen); temp/precip/humidity are
# unpenalized natural-spline cross-bases.

log_msg("\nBuilding cross-basis blocks (PM2.5 penalized + temp/precip/RH ns)...")

pl <- create_penalized_lag_block(
  data = analysis_df, lag_varnames = EXCEED_LAG_VARS,
  k = LAG_K, lag_range = LAG_RANGE, prefix = "dl_mat", verbose = TRUE
)
cb_temp <- create_spline_crossbasis(
  data = pl$data, lag_varnames = TEMP_LAG_VARS,
  lag_df = TEMP_LAG_DF, lag_range = LAG_RANGE, prefix = "temp_cb", verbose = FALSE
)
cb_precip <- create_spline_crossbasis(
  data = cb_temp$data, lag_varnames = PRECIP_LAG_VARS,
  lag_df = PRECIP_LAG_DF, lag_range = LAG_RANGE, prefix = "precip_cb", verbose = FALSE
)
cb_hum <- create_spline_crossbasis(
  data = cb_precip$data, lag_varnames = HUM_LAG_VARS,
  lag_df = HUM_LAG_DF, lag_range = LAG_RANGE, prefix = "hum_cb", verbose = FALSE
)
model_data <- cb_hum$data
rm(analysis_df); pl$data <- cb_temp$data <- cb_precip$data <- cb_hum$data <- NULL
invisible(gc())

# --- Complete-case sample: headline cleaning + humidity completeness ----------
needed <- c(OUTCOME_VAR, "population", "lat", "lon",
            cb_temp$cb_names, cb_precip$cb_names, cb_hum$cb_names,
            ADDITIONAL_COVARS)
ok <- stats::complete.cases(model_data[, needed]) &
      stats::complete.cases(model_data$dl_mat) &
      !is.na(model_data$population) & model_data$population > 0
n_full <- nrow(model_data)
model_data <- model_data[ok, ]
log_msg(sprintf(
  "Analytic sample: %s of %s rows (dropped %s / %.2f%%, lag warm-up + NA population)",
  format(nrow(model_data), big.mark = ","), format(n_full, big.mark = ","),
  format(n_full - nrow(model_data), big.mark = ","),
  100 * (n_full - nrow(model_data)) / n_full))
N_TB_CASES <- sum(model_data[[OUTCOME_VAR]], na.rm = TRUE)
log_msg(sprintf("Municipalities: %d | TB cases covered: %s",
                dplyr::n_distinct(model_data$code_municip),
                format(N_TB_CASES, big.mark = ",")))


# ==============================================================================
# 4. FIT THE HUMIDITY ADD-ON MODEL
# ==============================================================================

log_msg("\nFitting relative-humidity add-on model...")
rhs <- c("0 + dl_mat", cb_temp$cb_names, cb_precip$cb_names, cb_hum$cb_names,
         ADDITIONAL_COVARS, FE_TERMS)
fml <- as.formula(sprintf("%s ~ %s + offset(log(population))",
                          OUTCOME_VAR, paste(rhs, collapse = " + ")))
paraPen <- list(dl_mat = list(as.matrix(pl$penalty_S)))

t0 <- Sys.time()
model <- bam(fml, data = model_data, family = family_obj,
             method = "fREML", nthreads = NTHREADS,
             drop.unused.levels = TRUE, paraPen = paraPen)
log_msg(sprintf("  fit done in %.1f min",
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))


# ==============================================================================
# 5. LAG-RESPONSES (PM2.5 with Conley; humidity with Bayesian posterior)
# ==============================================================================

# PM2.5 lag-response -- Conley spatial-HAC vcov on the dl_mat block.
conley <- vcov_conley_bam(model = model, data = model_data,
                          cutoff = CONLEY_CUTOFF, dl_prefix = "dl_mat",
                          lat = "lat", lon = "lon", verbose = FALSE)
lag_curve_pm <- extract_lag_response_bam(
  model = model, lag_basis = pl$lag_basis, cb_names = NULL,
  dl_prefix = pl$dl_prefix, lag_positions = pl$lag_positions,
  scale_per = SCALE_PER, vcov_override = conley
)
cum_pm <- attr(lag_curve_pm, "cumulative")
avg_pm <- avg_from_cumulative(cum_pm, nrow(lag_curve_pm))

# Humidity lag-response -- adjustment term, default Bayesian posterior vcov (the
# Conley vcov is built for the PM2.5 block only), matching the climate-covariate
# treatment in extract_and_plot_climate_lag_response().
lag_curve_hum <- extract_lag_response_bam(
  model = model, lag_basis = cb_hum$lag_basis, cb_names = cb_hum$cb_names,
  dl_prefix = "dl_mat", lag_positions = cb_hum$lag_positions,
  scale_per = SCALE_PER_HUM, vcov_override = NULL
)
cum_hum <- attr(lag_curve_hum, "cumulative")

# Persist (PM2.5 curve in the SAME structure as the main analysis Stage B output).
attr(model, "train_start_date") <- ACTUAL_START_DATE
attr(model, "train_end_date")   <- ACTUAL_END_DATE
saveRDS(slim_bam_model(model), file.path(run_dirs$models_dir, "model_rh_addon.rds"))
saveRDS(lag_curve_pm,  file.path(run_dirs$results_dir, "lag_response_pm25_rh_addon.rds"))
saveRDS(lag_curve_hum, file.path(run_dirs$results_dir, "lag_response_rh.rds"))
write.csv(cor_tbl, file.path(run_dirs$results_dir, "rh_climate_collinearity.csv"), row.names = FALSE)

# One-row effect summary.
effect_tbl <- data.frame(
  spec            = "RH_addon",
  cumulative_pct  = cum_pm$pct_change,
  cumulative_lo   = cum_pm$pct_change_lower,
  cumulative_hi   = cum_pm$pct_change_upper,
  avg_monthly_pct = avg_pm$pct_change,
  avg_monthly_lo  = avg_pm$pct_change_lower,
  avg_monthly_hi  = avg_pm$pct_change_upper,
  n_obs           = nrow(model_data),
  n_municip       = dplyr::n_distinct(model_data$code_municip),
  n_cases         = N_TB_CASES,
  stringsAsFactors = FALSE
)
write.csv(effect_tbl, file.path(run_dirs$results_dir, "pm25_effect_rh_addon.csv"),
          row.names = FALSE)
saveRDS(effect_tbl, file.path(run_dirs$results_dir, "pm25_effect_rh_addon.rds"))

log_msg("\n============================================================")
log_msg("Relative-humidity-adjusted PM2.5 effect")
log_msg("============================================================")
log_msg(sprintf("PM2.5 cumulative (per %d days >%d): %+.3f%% [%+.3f, %+.3f]   (Conley 95%% CI)",
                SCALE_PER, THRESHOLD, cum_pm$pct_change,
                cum_pm$pct_change_lower, cum_pm$pct_change_upper))
log_msg(sprintf("PM2.5 avg monthly (per %d days >%d): %+.3f%% [%+.3f, %+.3f]",
                SCALE_PER, THRESHOLD, avg_pm$pct_change,
                avg_pm$pct_change_lower, avg_pm$pct_change_upper))
log_msg(sprintf("RH cumulative (per +%g pp): %+.3f%% [%+.3f, %+.3f]",
                SCALE_PER_HUM, cum_hum$pct_change,
                cum_hum$pct_change_lower, cum_hum$pct_change_upper))

append_run_readme_section(run_dirs$run_dir, "Relative-humidity-adjusted PM2.5 effect", c(
  sprintf("Analytic sample: %s obs, %d municipalities, %s TB cases",
          format(nrow(model_data), big.mark = ","),
          dplyr::n_distinct(model_data$code_municip),
          format(N_TB_CASES, big.mark = ",")),
  sprintf("PM2.5 cumulative (per %d days >%d, Conley 95%% CI): %+.3f%% [%+.3f, %+.3f]",
          SCALE_PER, THRESHOLD, cum_pm$pct_change,
          cum_pm$pct_change_lower, cum_pm$pct_change_upper),
  sprintf("PM2.5 avg monthly: %+.3f%% [%+.3f, %+.3f]",
          avg_pm$pct_change, avg_pm$pct_change_lower, avg_pm$pct_change_upper),
  "",
  "Compare lag_response_pm25_rh_addon.rds against the main analysis",
  "lag_response_stageB.rds with FigS_humidity_sensitivity.R."
))


# ==============================================================================
# 6. PLOTS
# ==============================================================================

log_msg("\nGenerating plots...")
y_pm <- sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER)

p_pm <- plot_lag_response_bam(
  lag_curve_pm, y_scale = "pct_change", color = COLOR_PRIMARY, ylab = y_pm,
  title = bquote("Lag-Response (RH adjusted):" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~ "exceedance" %->% "TB"),
  subtitle = sprintf("Cumulative: %+.2f%% [%+.2f%%, %+.2f%%]  (per %d days, Conley 95%% CI)",
                     cum_pm$pct_change, cum_pm$pct_change_lower, cum_pm$pct_change_upper, SCALE_PER))
ggsave(file.path(run_dirs$plots_dir, "lag_response_pm25_rh_addon.pdf"),
       p_pm, width = 8, height = 5, dpi = 300)

p_hum <- plot_lag_response_bam(
  lag_curve_hum, y_scale = "pct_change", color = "#0072B2",
  ylab = sprintf("%% change in TB incidence per +%g pp relative humidity", SCALE_PER_HUM),
  title = bquote("Lag-Response: relative humidity" %->% "TB"))
ggsave(file.path(run_dirs$plots_dir, "lag_response_rh.pdf"),
       p_hum, width = 8, height = 5, dpi = 300)


# ==============================================================================
# 7. FINAL LOG
# ==============================================================================

writeLines(log_lines, log_path)
log_msg(sprintf("\n✓ All outputs saved to: %s", run_dirs$run_dir))
cat("\n==============================================================\n")
cat("✓ RELATIVE HUMIDITY SENSITIVITY COMPLETE\n")
cat("==============================================================\n\n")
disarm_run_cleanup(.cleanup_state)
