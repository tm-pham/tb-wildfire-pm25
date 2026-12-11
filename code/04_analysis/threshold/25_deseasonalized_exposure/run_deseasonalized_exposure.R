# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: De-seasonalised exposure test for the penalized threshold DLM
# ------------------------------------------------------------------------------
# Description:
# Tests whether the ~12-month peak of the PM2.5 -> TB lag-response reflects
# residual co-seasonality (smoke and TB notifications sharing a municipality-
# specific seasonal pattern that state x month FE do not absorb) rather than a
# lagged effect. Lag 12 is the same calendar month one year earlier, so any
# such shared seasonality loads there.
#
# The exposure is replaced by its municipality-specific seasonal ANOMALY:
#   a_it = x_it - mean_{years}(x_i, calendar month of t)
# where x_it = days per month with GFED4.1s fire PM2.5 > 25 ug/m3 and the mean
# is taken over Jan 2003 - Dec 2023 for that municipality and calendar month.
# Each lag column x_{i,t-k} becomes a_{i,t-k} (the mean subtracted is the one
# for the calendar month of t-k). Every other part of the model is the
# headline Stage B, unchanged:
#
#   Model: total_cases ~ PM2.5 exceedance ANOMALY (penalized P-spline over lag)
#                        + temp (ns df=3) + precip (ns df=3)
#                        + prop_geneXpert + pandemic phase
#                        + muni + state×year + state×month FE
#                        + offset(log(population)),  Poisson log-link
#
# Reading: municipality-specific seasonality is removed from the exposure by
# construction. A lag-response that still peaks near 12 months argues against
# residual co-seasonality; a peak that collapses or flattens supports it.
# Compare with the headline run of the same k (lag_response_stageB.rds).
#
# Outputs: {PANEL_RESULTS}/spline_dlm_threshold_penalized_deseasonalized/{ts}_.../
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
LAG_K          <- 8          # PM2.5 penalized P-spline basis dim (matches k=8 headline)
LAG_RANGE      <- c(MIN_LAG, MAX_LAG)
SCALE_PER      <- 14         # report PM2.5 effect per +14 high-exposure days
TEMP_LAG_DF    <- 3          # unpenalized ns df for climate cross-bases
PRECIP_LAG_DF  <- 3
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
SUBSET_STATES <- Sys.getenv("DESEAS_SUBSET_STATES", "")

RUN_SUFFIX <- sprintf("deseas_exceed%d_k%d_lag%d_%d", THRESHOLD, LAG_K, MIN_LAG, MAX_LAG)
RUN_DESCRIPTION <- sprintf(
  "De-seasonalised-exposure penalized threshold DLM: %s > %d anomaly, k=%d, lags %d-%d, FE=%s",
  POLLUTANT_TYPE, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG, FE_LABEL
)

cat("==============================================================\n")
cat(sprintf("DE-SEASONALISED EXPOSURE TEST: %s > %d EXCEEDANCE ANOMALY -> TB\n", POLLUTANT_TYPE, THRESHOLD))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_deseasonalized")
if (nzchar(SUBSET_STATES)) output_base <- file.path(output_base, "_smoke_tests")
run_dirs <- create_run_output_dir(
  base_dir       = output_base,
  run_label      = "deseasonalized",
  suffix         = RUN_SUFFIX,
  pandemic_phase = INCLUDE_PANDEMIC_PHASE,
  description    = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(run_dirs$log_dir, paste0("deseasonalized_run_", run_timestamp, ".txt"))
log_lines <- character()


# ==============================================================================
# 2. LOAD, CLEAN, BUILD DE-SEASONALISED EXPOSURE LAGS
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

# --- Municipality x calendar-month means of the monthly exceedance count ------
# Computed over all observed months (Jan 2003 - Dec 2023) before cleaning, so
# each lag column can be centred on the mean for its own calendar month.
EXCEED_VAR <- paste0("days_above_", THRESHOLD)
stopifnot(EXCEED_VAR %in% names(analysis_data))
analysis_data$cal_month <- as.integer(format(analysis_data$date_month, "%m"))
seas_mean <- analysis_data %>%
  group_by(code_municip, cal_month) %>%
  summarise(seas_mean = mean(.data[[EXCEED_VAR]], na.rm = TRUE), .groups = "drop")

# Sanity check: the panel's lag-1 column is the previous month's count.
chk <- analysis_data %>%
  arrange(code_municip, date_month) %>%
  group_by(code_municip) %>%
  mutate(prev = dplyr::lag(.data[[EXCEED_VAR]], 1)) %>%
  ungroup() %>%
  filter(!is.na(prev), !is.na(.data[[paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag1mo")]]))
stopifnot(isTRUE(all.equal(chk$prev, chk[[paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag1mo")]])))
log_msg(sprintf("Lag-1 check passed: dist_lag1mo == previous month's %s (%s rows)",
                EXCEED_VAR, format(nrow(chk), big.mark = ",")))
rm(chk)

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

# --- Replace each exposure lag column by its seasonal anomaly -----------------
# Column k holds x_{i,t-k}; subtract the municipality's mean for the calendar
# month of t-k. Raw columns are kept under a _raw suffix for the variance check.
RAW_EXCEED_LAG_VARS <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo")
stopifnot(all(RAW_EXCEED_LAG_VARS %in% names(analysis_df)))
analysis_df$cal_month <- as.integer(format(analysis_df$date_month, "%m"))
key <- paste(analysis_df$code_municip, sep = "_")
seas_lookup <- setNames(seas_mean$seas_mean, paste(seas_mean$code_municip, seas_mean$cal_month, sep = "_"))
ANOM_EXCEED_LAG_VARS <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_anom_lag", 1:MAX_LAG, "mo")
for (k in seq_len(MAX_LAG)) {
  lag_month <- ((analysis_df$cal_month - k - 1) %% 12) + 1
  m <- unname(seas_lookup[paste(key, lag_month, sep = "_")])
  analysis_df[[ANOM_EXCEED_LAG_VARS[k]]] <- analysis_df[[RAW_EXCEED_LAG_VARS[k]]] - m
}
raw_sd  <- sd(unlist(analysis_df[, RAW_EXCEED_LAG_VARS]),  na.rm = TRUE)
anom_sd <- sd(unlist(analysis_df[, ANOM_EXCEED_LAG_VARS]), na.rm = TRUE)
log_msg(sprintf("Exposure SD across lag columns: raw %.3f, anomaly %.3f (%.0f%% of raw variance retained)",
                raw_sd, anom_sd, 100 * anom_sd^2 / raw_sd^2))
log_msg(sprintf("Corr(raw lag12, anomaly lag12) = %.3f",
                cor(analysis_df[[RAW_EXCEED_LAG_VARS[12]]], analysis_df[[ANOM_EXCEED_LAG_VARS[12]]],
                    use = "complete.obs")))

ACTUAL_START_DATE <- as.Date(min(analysis_df$date_month))
ACTUAL_END_DATE   <- as.Date(max(analysis_df$date_month))

# Factors for FEs + pandemic phase (same as headline).
analysis_df <- prepare_bam_factors(analysis_df)
if (INCLUDE_PANDEMIC_PHASE) analysis_df <- add_pandemic_phase(analysis_df)

# Derived PM2.5 / climate distributed-lag columns (same as headline Stage B).
EXCEED_LAG_VARS <- ANOM_EXCEED_LAG_VARS   # the de-seasonalised exposure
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
                  EXCEED_LAG_VARS, TEMP_LAG_VARS, PRECIP_LAG_VARS)))
invisible(gc())

write_run_readme(
  run_dir     = run_dirs$run_dir,
  script_name = "run_deseasonalized_exposure.R",
  description = RUN_DESCRIPTION,
  params = list(
    "PM25_SOURCE" = PM25_SOURCE, "THRESHOLD" = THRESHOLD,
    "MIN_LAG" = MIN_LAG, "MAX_LAG" = MAX_LAG, "LAG_K" = LAG_K,
    "SCALE_PER" = SCALE_PER, "EXPOSURE" = "seasonal anomaly of days > threshold",
    "TEMP_LAG_DF" = TEMP_LAG_DF, "PRECIP_LAG_DF" = PRECIP_LAG_DF,
    "CONLEY_CUTOFF" = CONLEY_CUTOFF,
    "ADDITIONAL_COVARS" = ADDITIONAL_COVARS, "FE" = FE_LABEL,
    "OUTCOME_VAR" = OUTCOME_VAR,
    "START_DATE" = as.character(ACTUAL_START_DATE),
    "END_DATE"   = as.character(ACTUAL_END_DATE)
  ),
  sections = list(
    "Model structure" = c(
      "Single fit: PM2.5 exceedance ANOMALY (penalized P-spline over lag)",
      "  exposure = days > threshold minus the municipality's mean for that calendar month",
      "  + temperature (ns df=3) + precipitation (ns df=3)",
      "Fixed effects: muni + state×year + state×month",
      "Conley spatial-HAC SEs (cutoff = 300 km) on the PM2.5 block",
      "Compare with the headline run of the same k (Stage B: lag_response_stageB.rds)."
    )
  )
)
append_run_readme_section(run_dirs$run_dir, "Data extent (observed)",
                          summarize_data_extent(analysis_df))



# ==============================================================================
# 3. BUILD CROSS-BASIS BLOCKS
# ==============================================================================
# Only the PM2.5 block is penalized (paraPen); temp/precip are unpenalized
# natural-spline cross-bases.

log_msg("\nBuilding cross-basis blocks (PM2.5 anomaly penalized + temp/precip ns)...")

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
model_data <- cb_precip$data
rm(analysis_df); pl$data <- cb_temp$data <- cb_precip$data <- NULL
invisible(gc())

# --- Complete-case sample (as headline) ------------------------------------
needed <- c(OUTCOME_VAR, "population", "lat", "lon",
            cb_temp$cb_names, cb_precip$cb_names,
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
# 4. FIT THE DE-SEASONALISED EXPOSURE MODEL
# ==============================================================================

log_msg("\nFitting de-seasonalised exposure model...")
rhs <- c("0 + dl_mat", cb_temp$cb_names, cb_precip$cb_names,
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
# 5. LAG-RESPONSE (PM2.5 anomaly with Conley)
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

# Persist (PM2.5 curve in the SAME structure as the main analysis Stage B output).
attr(model, "train_start_date") <- ACTUAL_START_DATE
attr(model, "train_end_date")   <- ACTUAL_END_DATE
saveRDS(slim_bam_model(model), file.path(run_dirs$models_dir, "model_deseasonalized.rds"))
saveRDS(lag_curve_pm,  file.path(run_dirs$results_dir, "lag_response_pm25_deseasonalized.rds"))

# One-row effect summary.
effect_tbl <- data.frame(
  spec            = "deseasonalized",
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
write.csv(effect_tbl, file.path(run_dirs$results_dir, "pm25_effect_deseasonalized.csv"),
          row.names = FALSE)
saveRDS(effect_tbl, file.path(run_dirs$results_dir, "pm25_effect_deseasonalized.rds"))

log_msg("\n============================================================")
log_msg("De-seasonalised PM2.5 exposure effect")
log_msg("============================================================")
log_msg(sprintf("PM2.5 cumulative (per %d days >%d): %+.3f%% [%+.3f, %+.3f]   (Conley 95%% CI)",
                SCALE_PER, THRESHOLD, cum_pm$pct_change,
                cum_pm$pct_change_lower, cum_pm$pct_change_upper))
log_msg(sprintf("PM2.5 avg monthly (per %d days >%d): %+.3f%% [%+.3f, %+.3f]",
                SCALE_PER, THRESHOLD, avg_pm$pct_change,
                avg_pm$pct_change_lower, avg_pm$pct_change_upper))
log_msg(sprintf("Peak lag of point estimate: %d months", lag_curve_pm$lag[which.max(lag_curve_pm$pct_change)]))

append_run_readme_section(run_dirs$run_dir, "De-seasonalised PM2.5 exposure effect", c(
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
  "Compare lag_response_pm25_deseasonalized.rds with the headline run of the",
  "same k (lag_response_stageB.rds)."
))


# ==============================================================================
# 6. PLOTS
# ==============================================================================

log_msg("\nGenerating plots...")
y_pm <- sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER)

p_pm <- plot_lag_response_bam(
  lag_curve_pm, y_scale = "pct_change", color = COLOR_PRIMARY, ylab = y_pm,
  title = bquote("Lag-Response (de-seasonalised exposure):" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~ "exceedance" %->% "TB"),
  subtitle = sprintf("Cumulative: %+.2f%% [%+.2f%%, %+.2f%%]  (per %d days, Conley 95%% CI)",
                     cum_pm$pct_change, cum_pm$pct_change_lower, cum_pm$pct_change_upper, SCALE_PER))
ggsave(file.path(run_dirs$plots_dir, "lag_response_pm25_deseasonalized.pdf"),
       p_pm, width = 8, height = 5, dpi = 300)




# ==============================================================================
# 7. FINAL LOG
# ==============================================================================

writeLines(log_lines, log_path)
log_msg(sprintf("\n✓ All outputs saved to: %s", run_dirs$run_dir))
cat("\n==============================================================\n")
cat("✓ DE-SEASONALISED EXPOSURE TEST COMPLETE\n")
cat("==============================================================\n\n")
disarm_run_cleanup(.cleanup_state)
