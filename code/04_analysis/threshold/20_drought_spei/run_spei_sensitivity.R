# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Drought (SPEI-12) sensitivity for the penalized threshold DLM
# ------------------------------------------------------------------------------
# Description:
# Drought-adjusted sensitivity of the headline penalized P-spline threshold DLM
# (PM2.5 > 25 exceedance -> TB). Fits a SINGLE model that mirrors the headline
# Stage B (PM2.5 + temperature + precipitation) and ADDS the SPEI-12 drought
# index as a 1-24 month natural-spline distributed-lag cross-basis (df=3) -- the
# same form temperature/precipitation already take.
#
#   Model: total_cases ~ PM2.5 exceedance (penalized P-spline over lag)
#                        + temp (ns df=3) + precip (ns df=3)
#                        + SPEI-12 (ns df=3)            <-- the drought adjustment
#                        + prop_geneXpert + pandemic phase
#                        + muni + state×year + state×month FE
#                        + offset(log(population)),  Poisson log-link
#
# This script does NOT refit the non-SPEI baseline -- compare the PM2.5
# lag-response saved here to your EXISTING main-analysis output
# (run_spline_threshold_penalized.R Stage B: results/lag_response_stageB.rds)
# in a separate step. The PM2.5 lag-response is saved in the identical structure.
#
# CAVEAT (written into the README): drought is partly UPSTREAM of the exposure
# (drought -> fire -> smoke PM2.5 -> TB). Adjusting for SPEI partly blocks the
# causal channel, so the SPEI-adjusted PM2.5 effect is a CONSERVATIVE LOWER
# BOUND, not the preferred estimate -- the same logic as the LULC/farming spec.
#
# Prereqs:
#   1. data/processed/SPEI/spei_municip_monthly.rds
#        <- 02_data_processing/climate_land_use/03_extract_muni_spei_drought.R
#   2. data/processed/panel_regression_data/brazil_spei_lags_municip_monthly.rds
#        <- 02_data_processing/create_panel_data/13_prepare_spei_sensitivity_panel.R
#
# Outputs: {PANEL_RESULTS}/spline_dlm_threshold_penalized_spei/{ts}_.../
#          README.txt, models/, results/, plots/, log/
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================

# PM2.5 source. Set to match the manuscript HEADLINE threshold run so this
# SPEI-adjusted model is comparable to it. Per settled decisions GFED4.1s
# ("GFED_fire") is the primary exposure; note that
# run_spline_threshold_penalized.R currently sets "wildfire" -- reconcile this
# single knob to whatever the main-analysis output you will compare against used.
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
TEMP_LAG_DF    <- 3          # unpenalized ns df for climate / SPEI cross-bases
PRECIP_LAG_DF  <- 3
SPEI_LAG_DF    <- 3
SCALE_PER_SPEI <- 1          # report SPEI effect per +1 SPEI unit (wetter)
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
SUBSET_STATES <- Sys.getenv("SPEI_SUBSET_STATES", "")

RUN_SUFFIX <- sprintf("spei12_addon_exceed%d_k%d_lag%d_%d", THRESHOLD, LAG_K, MIN_LAG, MAX_LAG)
RUN_DESCRIPTION <- sprintf(
  "SPEI-12 drought-adjusted penalized threshold DLM: %s > %d, k=%d, lags %d-%d, FE=%s",
  POLLUTANT_TYPE, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG, FE_LABEL
)

cat("==============================================================\n")
cat(sprintf("DROUGHT (SPEI-12) SENSITIVITY: %s > %d EXCEEDANCE -> TB\n", POLLUTANT_TYPE, THRESHOLD))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_spei")
run_dirs <- create_run_output_dir(
  base_dir       = output_base,
  run_label      = "spei12",
  suffix         = RUN_SUFFIX,
  pandemic_phase = INCLUDE_PANDEMIC_PHASE,
  description    = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(run_dirs$log_dir, paste0("spei12_sensitivity_run_", run_timestamp, ".txt"))
log_lines <- character()


# ==============================================================================
# 2. LOAD, CLEAN, JOIN SPEI-12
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

# Headline cleaning (identical settings to run_spline_threshold_penalized.R) so
# the analytic sample matches the main analysis as closely as the SPEI-complete
# requirement allows.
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

# --- Join SPEI-12 lags (keyed by code_municip + date_month) ---
spei_sidecar_path <- file.path(DATA_PROCESSED, "panel_regression_data",
                               "brazil_spei_lags_municip_monthly.rds")
if (!file.exists(spei_sidecar_path)) {
  stop("SPEI lag sidecar not found: ", spei_sidecar_path,
       "\nRun 02_data_processing/create_panel_data/13_prepare_spei_sensitivity_panel.R first.")
}
SPEI12_LAG_VARS <- sprintf("avg_spei12_mean_lag%dmo", 1:MAX_LAG)
spei_sidecar <- readRDS(spei_sidecar_path) %>%
  select(code_municip, date_month, all_of(SPEI12_LAG_VARS))

n_before_join <- nrow(analysis_df)
analysis_df <- analysis_df %>%
  left_join(spei_sidecar, by = c("code_municip", "date_month"))
stopifnot(nrow(analysis_df) == n_before_join)   # left join must not fan out
log_msg(sprintf("Joined SPEI-12 lags: +%d columns, rows unchanged (%s)",
                length(SPEI12_LAG_VARS), format(nrow(analysis_df), big.mark = ",")))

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

write_run_readme(
  run_dir     = run_dirs$run_dir,
  script_name = "run_spei_sensitivity.R",
  description = RUN_DESCRIPTION,
  params = list(
    "PM25_SOURCE" = PM25_SOURCE, "THRESHOLD" = THRESHOLD,
    "MIN_LAG" = MIN_LAG, "MAX_LAG" = MAX_LAG, "LAG_K" = LAG_K,
    "SCALE_PER" = SCALE_PER, "SCALE_PER_SPEI" = SCALE_PER_SPEI,
    "TEMP_LAG_DF" = TEMP_LAG_DF, "PRECIP_LAG_DF" = PRECIP_LAG_DF,
    "SPEI_LAG_DF" = SPEI_LAG_DF, "CONLEY_CUTOFF" = CONLEY_CUTOFF,
    "ADDITIONAL_COVARS" = ADDITIONAL_COVARS, "FE" = FE_LABEL,
    "OUTCOME_VAR" = OUTCOME_VAR,
    "START_DATE" = as.character(ACTUAL_START_DATE),
    "END_DATE"   = as.character(ACTUAL_END_DATE)
  ),
  sections = list(
    "Model structure" = c(
      "Single fit: PM2.5 exceedance (penalized P-spline over lag)",
      "  + temperature (ns df=3) + precipitation (ns df=3)",
      "  + SPEI-12 drought index (ns df=3, lags 1-24)   <-- the adjustment",
      "Fixed effects: muni + state×year + state×month",
      "Conley spatial-HAC SEs (cutoff = 300 km) on the PM2.5 block",
      "No baseline refit here -- compare the saved PM2.5 lag-response to the",
      "existing main-analysis output (Stage B: lag_response_stageB.rds)."
    ),
    "Interpretation caveat" = c(
      "Drought is partly UPSTREAM of the exposure (drought -> fire -> PM2.5 -> TB).",
      "Adjusting for SPEI partly blocks the causal channel, so the SPEI-adjusted",
      "PM2.5 effect is a CONSERVATIVE LOWER BOUND, not the preferred estimate",
      "(same logic as the LULC/farming spec). Reported as a confounding probe."
    )
  )
)
append_run_readme_section(run_dirs$run_dir, "Data extent (observed)",
                          summarize_data_extent(analysis_df))


# ==============================================================================
# 3. BUILD CROSS-BASIS BLOCKS
# ==============================================================================
# Only the PM2.5 block is penalized (paraPen); temp/precip/SPEI are unpenalized
# natural-spline cross-bases.

log_msg("\nBuilding cross-basis blocks (PM2.5 penalized + temp/precip/SPEI-12 ns)...")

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
cb_spei12 <- create_spline_crossbasis(
  data = cb_precip$data, lag_varnames = SPEI12_LAG_VARS,
  lag_df = SPEI_LAG_DF, lag_range = LAG_RANGE, prefix = "spei12_cb", verbose = FALSE
)
model_data <- cb_spei12$data

# --- Complete-case sample: headline cleaning + SPEI-12 completeness -----------
needed <- c(OUTCOME_VAR, "population", "lat", "lon",
            cb_temp$cb_names, cb_precip$cb_names, cb_spei12$cb_names,
            ADDITIONAL_COVARS)
ok <- stats::complete.cases(model_data[, needed]) &
      stats::complete.cases(model_data$dl_mat) &
      !is.na(model_data$population) & model_data$population > 0
n_full <- nrow(model_data)
model_data <- model_data[ok, ]
log_msg(sprintf(
  "Analytic sample: %s of %s rows (dropped %s / %.2f%%, mostly coastal SPEI NA)",
  format(nrow(model_data), big.mark = ","), format(n_full, big.mark = ","),
  format(n_full - nrow(model_data), big.mark = ","),
  100 * (n_full - nrow(model_data)) / n_full))
N_TB_CASES <- sum(model_data[[OUTCOME_VAR]], na.rm = TRUE)
log_msg(sprintf("Municipalities: %d | TB cases covered: %s",
                dplyr::n_distinct(model_data$code_municip),
                format(N_TB_CASES, big.mark = ",")))


# ==============================================================================
# 4. FIT THE SPEI-12 ADD-ON MODEL
# ==============================================================================

log_msg("\nFitting SPEI-12 add-on model...")
rhs <- c("0 + dl_mat", cb_temp$cb_names, cb_precip$cb_names, cb_spei12$cb_names,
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
# 5. LAG-RESPONSES (PM2.5 with Conley; SPEI-12 with Bayesian posterior)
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

# SPEI-12 lag-response -- adjustment term, default Bayesian posterior vcov (the
# Conley vcov is built for the PM2.5 block only), matching the climate-covariate
# treatment in extract_and_plot_climate_lag_response().
lag_curve_spei <- extract_lag_response_bam(
  model = model, lag_basis = cb_spei12$lag_basis, cb_names = cb_spei12$cb_names,
  dl_prefix = "dl_mat", lag_positions = cb_spei12$lag_positions,
  scale_per = SCALE_PER_SPEI, vcov_override = NULL
)
cum_spei <- attr(lag_curve_spei, "cumulative")

# Persist (PM2.5 curve in the SAME structure as the main analysis Stage B output,
# so a later comparison script can load both and overlay them).
attr(model, "train_start_date") <- ACTUAL_START_DATE
attr(model, "train_end_date")   <- ACTUAL_END_DATE
saveRDS(slim_bam_model(model), file.path(run_dirs$models_dir, "model_spei12_addon.rds"))
saveRDS(lag_curve_pm,   file.path(run_dirs$results_dir, "lag_response_pm25_spei12_addon.rds"))
saveRDS(lag_curve_spei, file.path(run_dirs$results_dir, "lag_response_spei12.rds"))

# One-row effect summary.
effect_tbl <- data.frame(
  spec            = "SPEI12_addon",
  cumulative_pct  = cum_pm$pct_change,
  cumulative_lo   = cum_pm$pct_change_lower,
  cumulative_hi   = cum_pm$pct_change_upper,
  avg_monthly_pct = avg_pm$pct_change,
  avg_monthly_lo  = avg_pm$pct_change_lower,
  avg_monthly_hi  = avg_pm$pct_change_upper,
  n_obs           = nrow(model_data),
  n_municip       = dplyr::n_distinct(model_data$code_municip),
  stringsAsFactors = FALSE
)
write.csv(effect_tbl, file.path(run_dirs$results_dir, "pm25_effect_spei12_addon.csv"),
          row.names = FALSE)
saveRDS(effect_tbl, file.path(run_dirs$results_dir, "pm25_effect_spei12_addon.rds"))

log_msg("\n============================================================")
log_msg("SPEI-12 drought-adjusted PM2.5 effect")
log_msg("============================================================")
log_msg(sprintf("PM2.5 cumulative (per %d days >%d): %+.3f%% [%+.3f, %+.3f]   (Conley 95%% CI)",
                SCALE_PER, THRESHOLD, cum_pm$pct_change,
                cum_pm$pct_change_lower, cum_pm$pct_change_upper))
log_msg(sprintf("PM2.5 avg monthly (per %d days >%d): %+.3f%% [%+.3f, %+.3f]",
                SCALE_PER, THRESHOLD, avg_pm$pct_change,
                avg_pm$pct_change_lower, avg_pm$pct_change_upper))
log_msg(sprintf("SPEI-12 cumulative (per +%g SPEI, wetter): %+.3f%% [%+.3f, %+.3f]",
                SCALE_PER_SPEI, cum_spei$pct_change,
                cum_spei$pct_change_lower, cum_spei$pct_change_upper))
log_msg("Compare the PM2.5 lag-response to the main-analysis Stage B output separately.")

append_run_readme_section(run_dirs$run_dir, "SPEI-12 drought-adjusted PM2.5 effect", c(
  sprintf("Analytic sample: %s obs, %d municipalities",
          format(nrow(model_data), big.mark = ","),
          dplyr::n_distinct(model_data$code_municip)),
  sprintf("PM2.5 cumulative (per %d days >%d, Conley 95%% CI): %+.3f%% [%+.3f, %+.3f]",
          SCALE_PER, THRESHOLD, cum_pm$pct_change,
          cum_pm$pct_change_lower, cum_pm$pct_change_upper),
  sprintf("PM2.5 avg monthly: %+.3f%% [%+.3f, %+.3f]",
          avg_pm$pct_change, avg_pm$pct_change_lower, avg_pm$pct_change_upper),
  "",
  "Compare lag_response_pm25_spei12_addon.rds against the main analysis",
  "lag_response_stageB.rds (same structure) in a separate comparison step."
))


# ==============================================================================
# 6. PLOTS
# ==============================================================================

log_msg("\nGenerating plots...")
y_pm <- sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER)

p_pm <- plot_lag_response_bam(
  lag_curve_pm, y_scale = "pct_change", color = COLOR_PRIMARY, ylab = y_pm,
  title = bquote("Lag-Response (SPEI-12 adjusted):" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~ "exceedance" %->% "TB"),
  subtitle = sprintf("Cumulative: %+.2f%% [%+.2f%%, %+.2f%%]  (per %d days, Conley 95%% CI)",
                     cum_pm$pct_change, cum_pm$pct_change_lower, cum_pm$pct_change_upper, SCALE_PER))
ggsave(file.path(run_dirs$plots_dir, "lag_response_pm25_spei12_addon.pdf"),
       p_pm, width = 8, height = 5, dpi = 300)

p_spei <- plot_lag_response_bam(
  lag_curve_spei, y_scale = "pct_change", color = "#0072B2",
  ylab = sprintf("%% change in TB incidence per +%g SPEI (wetter)", SCALE_PER_SPEI),
  title = bquote("Lag-Response: SPEI-12 (drought)" %->% "TB"))
ggsave(file.path(run_dirs$plots_dir, "lag_response_spei12.pdf"),
       p_spei, width = 8, height = 5, dpi = 300)


# ==============================================================================
# 7. FINAL LOG
# ==============================================================================

writeLines(log_lines, log_path)
log_msg(sprintf("\n✓ All outputs saved to: %s", run_dirs$run_dir))
cat("\n==============================================================\n")
cat("✓ DROUGHT (SPEI-12) SENSITIVITY COMPLETE\n")
cat("==============================================================\n\n")
disarm_run_cleanup(.cleanup_state)
