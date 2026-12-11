# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Malnutrition hospitalizations as outcome of the penalized threshold DLM
# ------------------------------------------------------------------------------
# Description:
# Tests the fire -> livelihood / food-system -> nutrition pathway raised by
# Reviewer 3 (comment 1). Fits the headline Stage B model (PM2.5 exceedance
# penalized P-spline over lags 1-24 + temperature + precipitation, identical
# FE / offset / covariates / Conley SEs) with the OUTCOME replaced by
# SIH-RD hospitalizations for protein-energy malnutrition (ICD-10 E40-E46).
#
#   Model: malnutrition_cases ~ PM2.5 exceedance (penalized P-spline over lag)
#                               + temp (ns df=3) + precip (ns df=3)
#                               + prop_geneXpert + pandemic phase
#                               + muni + state×year + state×month FE
#                               + offset(log(population)),  Poisson log-link
#
# Sample: the TB analytic sample (clean_panel_data() on the TB panel, headline
# settings), so both outcomes are modelled on the same municipality-months.
# Malnutrition counts are joined at load time; muni-months with no E40-E46
# admission are true zeros (the SIH-RD pull covers all admissions 2003-2023).
#
# MALNUT_OUTCOME (env var, default "principal"):
#   "principal" = principal diagnosis E40-E46 (primary)
#   "adult"     = principal diagnosis E40-E46, age >= 15 years
#   "anydx"     = E40-E46 as principal or secondary diagnosis (coding break ~2015)
#
# Reading: a PM2.5 lag-response for malnutrition resembling the TB one would
# suggest that the fire -> nutrition pathway could contribute to the TB signal;
# a null response argues against it. Malnutrition admissions are rare and
# capture only severe cases, so a null is weak evidence on its own.
#
# Prereqs:
#   data/processed/SIH_RD/malnutrition_municip_monthly.rds
#     <- 02_data_processing/02_fetch_malnutrition_SIH.R
#
# Outputs: {PANEL_RESULTS}/spline_dlm_threshold_penalized_malnutrition/{ts}_.../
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
TEMP_LAG_DF    <- 3          # unpenalized ns df for climate cross-bases
PRECIP_LAG_DF  <- 3
MALNUT_OUTCOME <- Sys.getenv("MALNUT_OUTCOME", "principal")
stopifnot(MALNUT_OUTCOME %in% c("principal", "adult", "anydx"))
# init.R sources config.R, which sets OUTCOME_VAR <- "total_cases" (TB). The TB
# column still drives the sample cleaning; the model outcome is overridden.
TB_OUTCOME_VAR <- OUTCOME_VAR
OUTCOME_VAR    <- c(principal = "malnutrition_cases",
                    adult     = "malnutrition_cases_adult",
                    anydx     = "malnutrition_cases_anydx")[[MALNUT_OUTCOME]]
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
SUBSET_STATES <- Sys.getenv("MALNUT_SUBSET_STATES", "")

RUN_SUFFIX <- sprintf("malnut_%s_exceed%d_k%d_lag%d_%d", MALNUT_OUTCOME, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG)
RUN_DESCRIPTION <- sprintf(
  "Malnutrition-outcome (%s) penalized threshold DLM: %s > %d, k=%d, lags %d-%d, FE=%s",
  OUTCOME_VAR, POLLUTANT_TYPE, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG, FE_LABEL
)

cat("==============================================================\n")
cat(sprintf("MALNUTRITION OUTCOME (%s): %s > %d EXCEEDANCE -> E40-E46 ADMISSIONS\n", MALNUT_OUTCOME, POLLUTANT_TYPE, THRESHOLD))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_malnutrition")
if (nzchar(SUBSET_STATES)) output_base <- file.path(output_base, "_smoke_tests")
run_dirs <- create_run_output_dir(
  base_dir       = output_base,
  run_label      = "malnutrition",
  suffix         = RUN_SUFFIX,
  pandemic_phase = INCLUDE_PANDEMIC_PHASE,
  description    = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(run_dirs$log_dir, paste0("malnutrition_outcome_run_", run_timestamp, ".txt"))
log_lines <- character()


# ==============================================================================
# 2. LOAD, CLEAN, JOIN MALNUTRITION COUNTS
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

# Headline cleaning on the TB outcome (identical settings to
# run_spline_threshold_penalized.R), so the sample is the TB analytic sample.
log_msg("Applying clean_panel_data() — full sample restrictions (headline settings).")
cleaned_result <- clean_panel_data(
  data = analysis_data,
  min_population = 1000,
  max_zero_frac = 1.0,
  min_pm25_coverage = 0.5,
  max_lag = 24,
  require_full_panel = TRUE,
  analysis_start_year = 2003,
  outcome_var = TB_OUTCOME_VAR
)
analysis_df <- cleaned_result$data
rm(analysis_data, cleaned_result); invisible(gc())

# --- Join malnutrition counts (keyed by code_municip + date_month) ---
malnut_path <- file.path(DATA_PROCESSED, "SIH_RD", "malnutrition_municip_monthly.rds")
if (!file.exists(malnut_path)) {
  stop("Malnutrition monthly series not found: ", malnut_path,
       "\nRun 02_data_processing/02_fetch_malnutrition_SIH.R first.")
}
malnut <- readRDS(malnut_path) %>%
  as.data.frame() %>%
  mutate(code_municip = as.numeric(code_municip), date_month = as.Date(date_month)) %>%
  select(code_municip, date_month, malnutrition_cases,
         malnutrition_cases_adult, malnutrition_cases_anydx)

n_before_join <- nrow(analysis_df)
analysis_df <- analysis_df %>%
  mutate(code_municip = as.numeric(as.character(code_municip))) %>%
  left_join(malnut, by = c("code_municip", "date_month")) %>%
  mutate(across(starts_with("malnutrition_cases"), ~ tidyr::replace_na(as.integer(.x), 0L)))
stopifnot(nrow(analysis_df) == n_before_join)   # left join must not fan out
log_msg(sprintf("Joined malnutrition counts: %s %s admissions on %s rows (%.1f%% of muni-months non-zero)",
                format(sum(analysis_df[[OUTCOME_VAR]]), big.mark = ","), OUTCOME_VAR,
                format(nrow(analysis_df), big.mark = ","),
                100 * mean(analysis_df[[OUTCOME_VAR]] > 0)))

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
                  EXCEED_LAG_VARS, TEMP_LAG_VARS, PRECIP_LAG_VARS)))
invisible(gc())

write_run_readme(
  run_dir     = run_dirs$run_dir,
  script_name = "run_malnutrition_outcome.R",
  description = RUN_DESCRIPTION,
  params = list(
    "PM25_SOURCE" = PM25_SOURCE, "THRESHOLD" = THRESHOLD,
    "MIN_LAG" = MIN_LAG, "MAX_LAG" = MAX_LAG, "LAG_K" = LAG_K,
    "SCALE_PER" = SCALE_PER, "MALNUT_OUTCOME" = MALNUT_OUTCOME,
    "TEMP_LAG_DF" = TEMP_LAG_DF, "PRECIP_LAG_DF" = PRECIP_LAG_DF,
    "CONLEY_CUTOFF" = CONLEY_CUTOFF,
    "ADDITIONAL_COVARS" = ADDITIONAL_COVARS, "FE" = FE_LABEL,
    "OUTCOME_VAR" = OUTCOME_VAR,
    "START_DATE" = as.character(ACTUAL_START_DATE),
    "END_DATE"   = as.character(ACTUAL_END_DATE)
  ),
  sections = list(
    "Model structure" = c(
      paste0("Outcome: ", OUTCOME_VAR, " (SIH-RD admissions, ICD-10 E40-E46)"),
      "Single fit: PM2.5 exceedance (penalized P-spline over lag)",
      "  + temperature (ns df=3) + precipitation (ns df=3)",
      "Sample: TB analytic sample (clean_panel_data on total_cases, headline settings)",
      "Fixed effects: muni + state×year + state×month",
      "Conley spatial-HAC SEs (cutoff = 300 km) on the PM2.5 block",
      "Compare the saved PM2.5 lag-response with the TB main-analysis output",
      "(Stage B: lag_response_stageB.rds)."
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

log_msg("\nBuilding cross-basis blocks (PM2.5 penalized + temp/precip ns)...")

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
N_OUTCOME_CASES <- sum(model_data[[OUTCOME_VAR]], na.rm = TRUE)
log_msg(sprintf("Municipalities: %d | malnutrition admissions covered: %s",
                dplyr::n_distinct(model_data$code_municip),
                format(N_OUTCOME_CASES, big.mark = ",")))


# ==============================================================================
# 4. FIT THE MALNUTRITION-OUTCOME MODEL
# ==============================================================================

log_msg("\nFitting malnutrition-outcome model...")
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
# 5. LAG-RESPONSE (PM2.5 with Conley)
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

# Persist (PM2.5 curve in the SAME structure as the TB main-analysis Stage B output).
attr(model, "train_start_date") <- ACTUAL_START_DATE
attr(model, "train_end_date")   <- ACTUAL_END_DATE
saveRDS(slim_bam_model(model), file.path(run_dirs$models_dir, sprintf("model_malnut_%s.rds", MALNUT_OUTCOME)))
saveRDS(lag_curve_pm,  file.path(run_dirs$results_dir, "lag_response_pm25_malnutrition.rds"))

# One-row effect summary.
effect_tbl <- data.frame(
  spec            = paste0("malnutrition_", MALNUT_OUTCOME),
  cumulative_pct  = cum_pm$pct_change,
  cumulative_lo   = cum_pm$pct_change_lower,
  cumulative_hi   = cum_pm$pct_change_upper,
  avg_monthly_pct = avg_pm$pct_change,
  avg_monthly_lo  = avg_pm$pct_change_lower,
  avg_monthly_hi  = avg_pm$pct_change_upper,
  n_obs           = nrow(model_data),
  n_municip       = dplyr::n_distinct(model_data$code_municip),
  n_cases         = N_OUTCOME_CASES,
  stringsAsFactors = FALSE
)
write.csv(effect_tbl, file.path(run_dirs$results_dir, "pm25_effect_malnutrition.csv"),
          row.names = FALSE)
saveRDS(effect_tbl, file.path(run_dirs$results_dir, "pm25_effect_malnutrition.rds"))

log_msg("\n============================================================")
log_msg("PM2.5 effect on malnutrition admissions")
log_msg("============================================================")
log_msg(sprintf("PM2.5 cumulative (per %d days >%d): %+.3f%% [%+.3f, %+.3f]   (Conley 95%% CI)",
                SCALE_PER, THRESHOLD, cum_pm$pct_change,
                cum_pm$pct_change_lower, cum_pm$pct_change_upper))
log_msg(sprintf("PM2.5 avg monthly (per %d days >%d): %+.3f%% [%+.3f, %+.3f]",
                SCALE_PER, THRESHOLD, avg_pm$pct_change,
                avg_pm$pct_change_lower, avg_pm$pct_change_upper))

append_run_readme_section(run_dirs$run_dir, "PM2.5 effect on malnutrition admissions", c(
  sprintf("Analytic sample: %s obs, %d municipalities, %s malnutrition admissions",
          format(nrow(model_data), big.mark = ","),
          dplyr::n_distinct(model_data$code_municip),
          format(N_OUTCOME_CASES, big.mark = ",")),
  sprintf("PM2.5 cumulative (per %d days >%d, Conley 95%% CI): %+.3f%% [%+.3f, %+.3f]",
          SCALE_PER, THRESHOLD, cum_pm$pct_change,
          cum_pm$pct_change_lower, cum_pm$pct_change_upper),
  sprintf("PM2.5 avg monthly: %+.3f%% [%+.3f, %+.3f]",
          avg_pm$pct_change, avg_pm$pct_change_lower, avg_pm$pct_change_upper),
  "",
  "Compare lag_response_pm25_malnutrition.rds with the TB main analysis",
  "lag_response_stageB.rds."
))


# ==============================================================================
# 6. PLOTS
# ==============================================================================

log_msg("\nGenerating plots...")
y_pm <- sprintf("%% change in malnutrition admission rate\nper %d additional high-exposure days", SCALE_PER)

p_pm <- plot_lag_response_bam(
  lag_curve_pm, y_scale = "pct_change", color = COLOR_PRIMARY, ylab = y_pm,
  title = bquote("Lag-Response:" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~ "exceedance" %->% "malnutrition admissions"),
  subtitle = sprintf("Cumulative: %+.2f%% [%+.2f%%, %+.2f%%]  (per %d days, Conley 95%% CI)",
                     cum_pm$pct_change, cum_pm$pct_change_lower, cum_pm$pct_change_upper, SCALE_PER))
ggsave(file.path(run_dirs$plots_dir, "lag_response_pm25_malnutrition.pdf"),
       p_pm, width = 8, height = 5, dpi = 300)




# ==============================================================================
# 7. FINAL LOG
# ==============================================================================

writeLines(log_lines, log_path)
log_msg(sprintf("\n✓ All outputs saved to: %s", run_dirs$run_dir))
cat("\n==============================================================\n")
cat("✓ MALNUTRITION OUTCOME RUN COMPLETE\n")
cat("==============================================================\n\n")
disarm_run_cleanup(.cleanup_state)
