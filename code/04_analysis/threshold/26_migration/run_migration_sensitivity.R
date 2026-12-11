# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Migration sensitivity for the penalized threshold DLM
# ------------------------------------------------------------------------------
# Description:
# Migration sensitivity of the headline penalized P-spline threshold DLM
# (PM2.5 > 25 exceedance -> TB), in response to Reviewer 3 (comment 3):
# immigrants from Venezuela / Bolivia may seek care in Brazil when already
# symptomatic, and mobile populations may not have been present during the
# exposure window. The model is the headline Stage B, unchanged; only the
# outcome or the sample changes, set by MIGRATION_SPEC (env var):
#
#   "no_immigrant_cases" : outcome = total_cases minus cases flagged as
#                          immigrant in SINAN (POP_IMIG == 1; field filled from
#                          ~2014, so the exclusion bites from 2014 on).
#                          Population offset unchanged.
#   "no_roraima"         : drop all Roraima municipalities (Venezuelan inflow;
#                          18.6% of 2015-2023 cases are immigrants).
#   "no_border_strip"    : drop the 590 IBGE border-strip municipalities
#                          (150 km from the land border; includes Roraima).
#   "no_twin_cities"     : drop the 33 IBGE twin cities (border crossings,
#                          e.g. Pacaraima, Corumba, Guajara-Mirim).
#
#   Model: outcome ~ PM2.5 exceedance (penalized P-spline over lag, k=8)
#                    + temp (ns df=3) + precip (ns df=3)
#                    + prop_geneXpert + pandemic phase
#                    + muni + state×year + state×month FE
#                    + offset(log(population)),  Poisson log-link
#
# Note: state×year FE absorb statewide annual shifts (e.g. Roraima as a whole)
# but not surges confined to single municipalities (Boa Vista, Pacaraima);
# these specs address the latter directly.
#
# This script does NOT refit the baseline -- compare the PM2.5 lag-response
# saved here to the EXISTING main-analysis output
# (run_spline_threshold_penalized.R Stage B: results/lag_response_stageB.rds).
# The PM2.5 lag-response is saved in the identical structure.
#
# Prereqs:
#   data/processed/panel_regression_data/brazil_tb_immigrant_cases_municip_monthly.rds
#   data/processed/panel_regression_data/brazil_municip_border_migration_flags.rds
#     <- 02_data_processing/create_panel_data/17_prepare_migration_sensitivity_panel.R
#
# Outputs: {PANEL_RESULTS}/spline_dlm_threshold_penalized_migration/{ts}_.../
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

MIGRATION_SPEC <- Sys.getenv("MIGRATION_SPEC", "no_immigrant_cases")
SPEC_LABELS <- c(
  no_immigrant_cases = "immigrant cases (SINAN POP_IMIG) excluded from the outcome",
  no_roraima         = "Roraima municipalities excluded",
  no_border_strip    = "IBGE border-strip municipalities excluded",
  no_twin_cities     = "IBGE twin cities (border crossings) excluded"
)
stopifnot(MIGRATION_SPEC %in% names(SPEC_LABELS))
SPEC_LABEL <- SPEC_LABELS[[MIGRATION_SPEC]]
OUTCOME_FIT <- if (MIGRATION_SPEC == "no_immigrant_cases") "cases_non_immigrant" else OUTCOME_VAR

# Wiring smoke-test knob: comma-separated state abbreviations restrict the panel
# to those states (e.g. "RR,AM,RO") to validate the pipeline cheaply before the
# national run. "" (default) = full national sample.
SUBSET_STATES <- Sys.getenv("MIGRATION_SUBSET_STATES", "")

RUN_SUFFIX <- sprintf("%s_exceed%d_k%d_lag%d_%d", MIGRATION_SPEC, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG)
RUN_DESCRIPTION <- sprintf(
  "Migration sensitivity (%s), penalized threshold DLM: %s > %d, k=%d, lags %d-%d, FE=%s",
  SPEC_LABEL, POLLUTANT_TYPE, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG, FE_LABEL
)

cat("==============================================================\n")
cat(sprintf("MIGRATION SENSITIVITY (%s): %s > %d EXCEEDANCE -> TB\n", MIGRATION_SPEC, POLLUTANT_TYPE, THRESHOLD))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_migration")
if (nzchar(SUBSET_STATES)) output_base <- file.path(output_base, "_smoke_tests")
run_dirs <- create_run_output_dir(
  base_dir       = output_base,
  run_label      = "migration",
  suffix         = RUN_SUFFIX,
  pandemic_phase = INCLUDE_PANDEMIC_PHASE,
  description    = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(run_dirs$log_dir, paste0("migration_sensitivity_run_", run_timestamp, ".txt"))
log_lines <- character()


# ==============================================================================
# 2. LOAD, CLEAN, APPLY THE MIGRATION SPEC
# ==============================================================================

imm_path   <- file.path(DATA_PROCESSED, "panel_regression_data",
                        "brazil_tb_immigrant_cases_municip_monthly.rds")
flags_path <- file.path(DATA_PROCESSED, "panel_regression_data",
                        "brazil_municip_border_migration_flags.rds")
for (p in c(imm_path, flags_path)) {
  if (!file.exists(p)) {
    stop("Migration sidecar not found: ", p,
         "\nRun 02_data_processing/create_panel_data/17_prepare_migration_sensitivity_panel.R first.")
  }
}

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

# Headline sample before the spec is applied (for the drop accounting below).
analysis_df$code_num <- as.numeric(as.character(analysis_df$code_municip))
base_rows   <- nrow(analysis_df)
base_munis  <- dplyr::n_distinct(analysis_df$code_num)
base_cases  <- sum(analysis_df[[OUTCOME_VAR]], na.rm = TRUE)

if (MIGRATION_SPEC == "no_immigrant_cases") {
  imm <- readRDS(imm_path) %>% rename(code_num = code_municip)
  analysis_df <- analysis_df %>%
    left_join(imm, by = c("code_num", "date_month")) %>%
    mutate(cases_immigrant     = coalesce(cases_immigrant, 0L),
           cases_non_immigrant = .data[[OUTCOME_VAR]] - cases_immigrant)
  stopifnot(nrow(analysis_df) == base_rows,
            all(analysis_df$cases_non_immigrant >= 0, na.rm = TRUE))
  n_imm <- sum(analysis_df$cases_immigrant)
  log_msg(sprintf("Immigrant cases removed from the outcome: %s of %s (%.2f%%)",
                  format(n_imm, big.mark = ","), format(base_cases, big.mark = ","),
                  100 * n_imm / base_cases))
  spec_lines <- sprintf("Immigrant cases removed from the outcome: %s of %s (%.2f%%); sample unchanged",
                        format(n_imm, big.mark = ","), format(base_cases, big.mark = ","),
                        100 * n_imm / base_cases)
} else {
  flags <- readRDS(flags_path)
  drop_col <- c(no_roraima = "roraima", no_border_strip = "in_border_strip",
                no_twin_cities = "twin_city")[[MIGRATION_SPEC]]
  drop_codes <- flags$code_municip[flags[[drop_col]]]
  dropped <- analysis_df$code_num %in% drop_codes
  spec_lines <- sprintf(
    "Dropped %d of %d municipalities, %s of %s rows, %s of %s TB cases (%.2f%%)",
    dplyr::n_distinct(analysis_df$code_num[dropped]), base_munis,
    format(sum(dropped), big.mark = ","), format(base_rows, big.mark = ","),
    format(sum(analysis_df[[OUTCOME_VAR]][dropped], na.rm = TRUE), big.mark = ","),
    format(base_cases, big.mark = ","),
    100 * sum(analysis_df[[OUTCOME_VAR]][dropped], na.rm = TRUE) / base_cases)
  log_msg(spec_lines)
  analysis_df <- analysis_df[!dropped, ]
}
analysis_df$code_num <- NULL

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
  select(all_of(unique(c(OUTCOME_FIT, OUTCOME_VAR, "population", "lat", "lon", "date_month",
                         "abbrev_state", FE_TERMS, ADDITIONAL_COVARS,
                         EXCEED_LAG_VARS, TEMP_LAG_VARS, PRECIP_LAG_VARS))))
invisible(gc())

write_run_readme(
  run_dir     = run_dirs$run_dir,
  script_name = "run_migration_sensitivity.R",
  description = RUN_DESCRIPTION,
  params = list(
    "PM25_SOURCE" = PM25_SOURCE, "THRESHOLD" = THRESHOLD,
    "MIN_LAG" = MIN_LAG, "MAX_LAG" = MAX_LAG, "LAG_K" = LAG_K,
    "SCALE_PER" = SCALE_PER,
    "TEMP_LAG_DF" = TEMP_LAG_DF, "PRECIP_LAG_DF" = PRECIP_LAG_DF,
    "CONLEY_CUTOFF" = CONLEY_CUTOFF,
    "ADDITIONAL_COVARS" = ADDITIONAL_COVARS, "FE" = FE_LABEL,
    "MIGRATION_SPEC" = MIGRATION_SPEC,
    "OUTCOME_VAR" = OUTCOME_FIT,
    "START_DATE" = as.character(ACTUAL_START_DATE),
    "END_DATE"   = as.character(ACTUAL_END_DATE)
  ),
  sections = list(
    "Model structure" = c(
      "Single fit: PM2.5 exceedance (penalized P-spline over lag)",
      "  + temperature (ns df=3) + precipitation (ns df=3)",
      "Fixed effects: muni + state×year + state×month",
      "Conley spatial-HAC SEs (cutoff = 300 km) on the PM2.5 block",
      sprintf("Migration spec: %s", SPEC_LABEL),
      "No baseline refit here -- compare the saved PM2.5 lag-response to the",
      "existing main-analysis output (Stage B: lag_response_stageB.rds)."
    ),
    "Sample change vs headline" = spec_lines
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

# --- Complete-case sample (headline cleaning) ---------------------------------
needed <- c(OUTCOME_FIT, "population", "lat", "lon",
            cb_temp$cb_names, cb_precip$cb_names, ADDITIONAL_COVARS)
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
N_TB_CASES <- sum(model_data[[OUTCOME_FIT]], na.rm = TRUE)
log_msg(sprintf("Municipalities: %d | TB cases covered: %s",
                dplyr::n_distinct(model_data$code_municip),
                format(N_TB_CASES, big.mark = ",")))


# ==============================================================================
# 4. FIT
# ==============================================================================

log_msg(sprintf("\nFitting migration sensitivity model (%s)...", MIGRATION_SPEC))
rhs <- c("0 + dl_mat", cb_temp$cb_names, cb_precip$cb_names,
         ADDITIONAL_COVARS, FE_TERMS)
fml <- as.formula(sprintf("%s ~ %s + offset(log(population))",
                          OUTCOME_FIT, paste(rhs, collapse = " + ")))
paraPen <- list(dl_mat = list(as.matrix(pl$penalty_S)))

t0 <- Sys.time()
model <- bam(fml, data = model_data, family = family_obj,
             method = "fREML", nthreads = NTHREADS,
             drop.unused.levels = TRUE, paraPen = paraPen)
log_msg(sprintf("  fit done in %.1f min",
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))


# ==============================================================================
# 5. PM2.5 LAG-RESPONSE (Conley)
# ==============================================================================

conley <- vcov_conley_bam(model = model, data = model_data,
                          cutoff = CONLEY_CUTOFF, dl_prefix = "dl_mat",
                          lat = "lat", lon = "lon", verbose = FALSE)
lag_curve_pm <- extract_lag_response_bam(
  model = model, lag_basis = pl$lag_basis, cb_names = NULL,
  dl_prefix = pl$dl_prefix, lag_positions = pl$lag_positions,
  scale_per = SCALE_PER, vcov_override = conley
)
cum_pm  <- attr(lag_curve_pm, "cumulative")
avg_pm  <- avg_from_cumulative(cum_pm, nrow(lag_curve_pm))
peak_lag <- lag_curve_pm$lag[which.max(lag_curve_pm$pct_change)]

# Persist (PM2.5 curve in the SAME structure as the main analysis Stage B output).
attr(model, "train_start_date") <- ACTUAL_START_DATE
attr(model, "train_end_date")   <- ACTUAL_END_DATE
saveRDS(slim_bam_model(model), file.path(run_dirs$models_dir, sprintf("model_%s.rds", MIGRATION_SPEC)))
saveRDS(lag_curve_pm, file.path(run_dirs$results_dir, sprintf("lag_response_pm25_%s.rds", MIGRATION_SPEC)))

# One-row effect summary.
effect_tbl <- data.frame(
  spec            = MIGRATION_SPEC,
  avg_monthly_pct = avg_pm$pct_change,
  avg_monthly_lo  = avg_pm$pct_change_lower,
  avg_monthly_hi  = avg_pm$pct_change_upper,
  peak_lag        = peak_lag,
  cumulative_pct  = cum_pm$pct_change,
  cumulative_lo   = cum_pm$pct_change_lower,
  cumulative_hi   = cum_pm$pct_change_upper,
  n_obs           = nrow(model_data),
  n_municip       = dplyr::n_distinct(model_data$code_municip),
  n_cases         = N_TB_CASES,
  stringsAsFactors = FALSE
)
write.csv(effect_tbl, file.path(run_dirs$results_dir, sprintf("pm25_effect_%s.csv", MIGRATION_SPEC)),
          row.names = FALSE)
saveRDS(effect_tbl, file.path(run_dirs$results_dir, sprintf("pm25_effect_%s.rds", MIGRATION_SPEC)))

log_msg("\n============================================================")
log_msg(sprintf("Migration sensitivity PM2.5 effect (%s)", MIGRATION_SPEC))
log_msg("============================================================")
log_msg(sprintf("PM2.5 avg monthly (per %d days >%d): %+.3f%% [%+.3f, %+.3f]   (Conley 95%% CI)",
                SCALE_PER, THRESHOLD, avg_pm$pct_change,
                avg_pm$pct_change_lower, avg_pm$pct_change_upper))
log_msg(sprintf("Peak lag (point estimate): %d months", peak_lag))
log_msg(sprintf("PM2.5 cumulative (per %d days >%d): %+.3f%% [%+.3f, %+.3f]",
                SCALE_PER, THRESHOLD, cum_pm$pct_change,
                cum_pm$pct_change_lower, cum_pm$pct_change_upper))

append_run_readme_section(run_dirs$run_dir, "Migration sensitivity PM2.5 effect", c(
  sprintf("Analytic sample: %s obs, %d municipalities, %s TB cases",
          format(nrow(model_data), big.mark = ","),
          dplyr::n_distinct(model_data$code_municip),
          format(N_TB_CASES, big.mark = ",")),
  sprintf("PM2.5 avg monthly (per %d days >%d, Conley 95%% CI): %+.3f%% [%+.3f, %+.3f]",
          SCALE_PER, THRESHOLD, avg_pm$pct_change,
          avg_pm$pct_change_lower, avg_pm$pct_change_upper),
  sprintf("Peak lag (point estimate): %d months", peak_lag),
  sprintf("PM2.5 cumulative: %+.3f%% [%+.3f, %+.3f]",
          cum_pm$pct_change, cum_pm$pct_change_lower, cum_pm$pct_change_upper),
  "",
  sprintf("Compare lag_response_pm25_%s.rds against the main analysis", MIGRATION_SPEC),
  "lag_response_stageB.rds."
))


# ==============================================================================
# 6. PLOT
# ==============================================================================

log_msg("\nGenerating plot...")
y_pm <- sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER)

p_pm <- plot_lag_response_bam(
  lag_curve_pm, y_scale = "pct_change", color = COLOR_PRIMARY, ylab = y_pm,
  title = bquote("Lag-Response (" * .(MIGRATION_SPEC) * "):" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~ "exceedance" %->% "TB"),
  subtitle = sprintf("Avg monthly: %+.2f%% [%+.2f%%, %+.2f%%], peak lag %d  (per %d days, Conley 95%% CI)",
                     avg_pm$pct_change, avg_pm$pct_change_lower, avg_pm$pct_change_upper,
                     peak_lag, SCALE_PER))
ggsave(file.path(run_dirs$plots_dir, sprintf("lag_response_pm25_%s.pdf", MIGRATION_SPEC)),
       p_pm, width = 8, height = 5, dpi = 300)


# ==============================================================================
# 7. FINAL LOG
# ==============================================================================

writeLines(log_lines, log_path)
log_msg(sprintf("\n✓ All outputs saved to: %s", run_dirs$run_dir))
cat("\n==============================================================\n")
cat("✓ MIGRATION SENSITIVITY COMPLETE\n")
cat("==============================================================\n\n")
disarm_run_cleanup(.cleanup_state)
