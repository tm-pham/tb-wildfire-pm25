# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Local fire activity (fire vs smoke) sensitivity for the penalized threshold DLM
# ------------------------------------------------------------------------------
# Description:
# Separates the effect of wildfire smoke from the non-smoke consequences of
# local fire (loss of livelihoods, crops and food supply, displacement). Fits
# the main Stage B model (PM2.5 + temperature + precipitation) and adds local
# fire activity in the municipality itself (Global Fire Atlas burned area) as a
# 1-24 month natural-spline distributed-lag cross-basis (df=3), the same form
# used for temperature and precipitation.
#
#   Model: total_cases ~ PM2.5 exceedance (penalized P-spline over lag)
#                        + temp (ns df=3) + precip (ns df=3)
#                        + local fire activity (ns df=3)   <-- the adjustment
#                        + prop_geneXpert + pandemic phase
#                        + muni + state×year + state×month FE
#                        + offset(log(population)),  Poisson log-link
#
# Local fire is both a source of local smoke and a proxy for the non-smoke
# pathways. Conditioning on it removes the PM2.5 variation from the
# municipality's own fires, so the remaining effect comes mainly from
# transported smoke, net of local fire's other consequences. A retained effect
# argues against the livelihood/nutrition explanation. Some attenuation is
# expected even under a pure smoke effect, so the adjusted estimate is a
# conservative bound.
#
# FIRE_MEASURE (env var, default "area"):
#   "area"  = log(1 + % of municipality area burned)   (main)
#   "count" = log(1 + number of fires ignited)
#
# The baseline is not refitted. Compare the PM2.5 lag-response saved here with
# the main analysis (run_spline_threshold_penalized.R Stage B:
# results/lag_response_stageB.rds), which has the same structure.
#
# Prereqs:
#   data/processed/panel_regression_data/brazil_fire_activity_lags_municip_monthly.rds
#     <- 02_data_processing/climate_land_use/04_extract_muni_gfa_fire_activity.R
#     <- 02_data_processing/create_panel_data/16_prepare_fire_activity_sensitivity_panel.R
#
# Outputs: {PANEL_RESULTS}/spline_dlm_threshold_penalized_local_fire/{ts}_.../
#          README.txt, models/, results/, plots/, log/
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================

Sys.setenv(PM25_SOURCE = "GFED_fire")
PM25_SOURCE <- Sys.getenv("PM25_SOURCE")

source(here::here("00_config/init.R"))


# ==============================================================================
# USER CONFIGURATION  (same settings as the main model)
# ==============================================================================

THRESHOLD      <- 25         # PM2.5 exceedance threshold
POLLUTANT_TYPE <- "PM2.5"
TYPE_CLEAN     <- "pm25"
MAX_LAG        <- 24
MIN_LAG        <- 1
LAG_K          <- 8          # PM2.5 penalized P-spline basis dimension
LAG_RANGE      <- c(MIN_LAG, MAX_LAG)
SCALE_PER      <- 14         # report PM2.5 effect per +14 high-exposure days
TEMP_LAG_DF    <- 3          # unpenalized ns df for climate / fire cross-bases
PRECIP_LAG_DF  <- 3
FIRE_LAG_DF     <- 3
SCALE_PER_FIRE <- 1          # report fire effect per +1 unit of log(1 + fire measure)
FIRE_MEASURE   <- Sys.getenv("FIRE_MEASURE", "area")
stopifnot(FIRE_MEASURE %in% c("area", "count"))
FIRE_VAR       <- c(area = "avg_fire", count = "avg_nfire")[[FIRE_MEASURE]]
FIRE_LABEL     <- c(area = "log(1 + % area burned)", count = "log(1 + fire count)")[[FIRE_MEASURE]]
CONLEY_CUTOFF  <- 300        # km, spatial-HAC cutoff
NTHREADS       <- 1
INCLUDE_PANDEMIC_PHASE <- TRUE
ADDITIONAL_COVARS <- c(
  "prop_geneXpert",
  if (INCLUDE_PANDEMIC_PHASE) "state_pandemic_phase"
)
FE_TERMS   <- c("code_municip", "state_year", "state_month")
FE_LABEL   <- "muni+state×year+state×month"
family_obj <- poisson(link = "log")

# For quick pipeline tests: comma-separated state abbreviations (e.g.
# "MT,PA,RO") restrict the panel to those states. "" (default) = all states.
SUBSET_STATES <- Sys.getenv("FIRE_SUBSET_STATES", "")

RUN_SUFFIX <- sprintf("fire%s_addon_exceed%d_k%d_lag%d_%d", FIRE_MEASURE, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG)
RUN_DESCRIPTION <- sprintf(
  "Local-fire-adjusted (%s) penalized threshold DLM: %s > %d, k=%d, lags %d-%d, FE=%s",
  FIRE_LABEL, POLLUTANT_TYPE, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG, FE_LABEL
)

cat("==============================================================\n")
cat(sprintf("LOCAL FIRE ACTIVITY SENSITIVITY (%s): %s > %d EXCEEDANCE -> TB\n", FIRE_MEASURE, POLLUTANT_TYPE, THRESHOLD))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_local_fire")
if (nzchar(SUBSET_STATES)) output_base <- file.path(output_base, "_smoke_tests")
run_dirs <- create_run_output_dir(
  base_dir       = output_base,
  run_label      = "local_fire",
  suffix         = RUN_SUFFIX,
  pandemic_phase = INCLUDE_PANDEMIC_PHASE,
  description    = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(run_dirs$log_dir, paste0("local_fire_sensitivity_run_", run_timestamp, ".txt"))
log_lines <- character()


# ==============================================================================
# 2. LOAD, CLEAN, JOIN LOCAL FIRE LAGS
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

# Same cleaning settings as run_spline_threshold_penalized.R
log_msg("Applying clean_panel_data() — full sample restrictions (main-analysis settings).")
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

# --- Join local fire lags (keyed by code_municip + date_month) ---
fire_sidecar_path <- file.path(DATA_PROCESSED, "panel_regression_data",
                              "brazil_fire_activity_lags_municip_monthly.rds")
if (!file.exists(fire_sidecar_path)) {
  stop("Fire-activity lag sidecar not found: ", fire_sidecar_path,
       "\nRun 02_data_processing/create_panel_data/16_prepare_fire_activity_sensitivity_panel.R first.")
}
FIRE_LAG_VARS <- sprintf("%s_mean_lag%dmo", FIRE_VAR, 1:MAX_LAG)
fire_sidecar <- readRDS(fire_sidecar_path) %>%
  select(code_municip, date_month, all_of(FIRE_LAG_VARS))

n_before_join <- nrow(analysis_df)
analysis_df <- analysis_df %>%
  left_join(fire_sidecar, by = c("code_municip", "date_month"))
stopifnot(nrow(analysis_df) == n_before_join)   # left join must not fan out
log_msg(sprintf("Joined local fire lags: +%d columns, rows unchanged (%s)",
                length(FIRE_LAG_VARS), format(nrow(analysis_df), big.mark = ",")))

ACTUAL_START_DATE <- as.Date(min(analysis_df$date_month))
ACTUAL_END_DATE   <- as.Date(max(analysis_df$date_month))

# Factors for FEs and pandemic phase
analysis_df <- prepare_bam_factors(analysis_df)
if (INCLUDE_PANDEMIC_PHASE) analysis_df <- add_pandemic_phase(analysis_df)

# PM2.5 and climate distributed-lag columns (as in the main Stage B)
EXCEED_LAG_VARS <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo")
TEMP_LAG_VARS   <- paste0("avg_temp_mean_lag",   1:MAX_LAG, "mo")
PRECIP_LAG_VARS <- paste0("avg_precip_mean_lag", 1:MAX_LAG, "mo")
stopifnot(all(EXCEED_LAG_VARS %in% names(analysis_df)),
          all(TEMP_LAG_VARS   %in% names(analysis_df)),
          all(PRECIP_LAG_VARS %in% names(analysis_df)))

# Keep only the columns the fit needs. The panel has ~1,050, and dropping the
# rest frees most of the memory before the cross-bases are built.
analysis_df <- analysis_df %>%
  select(all_of(c(OUTCOME_VAR, "population", "lat", "lon", "date_month",
                  "abbrev_state", FE_TERMS, ADDITIONAL_COVARS,
                  EXCEED_LAG_VARS, TEMP_LAG_VARS, PRECIP_LAG_VARS, FIRE_LAG_VARS)))
invisible(gc())

# Correlation of local fire with PM2.5 exposure and climate, at lag 1 and as
# the 1-24 month mean. The fire and climate lag columns are already rolling
# means over lags 1..k. The PM2.5 exceedance columns are single-month counts,
# so their 1-24 month mean is taken here.
fire_l1  <- analysis_df[[FIRE_LAG_VARS[1]]]
fire_l24 <- analysis_df[[FIRE_LAG_VARS[24]]]
pm_mean24 <- rowMeans(as.matrix(analysis_df[, EXCEED_LAG_VARS]))
cor_tbl <- data.frame(
  window = c("lag 1", "1-24 mo mean", "lag 1", "1-24 mo mean"),
  pair   = c("fire vs PM2.5 exceedance", "fire vs PM2.5 exceedance",
             "fire vs precipitation", "fire vs temperature"),
  pearson_r = c(
    cor(fire_l1,  analysis_df[[EXCEED_LAG_VARS[1]]], use = "complete.obs"),
    cor(fire_l24, pm_mean24, use = "complete.obs"),
    cor(fire_l1,  analysis_df$avg_precip_mean_lag1mo, use = "complete.obs"),
    cor(fire_l24, analysis_df$avg_temp_mean_lag24mo,  use = "complete.obs")
  )
)
log_msg("Collinearity of local fire with PM2.5 exposure and climate (Pearson r):")
for (i in seq_len(nrow(cor_tbl))) {
  log_msg(sprintf("  %-14s %-26s r = %+.3f", cor_tbl$window[i], cor_tbl$pair[i], cor_tbl$pearson_r[i]))
}

write_run_readme(
  run_dir     = run_dirs$run_dir,
  script_name = "run_local_fire_sensitivity.R",
  description = RUN_DESCRIPTION,
  params = list(
    "PM25_SOURCE" = PM25_SOURCE, "THRESHOLD" = THRESHOLD,
    "MIN_LAG" = MIN_LAG, "MAX_LAG" = MAX_LAG, "LAG_K" = LAG_K,
    "SCALE_PER" = SCALE_PER, "SCALE_PER_FIRE" = SCALE_PER_FIRE,
    "FIRE_MEASURE" = FIRE_MEASURE, "FIRE_VAR" = FIRE_VAR,
    "TEMP_LAG_DF" = TEMP_LAG_DF, "PRECIP_LAG_DF" = PRECIP_LAG_DF,
    "FIRE_LAG_DF" = FIRE_LAG_DF, "CONLEY_CUTOFF" = CONLEY_CUTOFF,
    "ADDITIONAL_COVARS" = ADDITIONAL_COVARS, "FE" = FE_LABEL,
    "OUTCOME_VAR" = OUTCOME_VAR,
    "START_DATE" = as.character(ACTUAL_START_DATE),
    "END_DATE"   = as.character(ACTUAL_END_DATE)
  ),
  sections = list(
    "Model structure" = c(
      "Single fit: PM2.5 exceedance (penalized P-spline over lag)",
      "  + temperature (ns df=3) + precipitation (ns df=3)",
      paste0("  + local fire activity (Global Fire Atlas, ", FIRE_LABEL, ", ns df=3, lags 1-24)   <-- the adjustment"),
      "Fixed effects: muni + state×year + state×month",
      "Conley spatial-HAC SEs (cutoff = 300 km) on the PM2.5 block",
      "No baseline refit here -- compare the saved PM2.5 lag-response to the",
      "existing main-analysis output (Stage B: lag_response_stageB.rds)."
    ),
    "Interpretation" = c(
      "Local fire is both a source of local smoke and a proxy for non-smoke fire",
      "pathways (livelihood, food supply). Conditioning on it leaves PM2.5",
      "variation mostly from transported smoke; some attenuation is expected even",
      "under a pure smoke effect, so the adjusted estimate is a conservative bound."
    )
  )
)
append_run_readme_section(run_dirs$run_dir, "Data extent (observed)",
                          summarize_data_extent(analysis_df))
append_run_readme_section(run_dirs$run_dir, "Collinearity (Pearson r)",
                          sprintf("%-14s %-26s r = %+.3f", cor_tbl$window, cor_tbl$pair, cor_tbl$pearson_r))


# ==============================================================================
# 3. BUILD CROSS-BASIS BLOCKS
# ==============================================================================
# Only the PM2.5 block is penalized (paraPen). Temperature, precipitation
# and fire are unpenalized natural-spline cross-bases.

log_msg("\nBuilding cross-basis blocks (PM2.5 penalized + temp/precip/fire ns)...")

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
cb_fire <- create_spline_crossbasis(
  data = cb_precip$data, lag_varnames = FIRE_LAG_VARS,
  lag_df = FIRE_LAG_DF, lag_range = LAG_RANGE, prefix = "fire_cb", verbose = FALSE
)
model_data <- cb_fire$data
rm(analysis_df); pl$data <- cb_temp$data <- cb_precip$data <- cb_fire$data <- NULL
invisible(gc())

# --- Complete-case sample: main cleaning + fire completeness -----------------
needed <- c(OUTCOME_VAR, "population", "lat", "lon",
            cb_temp$cb_names, cb_precip$cb_names, cb_fire$cb_names,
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
# 4. FIT THE LOCAL FIRE ADD-ON MODEL
# ==============================================================================

log_msg("\nFitting local fire add-on model...")
rhs <- c("0 + dl_mat", cb_temp$cb_names, cb_precip$cb_names, cb_fire$cb_names,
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
# 5. LAG-RESPONSES (PM2.5 with Conley, local fire with Bayesian vcov)
# ==============================================================================

# PM2.5 lag-response with the Conley spatial-HAC vcov on the dl_mat block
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

# Local fire lag-response uses the Bayesian vcov, as for the climate
# covariates. The Conley vcov covers only the PM2.5 block.
lag_curve_fire <- extract_lag_response_bam(
  model = model, lag_basis = cb_fire$lag_basis, cb_names = cb_fire$cb_names,
  dl_prefix = "dl_mat", lag_positions = cb_fire$lag_positions,
  scale_per = SCALE_PER_FIRE, vcov_override = NULL
)
cum_fire <- attr(lag_curve_fire, "cumulative")

# Save (PM2.5 curve in the same structure as the main Stage B output)
attr(model, "train_start_date") <- ACTUAL_START_DATE
attr(model, "train_end_date")   <- ACTUAL_END_DATE
saveRDS(slim_bam_model(model), file.path(run_dirs$models_dir, sprintf("model_fire%s_addon.rds", FIRE_MEASURE)))
saveRDS(lag_curve_pm,  file.path(run_dirs$results_dir, "lag_response_pm25_fire_addon.rds"))
saveRDS(lag_curve_fire, file.path(run_dirs$results_dir, "lag_response_local_fire.rds"))
write.csv(cor_tbl, file.path(run_dirs$results_dir, "fire_collinearity.csv"), row.names = FALSE)

# One-row effect summary.
effect_tbl <- data.frame(
  spec            = paste0("fire_", FIRE_MEASURE, "_addon"),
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
write.csv(effect_tbl, file.path(run_dirs$results_dir, "pm25_effect_fire_addon.csv"),
          row.names = FALSE)
saveRDS(effect_tbl, file.path(run_dirs$results_dir, "pm25_effect_fire_addon.rds"))

log_msg("\n============================================================")
log_msg("Local-fire-adjusted PM2.5 effect")
log_msg("============================================================")
log_msg(sprintf("PM2.5 cumulative (per %d days >%d): %+.3f%% [%+.3f, %+.3f]   (Conley 95%% CI)",
                SCALE_PER, THRESHOLD, cum_pm$pct_change,
                cum_pm$pct_change_lower, cum_pm$pct_change_upper))
log_msg(sprintf("PM2.5 avg monthly (per %d days >%d): %+.3f%% [%+.3f, %+.3f]",
                SCALE_PER, THRESHOLD, avg_pm$pct_change,
                avg_pm$pct_change_lower, avg_pm$pct_change_upper))
log_msg(sprintf("Local fire cumulative (per +%g %s): %+.3f%% [%+.3f, %+.3f]",
                SCALE_PER_FIRE, FIRE_LABEL, cum_fire$pct_change,
                cum_fire$pct_change_lower, cum_fire$pct_change_upper))

append_run_readme_section(run_dirs$run_dir, "Local-fire-adjusted PM2.5 effect", c(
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
  "Compare lag_response_pm25_fire_addon.rds against the main analysis",
  "lag_response_stageB.rds with FigS_local_fire_sensitivity.R."
))


# ==============================================================================
# 6. PLOTS
# ==============================================================================

log_msg("\nGenerating plots...")
y_pm <- sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER)

p_pm <- plot_lag_response_bam(
  lag_curve_pm, y_scale = "pct_change", color = COLOR_PRIMARY, ylab = y_pm,
  title = bquote("Lag-Response (local fire adjusted):" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~ "exceedance" %->% "TB"),
  subtitle = sprintf("Cumulative: %+.2f%% [%+.2f%%, %+.2f%%]  (per %d days, Conley 95%% CI)",
                     cum_pm$pct_change, cum_pm$pct_change_lower, cum_pm$pct_change_upper, SCALE_PER))
ggsave(file.path(run_dirs$plots_dir, "lag_response_pm25_fire_addon.pdf"),
       p_pm, width = 8, height = 5, dpi = 300)

p_fire <- plot_lag_response_bam(
  lag_curve_fire, y_scale = "pct_change", color = "#0072B2",
  ylab = sprintf("%% change in TB incidence per +%g %s", SCALE_PER_FIRE, FIRE_LABEL),
  title = bquote("Lag-Response: local fire activity" %->% "TB"))
ggsave(file.path(run_dirs$plots_dir, "lag_response_local_fire.pdf"),
       p_fire, width = 8, height = 5, dpi = 300)


# ==============================================================================
# 7. FINAL LOG
# ==============================================================================

writeLines(log_lines, log_path)
log_msg(sprintf("\n✓ All outputs saved to: %s", run_dirs$run_dir))
cat("\n==============================================================\n")
cat("✓ LOCAL FIRE ACTIVITY SENSITIVITY COMPLETE\n")
cat("==============================================================\n\n")
disarm_run_cleanup(.cleanup_state)
