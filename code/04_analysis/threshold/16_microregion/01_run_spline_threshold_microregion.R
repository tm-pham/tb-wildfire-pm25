# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Penalized Spline DLM - Threshold Exceedance (MICROREGION FE)
# ------------------------------------------------------------------------------
# Description:
#   Sensitivity analysis: same model as
#   04_analysis/threshold/01_spline_DLM/run_spline_threshold_penalized.R but
#   using IBGE micro-regions (~558 units) as the spatial fixed effect instead
#   of municipalities (~5,500). The micro-region panel is built by
#   02_data_processing/create_panel_data/06_aggregate_to_microregion.R, which
#   collapses muni-month observations to microregion-month using
#   population-weighted means for exposure intensity and sums for cases /
#   population, then rebuilds lag variables on the aggregated time series.
#
#   The aggregation script mirrors `code_micro` into `code_municip` so the
#   existing helpers (prepare_bam_factors, vcov_conley_bam, ...) operate
#   directly on the microregion identifier without modification. Read every
#   reference to `code_municip` below as "microregion ID."
#
#   Outputs land in {PANEL_RESULTS}/spline_dlm_threshold_penalized_microregion/.
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================

Sys.setenv(PM25_SOURCE = "GFED_fire")
PM25_SOURCE <- Sys.getenv("PM25_SOURCE")

source(here::here("00_config/init.R"))


# ==============================================================================
# USER CONFIGURATION
# ==============================================================================

# --- Stage toggles ---
RUN_STAGE_A <- FALSE
RUN_STAGE_C <- FALSE
RUN_STAGE_D <- FALSE

# --- Exposure definition ---
POLLUTANT_TYPE <- "PM2.5"
THRESHOLD <- as.integer(Sys.getenv("THRESHOLD", "25")) # 15 / 25 / 35; CHPC jobs set THRESHOLD
TYPE_CLEAN <- tolower(gsub("[^A-Za-z0-9]", "", POLLUTANT_TYPE))

# --- NO2 configuration ---
NO2_THRESHOLD_C <- 25
NO2_THRESHOLD_D <- 40
NO2_LAG_K <- 8

# --- Model parameters ---
MAX_LAG <- 24
MIN_LAG <- 1
LAG_K <- 8
SCALE_PER <- 14
NTHREADS <- 1
TEMP_LAG_DF <- 3
PRECIP_LAG_DF <- 3
TEMP_PENALIZED   <- F
PRECIP_PENALIZED <- F
TEMP_LAG_K       <- 4
PRECIP_LAG_K     <- 4
SCALE_PER_TEMP <- 5
SCALE_PER_PRECIP <- 10
CONLEY_CUTOFF <- 300
LAG_RANGE <- c(MIN_LAG, MAX_LAG)

# --- Population weighting ---
USE_POP_WEIGHTS <- FALSE

# --- Sample restrictions ---
# At microregion level the panel is small (~558 x months) so the muni-level
# clean_panel_data filters (population threshold, zero-case sparsity,
# coverage) rarely bind. Default to "none".
CLEAN_MODE <- "none"

# --- Covariates ---
INCLUDE_PANDEMIC_PHASE <- TRUE
ADDITIONAL_COVARS <- c(
  "prop_geneXpert",
  if (INCLUDE_PANDEMIC_PHASE) "state_pandemic_phase"
)

# --- Per-run identification ---
RUN_SUFFIX <- sprintf("microregion_exceed%d_k%d_lag%d_%d",
  THRESHOLD, LAG_K, MIN_LAG, MAX_LAG)
RUN_DESCRIPTION <- sprintf(
  "MICROREGION FE - Penalized P-spline DLM: %s > %d exceedance, k=%d, lag months %d-%d",
  POLLUTANT_TYPE, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG
)

cat("==============================================================\n")
cat(sprintf("[MICROREGION] PENALIZED SPLINE DLM (bam, paraPen): %s > %d EXCEEDANCE\n",
  POLLUTANT_TYPE, THRESHOLD))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY SETUP
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_microregion")
run_dirs <- create_run_output_dir(
  base_dir    = output_base,
  run_label   = "microregion",
  suffix      = RUN_SUFFIX,
  pandemic_phase = INCLUDE_PANDEMIC_PHASE,
  description = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(
  run_dirs$log_dir,
  paste0("spline_dlm_threshold_microregion_run_", run_timestamp, ".txt")
)
log_lines <- character()



# ==============================================================================
# 2. LOAD AND PREPARE MICROREGION PANEL
# ==============================================================================

micro_data_file <- sub("_collapsed_analysis_data\\.rds$",
                       "_collapsed_microregion_analysis_data.rds",
                       REGRESSION_DATA)
micro_data_path <- file.path(DATA_PROCESSED, "panel_regression_data", micro_data_file)

if (!file.exists(micro_data_path)) {
  stop(sprintf(
    "Microregion panel not found: %s\nRun 02_data_processing/create_panel_data/06_aggregate_to_microregion.R first.",
    micro_data_path))
}

log_msg(sprintf("Loading microregion panel: %s", basename(micro_data_path)))

analysis_data <- readRDS(micro_data_path) %>%
  dplyr::filter(date_month >= START_DATE & date_month <= END_DATE)

if (CLEAN_MODE == "full") {
  log_msg("Applying clean_panel_data() - full sample restrictions (interpreted on microregion units).")
  cleaned_result <- clean_panel_data(
    data                = analysis_data,
    muni_var            = "code_micro",
    min_population      = 5000,   # microregions are larger; raise threshold
    max_zero_frac       = 0.3,
    min_pm25_coverage   = 0.5,
    max_lag             = 18,
    require_full_panel  = TRUE,
    analysis_start_year = 2003
  )
  analysis_df <- cleaned_result$data
} else {
  log_msg("CLEAN_MODE = 'none': dropping first MAX_LAG months per microregion + NA lat/lon only.")
  n_before <- nrow(analysis_data)
  analysis_df <- analysis_data %>%
    dplyr::group_by(code_micro) %>%
    dplyr::arrange(date_month, .by_group = TRUE) %>%
    dplyr::slice(-(1:MAX_LAG)) %>%
    dplyr::ungroup() %>%
    dplyr::filter(!is.na(lat), !is.na(lon))
  log_msg(sprintf("  %d -> %d rows (dropped %d)",
    n_before, nrow(analysis_df), n_before - nrow(analysis_df)))
}

ACTUAL_START_DATE <- as.Date(min(analysis_df$date_month))
ACTUAL_END_DATE   <- as.Date(max(analysis_df$date_month))

write_run_readme(
  run_dir     = run_dirs$run_dir,
  script_name = "01_run_spline_threshold_microregion.R",
  description = RUN_DESCRIPTION,
  params = list(
    "PM25_SOURCE"           = PM25_SOURCE,
    "SPATIAL_UNIT"          = "IBGE microregion (~558 units)",
    "POLLUTANT_TYPE"        = POLLUTANT_TYPE,
    "THRESHOLD"             = THRESHOLD,
    "MIN_LAG"               = MIN_LAG,
    "MAX_LAG"               = MAX_LAG,
    "LAG_K"                 = LAG_K,
    "SCALE_PER"             = SCALE_PER,
    "NO2_THRESHOLD_C"       = NO2_THRESHOLD_C,
    "NO2_THRESHOLD_D"       = NO2_THRESHOLD_D,
    "NO2_LAG_K"             = NO2_LAG_K,
    "TEMP_LAG_DF"           = TEMP_LAG_DF,
    "PRECIP_LAG_DF"         = PRECIP_LAG_DF,
    "TEMP_PENALIZED"        = TEMP_PENALIZED,
    "PRECIP_PENALIZED"      = PRECIP_PENALIZED,
    "TEMP_LAG_K"            = TEMP_LAG_K,
    "PRECIP_LAG_K"          = PRECIP_LAG_K,
    "CONLEY_CUTOFF"         = CONLEY_CUTOFF,
    "NTHREADS"              = NTHREADS,
    "CLEAN_MODE"            = CLEAN_MODE,
    "USE_POP_WEIGHTS"       = USE_POP_WEIGHTS,
    "ADDITIONAL_COVARS"     = ADDITIONAL_COVARS,
    "RUN_STAGE_A"           = RUN_STAGE_A,
    "RUN_STAGE_C"           = RUN_STAGE_C,
    "RUN_STAGE_D"           = RUN_STAGE_D,
    "OUTCOME_VAR"           = OUTCOME_VAR,
    "START_DATE"            = as.character(ACTUAL_START_DATE),
    "END_DATE"              = as.character(ACTUAL_END_DATE),
    "CONFIGURED_START_DATE" = as.character(START_DATE),
    "CONFIGURED_END_DATE"   = as.character(END_DATE),
    "MICROREGION_PANEL"     = basename(micro_data_path)
  ),
  sections = list(
    "Model structure" = c(
      "MICROREGION sensitivity analysis. Spatial unit aggregated from muni->micro",
      "via population-weighted means (exposure) and sums (cases, population).",
      "Stage A: PM2.5 exceedance only (optional)",
      "Stage B: PM2.5 exceedance + temperature + precipitation",
      sprintf("Stage C: Stage B + NO2 exceedance >%d", NO2_THRESHOLD_C),
      sprintf("Stage D: Stage B + NO2 exceedance >%d", NO2_THRESHOLD_D),
      "Fitting engine: bam(fREML) with paraPen (penalized P-spline)",
      "Fixed effects: code_micro (mirrored into code_municip), state_year, state_month",
      "Outcome: total_cases ~ offset(log(population)), Poisson log-link"
    )
  )
)

append_run_readme_section(run_dirs$run_dir, "Data extent (observed)",
  summarize_data_extent(analysis_df))

log_msg(sprintf("Data: %d rows x %d cols", nrow(analysis_df), ncol(analysis_df)))
log_msg(sprintf("Microregions: %d", dplyr::n_distinct(analysis_df$code_micro)))

# Ensure factor columns. The aggregation script mirrors code_micro into
# code_municip so prepare_bam_factors() finds the column it expects.
analysis_df <- prepare_bam_factors(analysis_df)

if (INCLUDE_PANDEMIC_PHASE) {
  analysis_df <- add_pandemic_phase(analysis_df)
  log_msg(sprintf(
    "Pandemic phase levels: %s (n per level: %s)",
    paste(levels(analysis_df$pandemic_phase), collapse = ", "),
    paste(as.integer(table(analysis_df$pandemic_phase)), collapse = ", ")
  ))
}

pop_wts <- if (USE_POP_WEIGHTS) analysis_df$population / mean(analysis_df$population) else NULL
if (USE_POP_WEIGHTS) log_msg("Population weighting: ENABLED")

log_msg(sprintf(
  "FE levels - microregion: %d | state-year: %d | state-month: %d",
  nlevels(analysis_df$code_municip),
  nlevels(analysis_df$state_year),
  nlevels(analysis_df$state_month)
))


# ==============================================================================
# 3. DERIVED CONFIGURATION
# ==============================================================================

EXCEED_LAG_VARS <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo")
TEMP_LAG_VARS   <- paste0("avg_temp_mean_lag",  1:MAX_LAG, "mo")
PRECIP_LAG_VARS <- paste0("avg_precip_mean_lag", 1:MAX_LAG, "mo")

NO2_EXCEED_LAG_VARS_C <- paste0("no2_exceed", NO2_THRESHOLD_C, "_dist_lag", 1:MAX_LAG, "mo")
NO2_EXCEED_LAG_VARS_D <- paste0("no2_exceed", NO2_THRESHOLD_D, "_dist_lag", 1:MAX_LAG, "mo")

stopifnot(all(EXCEED_LAG_VARS %in% names(analysis_df)))

log_msg(sprintf(
  "Config: threshold=%d, max_lag=%d, min_lag=%d, k=%d, scale_per=%d, nthreads=%d",
  THRESHOLD, MAX_LAG, MIN_LAG, LAG_K, SCALE_PER, NTHREADS
))

run_stageB <- all(TEMP_LAG_VARS %in% names(analysis_df)) &&
  all(PRECIP_LAG_VARS %in% names(analysis_df))
if (!run_stageB) {
  log_msg("Temperature and/or precipitation lag variables missing - Stage B will be skipped")
}

run_stageC <- RUN_STAGE_C && all(NO2_EXCEED_LAG_VARS_C %in% names(analysis_df)) && run_stageB
run_stageD <- RUN_STAGE_D && all(NO2_EXCEED_LAG_VARS_D %in% names(analysis_df)) && run_stageB


# plot_stage_comparison() lives in 01_functions/DLNM_postfit_helpers.R


# ==============================================================================
# 4. STAGE A (optional)
# ==============================================================================

if (RUN_STAGE_A) {
  log_msg("\n============================================================")
  log_msg(sprintf("STAGE A (microregion): %s > %d exceedance only", POLLUTANT_TYPE, THRESHOLD))
  log_msg("============================================================")

  pl <- create_penalized_lag_block(
    data = analysis_df, lag_varnames = EXCEED_LAG_VARS,
    k = LAG_K, lag_range = LAG_RANGE,
    prefix = "dl_mat", verbose = TRUE
  )

  log_msg("\nFitting Stage A model...")
  modelA <- fit_dlm(
    data = pl$data, mode = "penalized_ps",
    dl_prefix = pl$dl_prefix, penalty_S = pl$penalty_S, dl_k = pl$dl_k,
    outcome_var = OUTCOME_VAR, covar_terms = ADDITIONAL_COVARS,
    conley_cutoff = CONLEY_CUTOFF, conley_lat = "lat", conley_lon = "lon",
    nthreads = NTHREADS, pop_weights = pop_wts, verbose = TRUE
  )

  lag_curveA <- extract_lag_response_bam(
    model = modelA, lag_basis = pl$lag_basis,
    dl_prefix = pl$dl_prefix, lag_positions = pl$lag_positions,
    scale_per = SCALE_PER, vcov_override = attr(modelA, "conley_vcov")
  )

  cumA <- attr(lag_curveA, "cumulative")
  avgA <- avg_from_cumulative(cumA, nrow(lag_curveA))
  log_msg(sprintf(
    "Stage A cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
    SCALE_PER, THRESHOLD, cumA$pct_change, cumA$pct_change_lower, cumA$pct_change_upper
  ))

  save_bam_diagnostics(modelA, pl$data,
    file.path(run_dirs$results_dir, "diagnostics_stageA.rds"))
  attr(modelA, "train_start_date") <- ACTUAL_START_DATE
  attr(modelA, "train_end_date")   <- ACTUAL_END_DATE
  saveRDS(slim_bam_model(modelA), file.path(run_dirs$models_dir, "stageA_exceedance.rds"))
  saveRDS(lag_curveA, file.path(run_dirs$results_dir, "lag_response_stageA.rds"))

  edf_exceed <- sum(modelA$edf[grepl("dl_mat", names(coef(modelA)))])
  p_stageA <- plot_lag_response_bam(
    lag_curveA, y_scale = "pct_change", color = COLOR_PRIMARY,
    ylab = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER),
    title = bquote("MICROREGION FE - Lag-Response:" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~ "exceedance" %->% "TB")
  )
  ggsave(file.path(run_dirs$plots_dir, "lag_response_stageA.pdf"),
    p_stageA, width = 8, height = 5, dpi = 300)
  log_msg("Stage A lag-response plot saved")
} else {
  log_msg("\nStage A skipped (RUN_STAGE_A = FALSE).")
}


# ==============================================================================
# 5. STAGE B: EXCEEDANCE + TEMPERATURE + PRECIPITATION
# ==============================================================================

if (run_stageB) {
  log_msg("\n============================================================")
  log_msg(sprintf("STAGE B (microregion): %s > %d exceedance + Temp + Precip", POLLUTANT_TYPE, THRESHOLD))
  log_msg("============================================================")

  pl_B <- create_penalized_lag_block(
    data = analysis_df, lag_varnames = EXCEED_LAG_VARS,
    k = LAG_K, lag_range = LAG_RANGE, prefix = "dl_mat", verbose = FALSE
  )

  if (TEMP_PENALIZED) {
    cb_temp <- create_penalized_lag_block(
      data = pl_B$data, lag_varnames = TEMP_LAG_VARS,
      k = TEMP_LAG_K, lag_range = LAG_RANGE,
      prefix = "temp_cb", verbose = TRUE
    )
  } else {
    cb_temp <- create_spline_crossbasis(
      data = pl_B$data, lag_varnames = TEMP_LAG_VARS,
      lag_df = TEMP_LAG_DF, lag_range = LAG_RANGE,
      prefix = "temp_cb", verbose = TRUE
    )
  }

  if (PRECIP_PENALIZED) {
    cb_precip <- create_penalized_lag_block(
      data = cb_temp$data, lag_varnames = PRECIP_LAG_VARS,
      k = PRECIP_LAG_K, lag_range = LAG_RANGE,
      prefix = "precip_cb", verbose = TRUE
    )
  } else {
    cb_precip <- create_spline_crossbasis(
      data = cb_temp$data, lag_varnames = PRECIP_LAG_VARS,
      lag_df = PRECIP_LAG_DF, lag_range = LAG_RANGE,
      prefix = "precip_cb", verbose = TRUE
    )
  }

  rhs_terms_B <- c(
    "0 + dl_mat",
    if (TEMP_PENALIZED)   "temp_cb"   else cb_temp$cb_names,
    if (PRECIP_PENALIZED) "precip_cb" else cb_precip$cb_names,
    ADDITIONAL_COVARS,
    c("code_municip", "state_year", "state_month")  # code_municip carries microregion ID
  )
  fml_B <- as.formula(sprintf("%s ~ %s + offset(log(population))",
    OUTCOME_VAR, paste(rhs_terms_B, collapse = " + ")))

  paraPen_B <- list(dl_mat = list(as.matrix(pl_B$penalty_S)))
  if (TEMP_PENALIZED)   paraPen_B$temp_cb   <- list(as.matrix(cb_temp$penalty_S))
  if (PRECIP_PENALIZED) paraPen_B$precip_cb <- list(as.matrix(cb_precip$penalty_S))

  log_msg("\nFitting Stage B model...")
  t0 <- Sys.time()
  bam_args_B <- list(
    formula  = fml_B, data = cb_precip$data,
    family   = poisson(link = "log"), method = "fREML",
    discrete = TRUE, nthreads = NTHREADS,
    drop.unused.levels = TRUE,
    control  = gam.control(trace = TRUE),
    paraPen  = paraPen_B
  )
  if (!is.null(pop_wts)) bam_args_B$weights <- pop_wts
  modelB <- do.call(bam, bam_args_B)
  elapsed_B <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  attr(modelB, "elapsed_min") <- elapsed_B

  if (!is.null(CONLEY_CUTOFF)) {
    attr(modelB, "conley_vcov") <- vcov_conley_bam(
      model = modelB, data = cb_precip$data,
      cutoff = CONLEY_CUTOFF, dl_prefix = "dl_mat",
      lat = "lat", lon = "lon", verbose = TRUE
    )
    attr(modelB, "vcov_type") <- sprintf("Conley spatial HAC (cutoff = %g km)", CONLEY_CUTOFF)
  } else {
    attr(modelB, "vcov_type") <- "bam default (Bayesian posterior)"
  }

  attr(modelB, "model_type")    <- "bam_penalized_lag"
  attr(modelB, "fit_date")      <- Sys.Date()
  attr(modelB, "mode")          <- "penalized_ps"
  attr(modelB, "dl_prefix")     <- pl_B$dl_prefix
  attr(modelB, "dl_k")          <- pl_B$dl_k
  attr(modelB, "lag_basis")     <- pl_B$lag_basis
  attr(modelB, "lag_positions") <- pl_B$lag_positions
  attr(modelB, "lag_varnames")  <- pl_B$lag_varnames
  attr(modelB, "spatial_unit")  <- "microregion"

  lag_curveB <- extract_lag_response_bam(
    model = modelB, lag_basis = pl_B$lag_basis,
    dl_prefix = pl_B$dl_prefix, lag_positions = pl_B$lag_positions,
    scale_per = SCALE_PER, vcov_override = attr(modelB, "conley_vcov")
  )

  cumB <- attr(lag_curveB, "cumulative")
  avgB <- avg_from_cumulative(cumB, nrow(lag_curveB))
  log_msg(sprintf(
    "Stage B cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
    SCALE_PER, THRESHOLD, cumB$pct_change, cumB$pct_change_lower, cumB$pct_change_upper
  ))
  log_msg(sprintf(
    "Stage B avg monthly effect (per %d days >%d): %.3f%% [%.3f, %.3f]",
    SCALE_PER, THRESHOLD, avgB$pct_change, avgB$pct_change_lower, avgB$pct_change_upper
  ))

  save_bam_diagnostics(modelB, cb_precip$data,
    file.path(run_dirs$results_dir, "diagnostics_stageB.rds"))
  attr(modelB, "train_start_date") <- ACTUAL_START_DATE
  attr(modelB, "train_end_date")   <- ACTUAL_END_DATE
  saveRDS(slim_bam_model(modelB),
    file.path(run_dirs$models_dir, "stageB_exceedance_climate.rds"))
  saveRDS(lag_curveB,
    file.path(run_dirs$results_dir, "lag_response_stageB.rds"))

  extract_and_plot_climate_lag_response(
    model            = modelB,
    cb_temp          = cb_temp,
    cb_precip        = cb_precip,
    scale_per_temp   = SCALE_PER_TEMP,
    scale_per_precip = SCALE_PER_PRECIP,
    stage_label      = "B",
    title_suffix     = " (microregion)",
    results_dir      = run_dirs$results_dir,
    plots_dir        = run_dirs$plots_dir,
    file_suffix      = "stageB"
  )

  stageB_data <- cb_precip$data
  stageB_climate_covars <- c(
    if (TEMP_PENALIZED)   "temp_cb"   else cb_temp$cb_names,
    if (PRECIP_PENALIZED) "precip_cb" else cb_precip$cb_names,
    ADDITIONAL_COVARS
  )
  stageB_climate_paraPen <- list()
  if (TEMP_PENALIZED)   stageB_climate_paraPen$temp_cb   <- list(as.matrix(cb_temp$penalty_S))
  if (PRECIP_PENALIZED) stageB_climate_paraPen$precip_cb <- list(as.matrix(cb_precip$penalty_S))

  edf_exceed_B <- sum(modelB$edf[grepl("dl_mat", names(coef(modelB)))])
  p_stageB <- plot_lag_response_bam(
    lag_curveB, y_scale = "pct_change", color = COLOR_PRIMARY,
    ylab = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER),
    title = bquote("MICROREGION FE - Lag-Response:" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~ "exceedance" %->% "TB (climate adjusted)")
  )
  ggsave(file.path(run_dirs$plots_dir, "lag_response_stageB.pdf"),
    p_stageB, width = 8, height = 5, dpi = 300)
  log_msg("Stage B lag-response plot saved")

  if (RUN_STAGE_A) {
    p_AvsB <- plot_stage_comparison(
      lag_curveA, lag_curveB,
      "A: Exceedance only", "B: + temp + precip",
      sprintf("[Microregion] Effect of Climate Adjustment: %s > %d Exceedance",
        POLLUTANT_TYPE, THRESHOLD),
      sprintf("bam, paraPen (k=%d) | edf: A=%.1f, B=%.1f | 95%% CI",
        LAG_K, edf_exceed, edf_exceed_B)
    )
    ggsave(file.path(run_dirs$plots_dir, "lag_response_stageA_vs_B.pdf"),
      p_AvsB, width = 9, height = 5.5, dpi = 300)
  }
} else {
  log_msg("\nStage B skipped: climate lag variables not available.")
}


# ==============================================================================
# 6. STAGE C: + NO2 (optional)
# ==============================================================================

if (run_stageC) {
  log_msg("\n============================================================")
  log_msg(sprintf("STAGE C (microregion): %s > %d + Climate + NO2 > %d",
    POLLUTANT_TYPE, THRESHOLD, NO2_THRESHOLD_C))
  log_msg("============================================================")

  pl_C_pm <- create_penalized_lag_block(
    data = stageB_data, lag_varnames = EXCEED_LAG_VARS,
    k = LAG_K, lag_range = LAG_RANGE, prefix = "dl_mat", verbose = FALSE
  )
  pl_C_no2 <- create_penalized_lag_block(
    data = pl_C_pm$data, lag_varnames = NO2_EXCEED_LAG_VARS_C,
    k = NO2_LAG_K, lag_range = LAG_RANGE, prefix = "dl_no2", verbose = TRUE
  )

  fe_terms <- c("code_municip", "state_year", "state_month")
  rhs_C <- paste(c("0 + dl_mat", "dl_no2", stageB_climate_covars, fe_terms),
    collapse = " + ")
  fml_C <- as.formula(sprintf("%s ~ %s + offset(log(population))", OUTCOME_VAR, rhs_C))

  paraPen_C <- c(
    list(
      dl_mat = list(as.matrix(pl_C_pm$penalty_S)),
      dl_no2 = list(as.matrix(pl_C_no2$penalty_S))
    ),
    stageB_climate_paraPen
  )

  log_msg("\nFitting Stage C model...")
  t0 <- Sys.time()
  bam_args_C <- list(
    formula = fml_C, data = pl_C_no2$data,
    family = poisson(link = "log"), method = "fREML",
    discrete = TRUE, nthreads = NTHREADS,
    drop.unused.levels = TRUE,
    control = gam.control(trace = TRUE),
    paraPen = paraPen_C
  )
  if (!is.null(pop_wts)) bam_args_C$weights <- pop_wts
  modelC <- do.call(bam, bam_args_C)
  elapsed_C <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  attr(modelC, "elapsed_min") <- elapsed_C

  if (!is.null(CONLEY_CUTOFF)) {
    conley_C_pm <- vcov_conley_bam(
      model = modelC, data = pl_C_no2$data, cutoff = CONLEY_CUTOFF,
      dl_prefix = "dl_mat", lat = "lat", lon = "lon", verbose = TRUE
    )
    conley_C_no2 <- vcov_conley_bam(
      model = modelC, data = pl_C_no2$data, cutoff = CONLEY_CUTOFF,
      dl_prefix = "dl_no2", lat = "lat", lon = "lon", verbose = TRUE
    )
    attr(modelC, "vcov_type") <- sprintf("Conley spatial HAC (cutoff = %g km)", CONLEY_CUTOFF)
  } else {
    conley_C_pm <- NULL; conley_C_no2 <- NULL
    attr(modelC, "vcov_type") <- "bam default (Bayesian posterior)"
  }

  lag_curveC_pm <- extract_lag_response_bam(
    model = modelC, lag_basis = pl_C_pm$lag_basis,
    dl_prefix = "dl_mat", lag_positions = pl_C_pm$lag_positions,
    scale_per = SCALE_PER, vcov_override = conley_C_pm
  )
  lag_curveC_no2 <- extract_lag_response_bam(
    model = modelC, lag_basis = pl_C_no2$lag_basis,
    dl_prefix = "dl_no2", lag_positions = pl_C_no2$lag_positions,
    scale_per = SCALE_PER, vcov_override = conley_C_no2
  )

  cumC_pm  <- attr(lag_curveC_pm,  "cumulative")
  cumC_no2 <- attr(lag_curveC_no2, "cumulative")
  avgC_pm  <- avg_from_cumulative(cumC_pm,  nrow(lag_curveC_pm))
  avgC_no2 <- avg_from_cumulative(cumC_no2, nrow(lag_curveC_no2))

  save_bam_diagnostics(modelC, pl_C_no2$data,
    file.path(run_dirs$results_dir, "diagnostics_stageC.rds"))
  attr(modelC, "train_start_date") <- ACTUAL_START_DATE
  attr(modelC, "train_end_date")   <- ACTUAL_END_DATE
  saveRDS(slim_bam_model(modelC),
    file.path(run_dirs$models_dir, "stageC_exceedance_no2_25.rds"))
  saveRDS(lag_curveC_pm,
    file.path(run_dirs$results_dir, "lag_response_stageC_pm25.rds"))
  saveRDS(lag_curveC_no2,
    file.path(run_dirs$results_dir, "lag_response_stageC_no2.rds"))

  extract_and_plot_climate_lag_response(
    model = modelC, cb_temp = cb_temp, cb_precip = cb_precip,
    scale_per_temp = SCALE_PER_TEMP, scale_per_precip = SCALE_PER_PRECIP,
    stage_label = "C", title_suffix = " (microregion)",
    results_dir = run_dirs$results_dir, plots_dir = run_dirs$plots_dir,
    file_suffix = "stageC"
  )
} else {
  log_msg("\nStage C skipped.")
}


# ==============================================================================
# 7. STAGE D: + NO2>40 (optional)
# ==============================================================================

if (run_stageD) {
  log_msg("\n============================================================")
  log_msg(sprintf("STAGE D (microregion): %s > %d + Climate + NO2 > %d",
    POLLUTANT_TYPE, THRESHOLD, NO2_THRESHOLD_D))
  log_msg("============================================================")

  pl_D_pm <- create_penalized_lag_block(
    data = stageB_data, lag_varnames = EXCEED_LAG_VARS,
    k = LAG_K, lag_range = LAG_RANGE, prefix = "dl_mat", verbose = FALSE
  )
  pl_D_no2 <- create_penalized_lag_block(
    data = pl_D_pm$data, lag_varnames = NO2_EXCEED_LAG_VARS_D,
    k = NO2_LAG_K, lag_range = LAG_RANGE, prefix = "dl_no2", verbose = TRUE
  )

  fe_terms <- c("code_municip", "state_year", "state_month")
  rhs_D <- paste(c("0 + dl_mat", "dl_no2", stageB_climate_covars, fe_terms),
    collapse = " + ")
  fml_D <- as.formula(sprintf("%s ~ %s + offset(log(population))", OUTCOME_VAR, rhs_D))

  paraPen_D <- c(
    list(
      dl_mat = list(as.matrix(pl_D_pm$penalty_S)),
      dl_no2 = list(as.matrix(pl_D_no2$penalty_S))
    ),
    stageB_climate_paraPen
  )

  log_msg("\nFitting Stage D model...")
  t0 <- Sys.time()
  bam_args_D <- list(
    formula = fml_D, data = pl_D_no2$data,
    family = poisson(link = "log"), method = "fREML",
    discrete = TRUE, nthreads = NTHREADS,
    drop.unused.levels = TRUE,
    control = gam.control(trace = TRUE),
    paraPen = paraPen_D
  )
  if (!is.null(pop_wts)) bam_args_D$weights <- pop_wts
  modelD <- do.call(bam, bam_args_D)
  attr(modelD, "elapsed_min") <-
    as.numeric(difftime(Sys.time(), t0, units = "mins"))

  if (!is.null(CONLEY_CUTOFF)) {
    conley_D_pm <- vcov_conley_bam(
      model = modelD, data = pl_D_no2$data, cutoff = CONLEY_CUTOFF,
      dl_prefix = "dl_mat", lat = "lat", lon = "lon", verbose = TRUE
    )
    conley_D_no2 <- vcov_conley_bam(
      model = modelD, data = pl_D_no2$data, cutoff = CONLEY_CUTOFF,
      dl_prefix = "dl_no2", lat = "lat", lon = "lon", verbose = TRUE
    )
    attr(modelD, "vcov_type") <- sprintf("Conley spatial HAC (cutoff = %g km)", CONLEY_CUTOFF)
  } else {
    conley_D_pm <- NULL; conley_D_no2 <- NULL
    attr(modelD, "vcov_type") <- "bam default (Bayesian posterior)"
  }

  lag_curveD_pm <- extract_lag_response_bam(
    model = modelD, lag_basis = pl_D_pm$lag_basis,
    dl_prefix = "dl_mat", lag_positions = pl_D_pm$lag_positions,
    scale_per = SCALE_PER, vcov_override = conley_D_pm
  )
  lag_curveD_no2 <- extract_lag_response_bam(
    model = modelD, lag_basis = pl_D_no2$lag_basis,
    dl_prefix = "dl_no2", lag_positions = pl_D_no2$lag_positions,
    scale_per = SCALE_PER, vcov_override = conley_D_no2
  )

  cumD_pm  <- attr(lag_curveD_pm,  "cumulative")
  cumD_no2 <- attr(lag_curveD_no2, "cumulative")
  avgD_pm  <- avg_from_cumulative(cumD_pm,  nrow(lag_curveD_pm))
  avgD_no2 <- avg_from_cumulative(cumD_no2, nrow(lag_curveD_no2))

  save_bam_diagnostics(modelD, pl_D_no2$data,
    file.path(run_dirs$results_dir, "diagnostics_stageD.rds"))
  attr(modelD, "train_start_date") <- ACTUAL_START_DATE
  attr(modelD, "train_end_date")   <- ACTUAL_END_DATE
  saveRDS(slim_bam_model(modelD),
    file.path(run_dirs$models_dir, "stageD_exceedance_no2_40.rds"))
  saveRDS(lag_curveD_pm,
    file.path(run_dirs$results_dir, "lag_response_stageD_pm25.rds"))
  saveRDS(lag_curveD_no2,
    file.path(run_dirs$results_dir, "lag_response_stageD_no2.rds"))

  extract_and_plot_climate_lag_response(
    model = modelD, cb_temp = cb_temp, cb_precip = cb_precip,
    scale_per_temp = SCALE_PER_TEMP, scale_per_precip = SCALE_PER_PRECIP,
    stage_label = "D", title_suffix = " (microregion)",
    results_dir = run_dirs$results_dir, plots_dir = run_dirs$plots_dir,
    file_suffix = "stageD"
  )
} else {
  log_msg("\nStage D skipped.")
}


# ==============================================================================
# 8. PRIMARY MODEL POINTER + CUMULATIVE SUMMARY
# ==============================================================================

if (run_stageB) {
  writeLines("stageB_exceedance_climate.rds",
    file.path(run_dirs$models_dir, "primary_model.txt"))
  saveRDS(lag_curveB, file.path(run_dirs$results_dir, "lag_response_primary.rds"))
} else if (RUN_STAGE_A) {
  writeLines("stageA_exceedance.rds",
    file.path(run_dirs$models_dir, "primary_model.txt"))
  saveRDS(lag_curveA, file.path(run_dirs$results_dir, "lag_response_primary.rds"))
}

make_summary_row <- function(stage, cum, avg) {
  data.frame(
    stage = stage,
    pct_change = cum$pct_change,
    pct_change_lower = cum$pct_change_lower,
    pct_change_upper = cum$pct_change_upper,
    rr = cum$rr, rr_lower = cum$rr_lower, rr_upper = cum$rr_upper,
    avg_pct_change = avg$pct_change,
    avg_pct_change_lower = avg$pct_change_lower,
    avg_pct_change_upper = avg$pct_change_upper,
    avg_rr = avg$rr, avg_rr_lower = avg$rr_lower, avg_rr_upper = avg$rr_upper
  )
}

cumulative_summary <- data.frame()
if (RUN_STAGE_A)  cumulative_summary <- dplyr::bind_rows(cumulative_summary, make_summary_row("A", cumA, avgA))
if (run_stageB)   cumulative_summary <- dplyr::bind_rows(cumulative_summary, make_summary_row("B", cumB, avgB))
if (run_stageC)   cumulative_summary <- dplyr::bind_rows(
  cumulative_summary,
  make_summary_row("C_PM25", cumC_pm, avgC_pm),
  make_summary_row(sprintf("C_NO2>%d", NO2_THRESHOLD_C), cumC_no2, avgC_no2)
)
if (run_stageD)   cumulative_summary <- dplyr::bind_rows(
  cumulative_summary,
  make_summary_row("D_PM25", cumD_pm, avgD_pm),
  make_summary_row(sprintf("D_NO2>%d", NO2_THRESHOLD_D), cumD_no2, avgD_no2)
)
saveRDS(cumulative_summary, file.path(run_dirs$results_dir, "cumulative_effects.rds"))


# ==============================================================================
# 9. WRITE LOG
# ==============================================================================

log_msg(sprintf("\nRun completed: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

log_lines <- c(
  log_lines, "",
  strrep("=", 60), "SUMMARY (MICROREGION FE)", strrep("=", 60),
  "",
  "--- USER CONFIGURATION ---",
  sprintf("  PM2.5 source:          %s", PM25_SOURCE),
  sprintf("  Spatial unit:          IBGE microregion (~558 units)"),
  sprintf("  Pollutant:             %s", POLLUTANT_TYPE),
  sprintf("  PM2.5 threshold:       %d", THRESHOLD),
  sprintf("  Lag range:             %d-%d months", MIN_LAG, MAX_LAG),
  sprintf("  Basis dimension (k):   PM2.5=%d, NO2=%d", LAG_K, NO2_LAG_K),
  sprintf("  Scale per:             %d high-exposure days", SCALE_PER),
  sprintf("  Conley cutoff:         %s", if (is.null(CONLEY_CUTOFF)) "NULL" else paste0(CONLEY_CUTOFF, " km")),
  sprintf("  Population weights:    %s", if (USE_POP_WEIGHTS) "YES" else "NO"),
  sprintf("  Additional covariates: %s", paste(ADDITIONAL_COVARS, collapse = ", ")),
  ""
)

if (run_stageB) {
  log_lines <- c(
    log_lines,
    sprintf("Stage B - AIC: %.1f | edf: %.2f/%d | elapsed: %.1f min",
      AIC(modelB),
      sum(modelB$edf[grepl("dl_mat", names(coef(modelB)))]),
      LAG_K, attr(modelB, "elapsed_min")),
    sprintf("Stage B cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
      SCALE_PER, THRESHOLD, cumB$pct_change,
      cumB$pct_change_lower, cumB$pct_change_upper),
    sprintf("Stage B avg monthly effect (per %d days >%d): %.3f%% [%.3f, %.3f]",
      SCALE_PER, THRESHOLD, avgB$pct_change,
      avgB$pct_change_lower, avgB$pct_change_upper)
  )
}

log_lines <- c(log_lines, "", "Files saved:",
  paste0("  ", list.files(run_dirs$run_dir, recursive = TRUE)))

writeLines(log_lines, log_path)

cat("\n==============================================================\n")
cat("DONE (microregion). Run ID:", run_dirs$run_id, "\n")
cat("Outputs:", run_dirs$run_dir, "\n")
cat("Log:", log_path, "\n")
cat("==============================================================\n")
disarm_run_cleanup(.cleanup_state)
