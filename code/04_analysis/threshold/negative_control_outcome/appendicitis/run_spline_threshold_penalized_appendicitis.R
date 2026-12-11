# ==============================================================================
# Project: TB air pollution — NEGATIVE CONTROL OUTCOME sensitivity analysis
# Author: Thi Mui Pham
# Title: RUN: Penalized Spline DLM, appendicitis outcome (NCO)
# ------------------------------------------------------------------------------
# Description:
# Negative-control-outcome (NCO) sensitivity check for the wildfire-PM2.5 -> TB
# notification analysis. Replaces the TB outcome with municipality-monthly
# counts of acute appendicitis hospitalizations (ICD-10 K35.x, SIH-RD via the
# microdatasus R package). Appendicitis is not mechanistically linked to
# wildfire PM2.5 via immunosuppression, so a null at the 10-12 month peak
# supports the TB causal interpretation; a non-null suggests residual
# environmental / time-varying confounding shared by both outcomes.
#
# Identical to the TB-outcome model in
#   code/04_analysis/threshold/01_spline_DLM/run_spline_threshold_penalized.R
# except for:
#   (i)   outcome variable: appendicitis_cases (joined onto the existing panel
#         at load time, NA -> 0 fill)
#   (ii)  ADDITIONAL_COVARS: drops prop_geneXpert (TB-specific diagnostic-test
#         coverage); pandemic_phase retained if INCLUDE_PANDEMIC_PHASE = TRUE
#   (iii) output base directory and plot titles
# Same MAX_LAG = 24, same threshold (25 ug/m3), same FE structure
# (code_municip + state_year + state_month), same all-cause population offset,
# same Conley HAC (300 km) hybrid vcov.
#
# Multi-stage approach (mirrors the TB run):
#   Stage A: Exceedance only - OPTIONAL, off by default
#   Stage B: Exceedance + temperature + precipitation
#   Stage C: Stage B + NO2 exceedance >25 (penalized P-spline over lag)
#   Stage D: Stage B + NO2 exceedance >40 (penalized P-spline over lag)
#
# Outputs (each run in its own timestamped folder):
#   {PANEL_RESULTS}/spline_dlm_threshold_penalized_appendicitis/
#   |__ {YYYYMMDD_HHMMSS}_penalized[_{suffix}]/
#       |__ README.txt
#       |__ models/
#       |__ results/
#       |__ plots/
#       |__ log/
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================

Sys.setenv(PM25_SOURCE = "GFED_fire")
PM25_SOURCE <- Sys.getenv("PM25_SOURCE")

source(here::here("00_config/init.R"))

# ==============================================================================
# USER CONFIGURATION — edit these before each run
# ==============================================================================

# --- Stage toggles ---
RUN_STAGE_A <- FALSE  # Stage A: exceedance only (no climate)
RUN_STAGE_C <- FALSE  # Stage C: Stage B + NO2 > NO2_THRESHOLD_C
RUN_STAGE_D <- FALSE  # Stage D: Stage B + NO2 > NO2_THRESHOLD_D

# --- Exposure definition ---
POLLUTANT_TYPE <- "PM2.5" # pollutant label (used in titles/docs)
THRESHOLD <- 25 # exceedance threshold (e.g., 15, 25, 35)
TYPE_CLEAN <- tolower(gsub("[^A-Za-z0-9]", "", POLLUTANT_TYPE)) # -> "pm25"

# --- NO2 configuration ---
NO2_THRESHOLD_C <- 25 # NO2 threshold for Stage C
NO2_THRESHOLD_D <- 40 # NO2 threshold for Stage D
NO2_LAG_K <- 8 # Basis dimension for NO2 penalized P-spline

# --- Model parameters ---
MAX_LAG <- 24
MIN_LAG <- 1 # First lag to include (set e.g. 7 to exclude lags 1-6)
LAG_K <- 8 # Basis dimension for penalized P-spline over lag index
SCALE_PER <- 14 # Per X additional high-exposure days
NTHREADS <- 1
TEMP_LAG_DF <- 3 # df for temperature cross-basis (unpenalized only)
PRECIP_LAG_DF <- 3 # df for precipitation cross-basis (unpenalized only)
# When TRUE, fit climate covariate as a penalized P-spline over the lag
# index (paraPen, smoothness via fREML) using basis dimension *_LAG_K.
# When FALSE, use the fixed-df natural-spline cross-basis (*_LAG_DF).
TEMP_PENALIZED   <- F
PRECIP_PENALIZED <- F
TEMP_LAG_K       <- 8 # P-spline basis dim for temperature (penalized only)
PRECIP_LAG_K     <- 8 # P-spline basis dim for precipitation (penalized only)
SCALE_PER_TEMP <- 5 # Display scale for temperature lag-response (per +5 C)
SCALE_PER_PRECIP <- 10 # Display scale for precipitation lag-response (per +10 mm)
CONLEY_CUTOFF <- 300 # Conley spatial SE cutoff in km (NULL = bam default)
# Set to NULL to use bam's default Bayesian posterior
# vcov (faster, but too narrow due to penalty shrinkage)
LAG_RANGE <- c(MIN_LAG, MAX_LAG)

# --- Population weighting ---
USE_POP_WEIGHTS <- FALSE # If TRUE, weight observations by normalized population

# --- Sample restrictions ---
# "full" : apply all clean_panel_data() filters (population, zero-frac,
#          PM2.5 coverage, lag completeness, reporting consistency).
# "none" : skip clean_panel_data(). Only drops the first MAX_LAG months per
#          municipality (lag incompleteness) and rows with NA lat/lon
#          (required for Conley SEs). Maximises sample size.
CLEAN_MODE <- "full"

# --- Covariates ---
# INCLUDE_PANDEMIC_PHASE = TRUE adds a 5-level pandemic-phase factor
# (pre_pandemic, wave1_ancestral, wave2_gamma, wave3_omicron, post_acute)
# as a covariate in the model. See add_pandemic_phase() for the date cutoffs.
INCLUDE_PANDEMIC_PHASE <- TRUE
# NCO override: drop prop_geneXpert (TB-specific diagnostic-test coverage,
# meaningless for appendicitis). Keep pandemic_phase since elective and
# non-elective hospitalizations were broadly affected by the pandemic.
ADDITIONAL_COVARS <- if (INCLUDE_PANDEMIC_PHASE) "state_pandemic_phase" else character(0)

# --- Outcome override (NCO) ---
# init.R sources 00_config/config.R which sets OUTCOME_VAR <- "total_cases".
# Override here so the formula picks up appendicitis_cases.
OUTCOME_VAR <- "appendicitis_cases"

# --- Per-run identification ---
# suffix:      appended to folder name
# description: free-text rationale saved as README.txt in the run folder
RUN_SUFFIX <- sprintf("exceed%d_k%d_lag%d_%d", THRESHOLD, LAG_K, MIN_LAG, MAX_LAG)
RUN_DESCRIPTION <- sprintf(
    "NCO (appendicitis) — Penalized P-spline DLM: %s > %d exceedance, k=%d, lag months %d-%d",
    POLLUTANT_TYPE, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG
)

cat("==============================================================\n")
cat(sprintf("NCO (APPENDICITIS) — PENALIZED SPLINE DLM: %s > %d EXCEEDANCE\n", POLLUTANT_TYPE, THRESHOLD))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY SETUP
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_appendicitis")
run_dirs <- create_run_output_dir(
    base_dir    = output_base,
    run_label   = "penalized",
    suffix      = RUN_SUFFIX,
    pandemic_phase = INCLUDE_PANDEMIC_PHASE,
    description = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(
    run_dirs$log_dir,
    paste0("spline_dlm_threshold_penalized_appendicitis_run_", run_timestamp, ".txt")
)
log_lines <- character()



# ==============================================================================
# 2. LOAD AND PREPARE DATA
# ==============================================================================
# Done before write_run_readme() so the recorded START_DATE / END_DATE
# reflect the *actual* date range bam will fit on (post warm-up slice and
# any cleaning), not just the configured filter window.

log_msg("Loading analysis data...")

# --- NCO data: prefer the pre-built appendicitis panel; else join counts --- #
# 12_prepare_appendicitis_nco_panel_data.R (CSV route) or
# 02_fetch_appendicitis_SIH.R (microdatasus route) write the canonical monthly
# series; the CSV route additionally writes a merged panel that already carries
# appendicitis_cases (coverage-aware) alongside every exposure/climate/lag/FE
# column. Prefer that panel; otherwise fall back to the GFED panel + the
# monthly series, applying the same coverage-aware fill at load time. Join key
# is the 6-digit integer code_municip used throughout the TB panel.
#
# COVERAGE (appendicitis-specific): SIH-RD counts begin in 2007-07, not 2003-01.
# Filling NA -> 0 *before* coverage would invent ~4.5 years of spurious
# zero-hospitalization months and bias the NCO, so the fill / sample is bounded
# below by the series' coverage_start.
appx_panel_file <- file.path(
    DATA_PROCESSED, "panel_regression_data",
    sprintf("brazil_appendicitis_pm25_%s_collapsed_analysis_data.rds", PM25_SOURCE)
)
appx_file <- file.path(DATA_PROCESSED, "SIH_RD", "appendicitis_municip_monthly.rds")

if (file.exists(appx_panel_file)) {
    log_msg(sprintf("Loading pre-built appendicitis panel: %s", basename(appx_panel_file)))
    analysis_data <- readRDS(appx_panel_file) %>%
        filter(date_month >= START_DATE & date_month <= END_DATE)
    if (!"appendicitis_cases" %in% names(analysis_data)) {
        stop("Appendicitis panel is missing appendicitis_cases; rebuild with 12_prepare_appendicitis_nco_panel_data.R.")
    }
    # Pre-built panel is coverage-aware: pre-coverage months carry NA. Drop them
    # so the analytic sample is exactly the SIH coverage window.
    n_pre <- sum(is.na(analysis_data$appendicitis_cases))
    analysis_data <- analysis_data %>% filter(!is.na(appendicitis_cases))
    log_msg(sprintf("Dropped %d pre-coverage (NA-outcome) muni-month rows.", n_pre))
} else {
    if (!file.exists(appx_file)) {
        stop(sprintf(paste0(
            "Neither the appendicitis panel (%s) nor the monthly series (%s) was found.\n",
            "Build the series first via the CSV route\n",
            "  code/02_data_processing/create_panel_data/12_prepare_appendicitis_nco_panel_data.R\n",
            "or the microdatasus route\n",
            "  code/02_data_processing/02_fetch_appendicitis_SIH.R"),
            basename(appx_panel_file), appx_file))
    }
    log_msg("Pre-built appendicitis panel not found; joining the monthly series onto the GFED panel.")
    analysis_data <- readRDS(file.path(
        DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA
    )) %>%
        filter(date_month >= START_DATE & date_month <= END_DATE)

    appx <- readRDS(appx_file)
    appx$code_municip <- as.integer(appx$code_municip)
    coverage_start <- attr(appx, "coverage_start")
    if (is.null(coverage_start)) coverage_start <- min(appx$date_month, na.rm = TRUE)
    log_msg(sprintf("Appendicitis SIH coverage starts %s; restricting outcome window accordingly.",
                    as.character(coverage_start)))

    analysis_data$code_municip <- as.integer(as.character(analysis_data$code_municip))
    analysis_data <- analysis_data %>%
        filter(date_month >= coverage_start) %>%
        left_join(appx, by = c("code_municip", "date_month")) %>%
        mutate(appendicitis_cases = tidyr::replace_na(as.integer(appendicitis_cases), 0L))
}
log_msg(sprintf(
    "Appendicitis outcome: %d (muni, month) rows had non-zero counts (out of %d total).",
    sum(analysis_data$appendicitis_cases > 0), nrow(analysis_data)
))

if (CLEAN_MODE == "full") {
    log_msg("Applying clean_panel_data() — full sample restrictions.")
    cleaned_result <- clean_panel_data(
        data = analysis_data,
        min_population = 1000,
        max_zero_frac = 1.0,
        min_pm25_coverage = 0.5,
        max_lag = 18,
        require_full_panel = TRUE,
        analysis_start_year = 2004
    )
    analysis_df <- cleaned_result$data
} else {
    log_msg("CLEAN_MODE = 'none': dropping first MAX_LAG months per muni + NA lat/lon only.")
    n_before <- nrow(analysis_data)
    analysis_df <- analysis_data %>%
        group_by(code_municip) %>%
        arrange(date_month, .by_group = TRUE) %>%
        slice(-(1:MAX_LAG)) %>%
        ungroup() %>%
        filter(!is.na(lat), !is.na(lon))
    log_msg(sprintf("  %d -> %d rows (dropped %d)",
        n_before, nrow(analysis_df), n_before - nrow(analysis_df)))
}

# Actual fit window: the rows bam will see after CLEAN_MODE processing.
ACTUAL_START_DATE <- as.Date(min(analysis_df$date_month))
ACTUAL_END_DATE   <- as.Date(max(analysis_df$date_month))

write_run_readme(
    run_dir     = run_dirs$run_dir,
    script_name = "run_spline_threshold_penalized_appendicitis.R",
    description = RUN_DESCRIPTION,
    params = list(
        "PM25_SOURCE"       = PM25_SOURCE,
        "POLLUTANT_TYPE"    = POLLUTANT_TYPE,
        "THRESHOLD"         = THRESHOLD,
        "MIN_LAG"           = MIN_LAG,
        "MAX_LAG"           = MAX_LAG,
        "LAG_K"             = LAG_K,
        "SCALE_PER"         = SCALE_PER,
        "NO2_THRESHOLD_C"   = NO2_THRESHOLD_C,
        "NO2_THRESHOLD_D"   = NO2_THRESHOLD_D,
        "NO2_LAG_K"         = NO2_LAG_K,
        "TEMP_LAG_DF"       = TEMP_LAG_DF,
        "PRECIP_LAG_DF"     = PRECIP_LAG_DF,
        "TEMP_PENALIZED"    = TEMP_PENALIZED,
        "PRECIP_PENALIZED"  = PRECIP_PENALIZED,
        "TEMP_LAG_K"        = TEMP_LAG_K,
        "PRECIP_LAG_K"      = PRECIP_LAG_K,
        "CONLEY_CUTOFF"     = CONLEY_CUTOFF,
        "NTHREADS"          = NTHREADS,
        "CLEAN_MODE"        = CLEAN_MODE,
        "USE_POP_WEIGHTS"   = USE_POP_WEIGHTS,
        "ADDITIONAL_COVARS" = ADDITIONAL_COVARS,
        "RUN_STAGE_A"       = RUN_STAGE_A,
        "RUN_STAGE_C"       = RUN_STAGE_C,
        "RUN_STAGE_D"       = RUN_STAGE_D,
        "OUTCOME_VAR"       = OUTCOME_VAR,
        "START_DATE"        = as.character(ACTUAL_START_DATE),
        "END_DATE"          = as.character(ACTUAL_END_DATE),
        "CONFIGURED_START_DATE" = as.character(START_DATE),
        "CONFIGURED_END_DATE"   = as.character(END_DATE)
    ),
    sections = list(
        "Model structure" = c(
            "Stage A: PM2.5 exceedance only (optional)",
            "Stage B: PM2.5 exceedance + temperature + precipitation",
            sprintf("Stage C: Stage B + NO2 exceedance >%d", NO2_THRESHOLD_C),
            sprintf("Stage D: Stage B + NO2 exceedance >%d", NO2_THRESHOLD_D),
            "Fitting engine: bam(fREML) with paraPen (penalized P-spline)",
            "Fixed effects: code_municip, state_year, state_month",
            "Outcome (NCO): appendicitis_cases ~ offset(log(population)), Poisson log-link"
        )
    )
)

append_run_readme_section(run_dirs$run_dir, "Data extent (observed)",
    summarize_data_extent(analysis_df))

log_msg(sprintf("Data: %d rows x %d cols", nrow(analysis_df), ncol(analysis_df)))
log_msg(sprintf("Municipalities: %d", n_distinct(analysis_df$code_municip)))

# Ensure factor columns for fixed effects
analysis_df <- prepare_bam_factors(analysis_df)

# Optional: pandemic-phase factor covariate (controlled by INCLUDE_PANDEMIC_PHASE)
if (INCLUDE_PANDEMIC_PHASE) {
    analysis_df <- add_pandemic_phase(analysis_df)
    log_msg(sprintf(
        "Pandemic phase levels: %s (n per level: %s)",
        paste(levels(analysis_df$pandemic_phase), collapse = ", "),
        paste(as.integer(table(analysis_df$pandemic_phase)), collapse = ", ")
    ))
}

# Population weights (normalized to avoid scale issues)
pop_wts <- if (USE_POP_WEIGHTS) analysis_df$population / mean(analysis_df$population) else NULL
if (USE_POP_WEIGHTS) log_msg("Population weighting: ENABLED")

log_msg(sprintf(
    "FE levels — municipality: %d | state-year: %d | state-month: %d",
    nlevels(analysis_df$code_municip),
    nlevels(analysis_df$state_year),
    nlevels(analysis_df$state_month)
))


# ==============================================================================
# 3. DERIVED CONFIGURATION (from user parameters above)
# ==============================================================================

# Pre-existing lag variable names (full set — lag_range subsets internally)
# Pattern: {type_clean}_exceed{threshold}_dist_lag{k}mo (from create_exceedance_lags distributed mode)
EXCEED_LAG_VARS <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo")
TEMP_LAG_VARS <- paste0("avg_temp_mean_lag", 1:MAX_LAG, "mo")
PRECIP_LAG_VARS <- paste0("avg_precip_mean_lag", 1:MAX_LAG, "mo")

# NO2 exceedance lag variable names
NO2_EXCEED_LAG_VARS_C <- paste0("no2_exceed", NO2_THRESHOLD_C, "_dist_lag", 1:MAX_LAG, "mo")
NO2_EXCEED_LAG_VARS_D <- paste0("no2_exceed", NO2_THRESHOLD_D, "_dist_lag", 1:MAX_LAG, "mo")

stopifnot(all(EXCEED_LAG_VARS %in% names(analysis_df)))

log_msg(sprintf(
    "Config: threshold=%d, max_lag=%d, min_lag=%d, k=%d, scale_per=%d, nthreads=%d",
    THRESHOLD, MAX_LAG, MIN_LAG, LAG_K, SCALE_PER, NTHREADS
))
log_msg(sprintf(
    "Exceedance lags: %s ... %s (using lags %d-%d)",
    EXCEED_LAG_VARS[1], EXCEED_LAG_VARS[MAX_LAG], MIN_LAG, MAX_LAG
))

# Stage B requires both temperature and precipitation lag variables
run_stageB <- all(TEMP_LAG_VARS %in% names(analysis_df)) &&
    all(PRECIP_LAG_VARS %in% names(analysis_df))
if (run_stageB) {
    log_msg(sprintf("Temp lags:   %s ... %s", TEMP_LAG_VARS[1], TEMP_LAG_VARS[MAX_LAG]))
    log_msg(sprintf("Precip lags: %s ... %s", PRECIP_LAG_VARS[1], PRECIP_LAG_VARS[MAX_LAG]))
} else {
    log_msg("Temperature and/or precipitation lag variables missing — Stage B will be skipped")
}

# Stage C/D require NO2 exceedance lag variables AND the user toggle to be on
run_stageC <- RUN_STAGE_C && all(NO2_EXCEED_LAG_VARS_C %in% names(analysis_df)) && run_stageB
run_stageD <- RUN_STAGE_D && all(NO2_EXCEED_LAG_VARS_D %in% names(analysis_df)) && run_stageB

if (run_stageC) {
    log_msg(sprintf(
        "NO2 >%d lags: %s ... %s", NO2_THRESHOLD_C,
        NO2_EXCEED_LAG_VARS_C[1], NO2_EXCEED_LAG_VARS_C[MAX_LAG]
    ))
} else {
    log_msg(sprintf("NO2 >%d exceedance lags missing or Stage B unavailable — Stage C will be skipped", NO2_THRESHOLD_C))
}
if (run_stageD) {
    log_msg(sprintf(
        "NO2 >%d lags: %s ... %s", NO2_THRESHOLD_D,
        NO2_EXCEED_LAG_VARS_D[1], NO2_EXCEED_LAG_VARS_D[MAX_LAG]
    ))
} else {
    log_msg(sprintf("NO2 >%d exceedance lags missing or Stage B unavailable — Stage D will be skipped", NO2_THRESHOLD_D))
}


# plot_stage_comparison() lives in 01_functions/DLNM_postfit_helpers.R


# ==============================================================================
# 4. STAGE A: EXCEEDANCE ONLY (optional)
# ==============================================================================

if (RUN_STAGE_A) {
    log_msg("\n============================================================")
    log_msg(sprintf("STAGE A: %s > %d exceedance only (penalized P-spline over lag)", POLLUTANT_TYPE, THRESHOLD))
    log_msg("============================================================")

    # Create penalized lag block
    pl <- create_penalized_lag_block(
        data         = analysis_df,
        lag_varnames = EXCEED_LAG_VARS,
        k            = LAG_K,
        lag_range    = LAG_RANGE,
        prefix       = "dl_mat",
        verbose      = TRUE
    )

    # Fit via bam
    log_msg("\nFitting Stage A model...")
    modelA <- fit_dlm(
        data = pl$data,
        mode = "penalized_ps",
        dl_prefix = pl$dl_prefix,
        penalty_S = pl$penalty_S,
        dl_k = pl$dl_k,
        outcome_var = OUTCOME_VAR,
        covar_terms = ADDITIONAL_COVARS,
        conley_cutoff = CONLEY_CUTOFF,
        conley_lat = "lat",
        conley_lon = "lon",
        nthreads = NTHREADS,
        pop_weights = pop_wts,
        verbose = TRUE
    )

    # Extract lag-response
    lag_curveA <- extract_lag_response_bam(
        model         = modelA,
        lag_basis     = pl$lag_basis,
        cb_names      = NULL,
        dl_prefix     = pl$dl_prefix,
        lag_positions = pl$lag_positions,
        scale_per     = SCALE_PER,
        vcov_override = attr(modelA, "conley_vcov")
    )

    cumA <- attr(lag_curveA, "cumulative")
    avgA <- avg_from_cumulative(cumA, nrow(lag_curveA))
    log_msg(sprintf(
        "Stage A cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
        SCALE_PER, THRESHOLD, cumA$pct_change, cumA$pct_change_lower, cumA$pct_change_upper
    ))
    log_msg(sprintf(
        "Stage A avg monthly effect (per %d days >%d): %.3f%% [%.3f, %.3f]",
        SCALE_PER, THRESHOLD, avgA$pct_change, avgA$pct_change_lower, avgA$pct_change_upper
    ))

    save_bam_diagnostics(modelA, pl$data,
        file.path(run_dirs$results_dir, "diagnostics_stageA.rds"))
    attr(modelA, "train_start_date") <- ACTUAL_START_DATE
    attr(modelA, "train_end_date")   <- ACTUAL_END_DATE
    saveRDS(slim_bam_model(modelA), file.path(run_dirs$models_dir, "stageA_exceedance.rds"))
    saveRDS(lag_curveA, file.path(run_dirs$results_dir, "lag_response_stageA.rds"))

    # Store basis for plotting
    exceed_basis <- pl$lag_basis

    # --- Plot Stage A ---
    edf_exceed <- sum(modelA$edf[grepl("dl_mat", names(coef(modelA)))])
    p_stageA <- plot_lag_response_bam(
        lag_curveA,
        y_scale = "pct_change",
        color = COLOR_PRIMARY,
        ylab = sprintf("%% change in appendicitis hospitalization rate\nper %d additional high-exposure days", SCALE_PER),
        title = bquote("Lag-Response:" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~ "exceedance" %->% "appendicitis (penalized, no climate)")
    )
    ggsave(file.path(run_dirs$plots_dir, "lag_response_stageA.pdf"),
        p_stageA,
        width = 8, height = 5, dpi = 300
    )
    log_msg("✓ Stage A lag-response plot saved")
} else {
    log_msg("\nStage A skipped (RUN_STAGE_A = FALSE).")
}


# ==============================================================================
# 5. STAGE B: EXCEEDANCE + TEMPERATURE + PRECIPITATION
# ==============================================================================

if (run_stageB) {
    log_msg("\n============================================================")
    log_msg(sprintf("STAGE B: %s > %d exceedance + Temperature + Precipitation", POLLUTANT_TYPE, THRESHOLD))
    log_msg(sprintf("  Climate: temp %s, precip %s",
        ifelse(TEMP_PENALIZED, sprintf("penalized P-spline (k=%d)", TEMP_LAG_K),
                                sprintf("unpenalized ns (df=%d)", TEMP_LAG_DF)),
        ifelse(PRECIP_PENALIZED, sprintf("penalized P-spline (k=%d)", PRECIP_LAG_K),
                                  sprintf("unpenalized ns (df=%d)", PRECIP_LAG_DF))))
    log_msg("============================================================")

    # Exceedance penalized lag block (recreate on analysis_df)
    pl_B <- create_penalized_lag_block(
        data         = analysis_df,
        lag_varnames = EXCEED_LAG_VARS,
        k            = LAG_K,
        lag_range    = LAG_RANGE,
        prefix       = "dl_mat",
        verbose      = FALSE
    )

    # Temperature: penalized P-spline OR unpenalized cross-basis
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

    # Precipitation: penalized P-spline OR unpenalized cross-basis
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

    # --- Build formula + paraPen dynamically ---
    # Penalized blocks contribute a single matrix term to the RHS and a
    # penalty matrix to paraPen; unpenalized cross-bases contribute their
    # cb_b1...cb_bk scalar columns and no paraPen entry.
    rhs_terms_B <- c(
        "0 + dl_mat",
        if (TEMP_PENALIZED)   "temp_cb"   else cb_temp$cb_names,
        if (PRECIP_PENALIZED) "precip_cb" else cb_precip$cb_names,
        ADDITIONAL_COVARS,
        c("code_municip", "state_year", "state_month")
    )
    fml_B <- as.formula(sprintf("%s ~ %s + offset(log(population))",
        OUTCOME_VAR, paste(rhs_terms_B, collapse = " + ")))

    paraPen_B <- list(dl_mat = list(as.matrix(pl_B$penalty_S)))
    if (TEMP_PENALIZED)   paraPen_B$temp_cb   <- list(as.matrix(cb_temp$penalty_S))
    if (PRECIP_PENALIZED) paraPen_B$precip_cb <- list(as.matrix(cb_precip$penalty_S))

    log_msg("\nFitting Stage B model...")
    t0 <- Sys.time()
    bam_args_B <- list(
        formula  = fml_B,
        data     = cb_precip$data,
        family   = poisson(link = "log"),
        method   = "fREML",
        discrete = TRUE,
        nthreads = NTHREADS,
        drop.unused.levels = TRUE,
        control  = gam.control(trace = TRUE),
        paraPen  = paraPen_B
    )
    if (!is.null(pop_wts)) bam_args_B$weights <- pop_wts
    modelB <- do.call(bam, bam_args_B)
    elapsed_B <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    attr(modelB, "elapsed_min") <- elapsed_B

    # Conley vcov for the PM2.5 block (the exposure of interest)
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

    # Attach metadata the rest of the pipeline expects (set by fit_dlm previously).
    attr(modelB, "model_type")    <- "bam_penalized_lag"
    attr(modelB, "fit_date")      <- Sys.Date()
    attr(modelB, "mode")          <- "penalized_ps"
    attr(modelB, "dl_prefix")     <- pl_B$dl_prefix
    attr(modelB, "dl_k")          <- pl_B$dl_k
    attr(modelB, "lag_basis")     <- pl_B$lag_basis
    attr(modelB, "lag_positions") <- pl_B$lag_positions
    attr(modelB, "lag_varnames")  <- pl_B$lag_varnames

    lag_curveB <- extract_lag_response_bam(
        model         = modelB,
        lag_basis     = pl_B$lag_basis,
        cb_names      = NULL,
        dl_prefix     = pl_B$dl_prefix,
        lag_positions = pl_B$lag_positions,
        scale_per     = SCALE_PER,
        vcov_override = attr(modelB, "conley_vcov")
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
    saveRDS(slim_bam_model(modelB), file.path(run_dirs$models_dir, "stageB_exceedance_climate.rds"))
    saveRDS(lag_curveB, file.path(run_dirs$results_dir, "lag_response_stageB.rds"))

    # --- Climate (temperature + precipitation) lag-response ---
    extract_and_plot_climate_lag_response(
        model            = modelB,
        cb_temp          = cb_temp,
        cb_precip        = cb_precip,
        scale_per_temp   = SCALE_PER_TEMP,
        scale_per_precip = SCALE_PER_PRECIP,
        stage_label      = "B",
        title_suffix     = "",
        results_dir      = run_dirs$results_dir,
        plots_dir        = run_dirs$plots_dir,
        file_suffix      = "stageB"
    )

    # Keep a reference to Stage B data for stages C/D.
    # stageB_climate_covars holds the formula RHS terms for climate +
    # adjustment covariates; when a climate variable is penalized it
    # appears as the single matrix term ("temp_cb" / "precip_cb") rather
    # than its expanded cb_b1...cb_bk columns.
    # stageB_climate_paraPen holds the paraPen entries that Stage C/D must
    # carry over so the climate penalties remain active.
    stageB_data <- cb_precip$data
    stageB_climate_covars <- c(
        if (TEMP_PENALIZED)   "temp_cb"   else cb_temp$cb_names,
        if (PRECIP_PENALIZED) "precip_cb" else cb_precip$cb_names,
        ADDITIONAL_COVARS
    )
    stageB_climate_paraPen <- list()
    if (TEMP_PENALIZED)   stageB_climate_paraPen$temp_cb   <- list(as.matrix(cb_temp$penalty_S))
    if (PRECIP_PENALIZED) stageB_climate_paraPen$precip_cb <- list(as.matrix(cb_precip$penalty_S))

    # --- Plot Stage B ---
    edf_exceed_B <- sum(modelB$edf[grepl("dl_mat", names(coef(modelB)))])
    p_stageB <- plot_lag_response_bam(
        lag_curveB,
        y_scale = "pct_change",
        color = COLOR_PRIMARY,
        ylab = sprintf("%% change in appendicitis hospitalization rate\nper %d additional high-exposure days", SCALE_PER),
        title = bquote("Lag-Response:" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~ "exceedance" %->% "appendicitis (penalized, climate adjusted)")
    )
    ggsave(file.path(run_dirs$plots_dir, "lag_response_stageB.pdf"),
        p_stageB,
        width = 8, height = 5, dpi = 300
    )
    log_msg("✓ Stage B lag-response plot saved")

    # --- Plot A vs B (if Stage A was run) ---
    if (RUN_STAGE_A) {
        p_AvsB <- plot_stage_comparison(
            lag_curveA, lag_curveB,
            "A: Exceedance only", "B: + temp + precip",
            sprintf("Effect of Climate Adjustment: %s > %d Exceedance", POLLUTANT_TYPE, THRESHOLD),
            sprintf(
                "bam, paraPen (k=%d) | edf: A=%.1f, B=%.1f | 95%% CI",
                LAG_K, edf_exceed, edf_exceed_B
            )
        )
        ggsave(file.path(run_dirs$plots_dir, "lag_response_stageA_vs_B.pdf"),
            p_AvsB,
            width = 9, height = 5.5, dpi = 300
        )
        log_msg("✓ Stage A vs B comparison plot saved")
    }
} else {
    log_msg("\nStage B skipped: climate lag variables not available.")
}


# ==============================================================================
# 6. STAGE C: EXCEEDANCE + CLIMATE + NO2 > 25
# ==============================================================================

if (run_stageC) {
    log_msg("\n============================================================")
    log_msg(sprintf("STAGE C: %s > %d + Climate + NO2 > %d", POLLUTANT_TYPE, THRESHOLD, NO2_THRESHOLD_C))
    log_msg("============================================================")

    # PM2.5 penalized lag block (same as B)
    pl_C_pm <- create_penalized_lag_block(
        data         = stageB_data,
        lag_varnames = EXCEED_LAG_VARS,
        k            = LAG_K,
        lag_range    = LAG_RANGE,
        prefix       = "dl_mat",
        verbose      = FALSE
    )

    # NO2 penalized lag block (separate prefix)
    pl_C_no2 <- create_penalized_lag_block(
        data         = pl_C_pm$data,
        lag_varnames = NO2_EXCEED_LAG_VARS_C,
        k            = NO2_LAG_K,
        lag_range    = LAG_RANGE,
        prefix       = "dl_no2",
        verbose      = TRUE
    )

    # Build bam formula with two penalized blocks
    fe_terms <- c("code_municip", "state_year", "state_month")
    rhs_C <- paste(c(
        "0 + dl_mat", "dl_no2",
        stageB_climate_covars, fe_terms
    ), collapse = " + ")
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
        formula = fml_C,
        data = pl_C_no2$data,
        family = poisson(link = "log"),
        method = "fREML",
        discrete = TRUE,
        nthreads = NTHREADS,
        drop.unused.levels = TRUE,
        control = gam.control(trace = TRUE),
        paraPen = paraPen_C
    )
    if (!is.null(pop_wts)) bam_args_C$weights <- pop_wts
    modelC <- do.call(bam, bam_args_C)
    elapsed_C <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    attr(modelC, "elapsed_min") <- elapsed_C

    # Conley vcov for PM2.5 block
    if (!is.null(CONLEY_CUTOFF)) {
        conley_C_pm <- vcov_conley_bam(
            model = modelC, data = pl_C_no2$data,
            cutoff = CONLEY_CUTOFF, dl_prefix = "dl_mat",
            lat = "lat", lon = "lon", verbose = TRUE
        )
        conley_C_no2 <- vcov_conley_bam(
            model = modelC, data = pl_C_no2$data,
            cutoff = CONLEY_CUTOFF, dl_prefix = "dl_no2",
            lat = "lat", lon = "lon", verbose = TRUE
        )
        attr(modelC, "vcov_type") <- sprintf("Conley spatial HAC (cutoff = %g km)", CONLEY_CUTOFF)
    } else {
        conley_C_pm <- NULL
        conley_C_no2 <- NULL
        attr(modelC, "vcov_type") <- "bam default (Bayesian posterior)"
    }

    # Extract PM2.5 lag-response
    lag_curveC_pm <- extract_lag_response_bam(
        model = modelC, lag_basis = pl_C_pm$lag_basis,
        dl_prefix = "dl_mat", lag_positions = pl_C_pm$lag_positions,
        scale_per = SCALE_PER, vcov_override = conley_C_pm
    )
    cumC_pm <- attr(lag_curveC_pm, "cumulative")
    avgC_pm <- avg_from_cumulative(cumC_pm, nrow(lag_curveC_pm))
    log_msg(sprintf(
        "Stage C PM2.5 cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
        SCALE_PER, THRESHOLD, cumC_pm$pct_change, cumC_pm$pct_change_lower, cumC_pm$pct_change_upper
    ))
    log_msg(sprintf(
        "Stage C PM2.5 avg monthly effect (per %d days >%d): %.3f%% [%.3f, %.3f]",
        SCALE_PER, THRESHOLD, avgC_pm$pct_change, avgC_pm$pct_change_lower, avgC_pm$pct_change_upper
    ))

    # Extract NO2 lag-response
    lag_curveC_no2 <- extract_lag_response_bam(
        model = modelC, lag_basis = pl_C_no2$lag_basis,
        dl_prefix = "dl_no2", lag_positions = pl_C_no2$lag_positions,
        scale_per = SCALE_PER, vcov_override = conley_C_no2
    )
    cumC_no2 <- attr(lag_curveC_no2, "cumulative")
    avgC_no2 <- avg_from_cumulative(cumC_no2, nrow(lag_curveC_no2))
    log_msg(sprintf(
        "Stage C NO2>%d cumulative (per %d days): %.3f%% [%.3f, %.3f]",
        NO2_THRESHOLD_C, SCALE_PER, cumC_no2$pct_change, cumC_no2$pct_change_lower, cumC_no2$pct_change_upper
    ))
    log_msg(sprintf(
        "Stage C NO2>%d avg monthly effect (per %d days): %.3f%% [%.3f, %.3f]",
        NO2_THRESHOLD_C, SCALE_PER, avgC_no2$pct_change, avgC_no2$pct_change_lower, avgC_no2$pct_change_upper
    ))

    save_bam_diagnostics(modelC, pl_C_no2$data,
        file.path(run_dirs$results_dir, "diagnostics_stageC.rds"))
    attr(modelC, "train_start_date") <- ACTUAL_START_DATE
    attr(modelC, "train_end_date")   <- ACTUAL_END_DATE
    saveRDS(slim_bam_model(modelC), file.path(run_dirs$models_dir, "stageC_exceedance_no2_25.rds"))
    saveRDS(lag_curveC_pm, file.path(run_dirs$results_dir, "lag_response_stageC_pm25.rds"))
    saveRDS(lag_curveC_no2, file.path(run_dirs$results_dir, "lag_response_stageC_no2.rds"))

    # --- Climate (temperature + precipitation) lag-response ---
    extract_and_plot_climate_lag_response(
        model            = modelC,
        cb_temp          = cb_temp,
        cb_precip        = cb_precip,
        scale_per_temp   = SCALE_PER_TEMP,
        scale_per_precip = SCALE_PER_PRECIP,
        stage_label      = "C",
        title_suffix     = "",
        results_dir      = run_dirs$results_dir,
        plots_dir        = run_dirs$plots_dir,
        file_suffix      = "stageC"
    )

    # --- Plot Stage C: NO2 lag-response ---
    p_stageC_no2 <- plot_lag_response_bam(
        lag_curveC_no2,
        y_scale = "pct_change",
        color = "#2166AC",
        ylab = sprintf("%% change in appendicitis hospitalization rate\nper %d additional high-exposure days", SCALE_PER),
        title = bquote("Lag-Response: NO2 >" ~ .(NO2_THRESHOLD_C) ~ "exceedance" %->% "appendicitis")
    )
    ggsave(file.path(run_dirs$plots_dir, "lag_response_stageC_no2.pdf"),
        p_stageC_no2,
        width = 8, height = 5, dpi = 300
    )
    log_msg("✓ Stage C NO2 lag-response plot saved")

    # --- Plot B vs C: PM2.5 comparison ---
    edf_pm_C <- sum(modelC$edf[grepl("dl_mat", names(coef(modelC)))])
    p_BvsC <- plot_stage_comparison(
        lag_curveB, lag_curveC_pm,
        "B: PM2.5 + climate", sprintf("C: + NO2 >%d", NO2_THRESHOLD_C),
        sprintf("Effect of Adding NO2 >%d: PM2.5 > %d Exceedance", NO2_THRESHOLD_C, THRESHOLD),
        sprintf(
            "PM2.5 lag-response | edf: B=%.1f, C=%.1f | 95%% CI",
            edf_exceed_B, edf_pm_C
        )
    )
    ggsave(file.path(run_dirs$plots_dir, "lag_response_stageB_vs_C.pdf"),
        p_BvsC,
        width = 9, height = 5.5, dpi = 300
    )
    log_msg("✓ Stage B vs C comparison plot saved")
} else {
    log_msg("\nStage C skipped: NO2 exceedance lag variables not available or Stage B unavailable.")
}


# ==============================================================================
# 7. STAGE D: EXCEEDANCE + CLIMATE + NO2 > 40
# ==============================================================================

if (run_stageD) {
    log_msg("\n============================================================")
    log_msg(sprintf("STAGE D: %s > %d + Climate + NO2 > %d", POLLUTANT_TYPE, THRESHOLD, NO2_THRESHOLD_D))
    log_msg("============================================================")

    # PM2.5 penalized lag block (same as B)
    pl_D_pm <- create_penalized_lag_block(
        data         = stageB_data,
        lag_varnames = EXCEED_LAG_VARS,
        k            = LAG_K,
        lag_range    = LAG_RANGE,
        prefix       = "dl_mat",
        verbose      = FALSE
    )

    # NO2 penalized lag block (separate prefix)
    pl_D_no2 <- create_penalized_lag_block(
        data         = pl_D_pm$data,
        lag_varnames = NO2_EXCEED_LAG_VARS_D,
        k            = NO2_LAG_K,
        lag_range    = LAG_RANGE,
        prefix       = "dl_no2",
        verbose      = TRUE
    )

    # Build bam formula with two penalized blocks
    rhs_D <- paste(c(
        "0 + dl_mat", "dl_no2",
        stageB_climate_covars, fe_terms
    ), collapse = " + ")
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
        formula = fml_D,
        data = pl_D_no2$data,
        family = poisson(link = "log"),
        method = "fREML",
        discrete = TRUE,
        nthreads = NTHREADS,
        drop.unused.levels = TRUE,
        control = gam.control(trace = TRUE),
        paraPen = paraPen_D
    )
    if (!is.null(pop_wts)) bam_args_D$weights <- pop_wts
    modelD <- do.call(bam, bam_args_D)
    elapsed_D <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    attr(modelD, "elapsed_min") <- elapsed_D

    # Conley vcov for each block
    if (!is.null(CONLEY_CUTOFF)) {
        conley_D_pm <- vcov_conley_bam(
            model = modelD, data = pl_D_no2$data,
            cutoff = CONLEY_CUTOFF, dl_prefix = "dl_mat",
            lat = "lat", lon = "lon", verbose = TRUE
        )
        conley_D_no2 <- vcov_conley_bam(
            model = modelD, data = pl_D_no2$data,
            cutoff = CONLEY_CUTOFF, dl_prefix = "dl_no2",
            lat = "lat", lon = "lon", verbose = TRUE
        )
        attr(modelD, "vcov_type") <- sprintf("Conley spatial HAC (cutoff = %g km)", CONLEY_CUTOFF)
    } else {
        conley_D_pm <- NULL
        conley_D_no2 <- NULL
        attr(modelD, "vcov_type") <- "bam default (Bayesian posterior)"
    }

    # Extract PM2.5 lag-response
    lag_curveD_pm <- extract_lag_response_bam(
        model = modelD, lag_basis = pl_D_pm$lag_basis,
        dl_prefix = "dl_mat", lag_positions = pl_D_pm$lag_positions,
        scale_per = SCALE_PER, vcov_override = conley_D_pm
    )
    cumD_pm <- attr(lag_curveD_pm, "cumulative")
    avgD_pm <- avg_from_cumulative(cumD_pm, nrow(lag_curveD_pm))
    log_msg(sprintf(
        "Stage D PM2.5 cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
        SCALE_PER, THRESHOLD, cumD_pm$pct_change, cumD_pm$pct_change_lower, cumD_pm$pct_change_upper
    ))
    log_msg(sprintf(
        "Stage D PM2.5 avg monthly effect (per %d days >%d): %.3f%% [%.3f, %.3f]",
        SCALE_PER, THRESHOLD, avgD_pm$pct_change, avgD_pm$pct_change_lower, avgD_pm$pct_change_upper
    ))

    # Extract NO2 lag-response
    lag_curveD_no2 <- extract_lag_response_bam(
        model = modelD, lag_basis = pl_D_no2$lag_basis,
        dl_prefix = "dl_no2", lag_positions = pl_D_no2$lag_positions,
        scale_per = SCALE_PER, vcov_override = conley_D_no2
    )
    cumD_no2 <- attr(lag_curveD_no2, "cumulative")
    avgD_no2 <- avg_from_cumulative(cumD_no2, nrow(lag_curveD_no2))
    log_msg(sprintf(
        "Stage D NO2>%d cumulative (per %d days): %.3f%% [%.3f, %.3f]",
        NO2_THRESHOLD_D, SCALE_PER, cumD_no2$pct_change, cumD_no2$pct_change_lower, cumD_no2$pct_change_upper
    ))
    log_msg(sprintf(
        "Stage D NO2>%d avg monthly effect (per %d days): %.3f%% [%.3f, %.3f]",
        NO2_THRESHOLD_D, SCALE_PER, avgD_no2$pct_change, avgD_no2$pct_change_lower, avgD_no2$pct_change_upper
    ))

    save_bam_diagnostics(modelD, pl_D_no2$data,
        file.path(run_dirs$results_dir, "diagnostics_stageD.rds"))
    attr(modelD, "train_start_date") <- ACTUAL_START_DATE
    attr(modelD, "train_end_date")   <- ACTUAL_END_DATE
    saveRDS(slim_bam_model(modelD), file.path(run_dirs$models_dir, "stageD_exceedance_no2_40.rds"))
    saveRDS(lag_curveD_pm, file.path(run_dirs$results_dir, "lag_response_stageD_pm25.rds"))
    saveRDS(lag_curveD_no2, file.path(run_dirs$results_dir, "lag_response_stageD_no2.rds"))

    # --- Climate (temperature + precipitation) lag-response ---
    extract_and_plot_climate_lag_response(
        model            = modelD,
        cb_temp          = cb_temp,
        cb_precip        = cb_precip,
        scale_per_temp   = SCALE_PER_TEMP,
        scale_per_precip = SCALE_PER_PRECIP,
        stage_label      = "D",
        title_suffix     = "",
        results_dir      = run_dirs$results_dir,
        plots_dir        = run_dirs$plots_dir,
        file_suffix      = "stageD"
    )

    # --- Plot Stage D: NO2 lag-response ---
    p_stageD_no2 <- plot_lag_response_bam(
        lag_curveD_no2,
        y_scale = "pct_change",
        color = "#2166AC",
        ylab = sprintf("%% change in appendicitis hospitalization rate\nper %d additional high-exposure days", SCALE_PER),
        title = bquote("Lag-Response: NO2 >" ~ .(NO2_THRESHOLD_D) ~ "exceedance" %->% "appendicitis")
    )
    ggsave(file.path(run_dirs$plots_dir, "lag_response_stageD_no2.pdf"),
        p_stageD_no2,
        width = 8, height = 5, dpi = 300
    )
    log_msg("✓ Stage D NO2 lag-response plot saved")

    # --- Plot B vs D: PM2.5 comparison ---
    edf_pm_D <- sum(modelD$edf[grepl("dl_mat", names(coef(modelD)))])
    p_BvsD <- plot_stage_comparison(
        lag_curveB, lag_curveD_pm,
        "B: PM2.5 + climate", sprintf("D: + NO2 >%d", NO2_THRESHOLD_D),
        sprintf("Effect of Adding NO2 >%d: PM2.5 > %d Exceedance", NO2_THRESHOLD_D, THRESHOLD),
        sprintf(
            "PM2.5 lag-response | edf: B=%.1f, D=%.1f | 95%% CI",
            edf_exceed_B, edf_pm_D
        )
    )
    ggsave(file.path(run_dirs$plots_dir, "lag_response_stageB_vs_D.pdf"),
        p_BvsD,
        width = 9, height = 5.5, dpi = 300
    )
    log_msg("✓ Stage B vs D comparison plot saved")
} else {
    log_msg("\nStage D skipped: NO2 exceedance lag variables not available or Stage B unavailable.")
}


# ==============================================================================
# 8. SAVE PRIMARY MODEL AND SUMMARIES
# ==============================================================================

# Primary model = Stage B (climate-adjusted PM2.5). Avoid duplicating the
# (multi-GB) model file: write a small pointer to the canonical stage file.
if (run_stageB) {
    writeLines("stageB_exceedance_climate.rds",
        file.path(run_dirs$models_dir, "primary_model.txt"))
    saveRDS(lag_curveB, file.path(run_dirs$results_dir, "lag_response_primary.rds"))
} else if (RUN_STAGE_A) {
    writeLines("stageA_exceedance.rds",
        file.path(run_dirs$models_dir, "primary_model.txt"))
    saveRDS(lag_curveA, file.path(run_dirs$results_dir, "lag_response_primary.rds"))
}

# Cumulative + average-monthly effects summary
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

if (RUN_STAGE_A) {
    cumulative_summary <- bind_rows(cumulative_summary,
        make_summary_row("A", cumA, avgA))
}

if (run_stageB) {
    cumulative_summary <- bind_rows(cumulative_summary,
        make_summary_row("B", cumB, avgB))
}

if (run_stageC) {
    cumulative_summary <- bind_rows(
        cumulative_summary,
        make_summary_row("C_PM25", cumC_pm, avgC_pm),
        make_summary_row(sprintf("C_NO2>%d", NO2_THRESHOLD_C), cumC_no2, avgC_no2)
    )
}

if (run_stageD) {
    cumulative_summary <- bind_rows(
        cumulative_summary,
        make_summary_row("D_PM25", cumD_pm, avgD_pm),
        make_summary_row(sprintf("D_NO2>%d", NO2_THRESHOLD_D), cumD_no2, avgD_no2)
    )
}

saveRDS(cumulative_summary, file.path(run_dirs$results_dir, "cumulative_effects.rds"))


# ==============================================================================
# 9. MODEL DIAGNOSTICS
# ==============================================================================

log_msg("\n--- Model diagnostics ---")

if (RUN_STAGE_A) {
    log_msg("Stage A summary:")
    print(summary(modelA))

    log_msg(sprintf(
        "\nStage A — AIC: %.1f | Deviance explained: %.1f%%",
        AIC(modelA), summary(modelA)$dev.expl * 100
    ))

    edf_exceed <- sum(modelA$edf[grepl("dl_mat", names(coef(modelA)))])
    log_msg(sprintf("Stage A — Effective df for PM2.5 lag term: %.2f (of %d basis functions)", edf_exceed, LAG_K))

    log_msg("\nLag-specific effects — Stage A:")
    lag_curveA %>%
        mutate(sig = ifelse(pct_change_lower > 0 | pct_change_upper < 0, "*", " ")) %>%
        select(lag, pct_change, pct_change_lower, pct_change_upper, rr, sig) %>%
        print(digits = 4)
}

if (run_stageB) {
    log_msg("\nStage B summary:")
    print(summary(modelB))

    log_msg(sprintf(
        "\nStage B — AIC: %.1f | Deviance explained: %.1f%%",
        AIC(modelB), summary(modelB)$dev.expl * 100
    ))

    edf_exceed_B <- sum(modelB$edf[grepl("dl_mat", names(coef(modelB)))])
    log_msg(sprintf("Stage B — Effective df for PM2.5 lag term: %.2f (of %d basis functions)", edf_exceed_B, LAG_K))
    if (TEMP_PENALIZED) {
        edf_temp_B <- sum(modelB$edf[grepl("temp_cb", names(coef(modelB)))])
        log_msg(sprintf("Stage B — Effective df for temperature lag term: %.2f (of %d basis functions)", edf_temp_B, TEMP_LAG_K))
    }
    if (PRECIP_PENALIZED) {
        edf_precip_B <- sum(modelB$edf[grepl("precip_cb", names(coef(modelB)))])
        log_msg(sprintf("Stage B — Effective df for precipitation lag term: %.2f (of %d basis functions)", edf_precip_B, PRECIP_LAG_K))
    }

    log_msg("\nLag-specific effects — Stage B:")
    lag_curveB %>%
        mutate(sig = ifelse(pct_change_lower > 0 | pct_change_upper < 0, "*", " ")) %>%
        select(lag, pct_change, pct_change_lower, pct_change_upper, rr, sig) %>%
        print(digits = 4)
}

if (run_stageC) {
    log_msg(sprintf(
        "\nStage C — AIC: %.1f | Deviance explained: %.1f%% | Elapsed: %.1f min",
        AIC(modelC), summary(modelC)$dev.expl * 100, elapsed_C
    ))

    edf_pm_C <- sum(modelC$edf[grepl("dl_mat", names(coef(modelC)))])
    edf_no2_C <- sum(modelC$edf[grepl("dl_no2", names(coef(modelC)))])
    log_msg(sprintf("Stage C — Effective df for PM2.5 lag term: %.2f (of %d basis functions)", edf_pm_C, LAG_K))
    log_msg(sprintf("Stage C — Effective df for NO2 lag term: %.2f (of %d basis functions)", edf_no2_C, NO2_LAG_K))
    if (TEMP_PENALIZED) {
        edf_temp_C <- sum(modelC$edf[grepl("temp_cb", names(coef(modelC)))])
        log_msg(sprintf("Stage C — Effective df for temperature lag term: %.2f (of %d basis functions)", edf_temp_C, TEMP_LAG_K))
    }
    if (PRECIP_PENALIZED) {
        edf_precip_C <- sum(modelC$edf[grepl("precip_cb", names(coef(modelC)))])
        log_msg(sprintf("Stage C — Effective df for precipitation lag term: %.2f (of %d basis functions)", edf_precip_C, PRECIP_LAG_K))
    }

    log_msg("\nLag-specific effects — Stage C, PM2.5:")
    lag_curveC_pm %>%
        mutate(sig = ifelse(pct_change_lower > 0 | pct_change_upper < 0, "*", " ")) %>%
        select(lag, pct_change, pct_change_lower, pct_change_upper, rr, sig) %>%
        print(digits = 4)

    log_msg(sprintf("\nLag-specific effects — Stage C, NO2 >%d:", NO2_THRESHOLD_C))
    lag_curveC_no2 %>%
        mutate(sig = ifelse(pct_change_lower > 0 | pct_change_upper < 0, "*", " ")) %>%
        select(lag, pct_change, pct_change_lower, pct_change_upper, rr, sig) %>%
        print(digits = 4)
}

if (run_stageD) {
    log_msg(sprintf(
        "\nStage D — AIC: %.1f | Deviance explained: %.1f%% | Elapsed: %.1f min",
        AIC(modelD), summary(modelD)$dev.expl * 100, elapsed_D
    ))

    edf_pm_D <- sum(modelD$edf[grepl("dl_mat", names(coef(modelD)))])
    edf_no2_D <- sum(modelD$edf[grepl("dl_no2", names(coef(modelD)))])
    log_msg(sprintf("Stage D — Effective df for PM2.5 lag term: %.2f (of %d basis functions)", edf_pm_D, LAG_K))
    log_msg(sprintf("Stage D — Effective df for NO2 lag term: %.2f (of %d basis functions)", edf_no2_D, NO2_LAG_K))
    if (TEMP_PENALIZED) {
        edf_temp_D <- sum(modelD$edf[grepl("temp_cb", names(coef(modelD)))])
        log_msg(sprintf("Stage D — Effective df for temperature lag term: %.2f (of %d basis functions)", edf_temp_D, TEMP_LAG_K))
    }
    if (PRECIP_PENALIZED) {
        edf_precip_D <- sum(modelD$edf[grepl("precip_cb", names(coef(modelD)))])
        log_msg(sprintf("Stage D — Effective df for precipitation lag term: %.2f (of %d basis functions)", edf_precip_D, PRECIP_LAG_K))
    }

    log_msg("\nLag-specific effects — Stage D, PM2.5:")
    lag_curveD_pm %>%
        mutate(sig = ifelse(pct_change_lower > 0 | pct_change_upper < 0, "*", " ")) %>%
        select(lag, pct_change, pct_change_lower, pct_change_upper, rr, sig) %>%
        print(digits = 4)

    log_msg(sprintf("\nLag-specific effects — Stage D, NO2 >%d:", NO2_THRESHOLD_D))
    lag_curveD_no2 %>%
        mutate(sig = ifelse(pct_change_lower > 0 | pct_change_upper < 0, "*", " ")) %>%
        select(lag, pct_change, pct_change_lower, pct_change_upper, rr, sig) %>%
        print(digits = 4)
}


# ==============================================================================
# 10. BASIS CORRELATION DIAGNOSTIC
# ==============================================================================
# Pearson correlation matrix of the projected design columns Z = X %*% B for
# the PM2.5 lag block. High off-diagonals indicate collinearity in the GAM
# design — exactly what the paraPen smoothness penalty is shrinking against.

if (RUN_STAGE_A) {
    pl_for_corr   <- pl
    corr_label    <- sprintf("Stage A: %s > %d", POLLUTANT_TYPE, THRESHOLD)
} else if (run_stageB) {
    pl_for_corr   <- pl_B
    corr_label    <- sprintf("Stage B: %s > %d", POLLUTANT_TYPE, THRESHOLD)
} else {
    pl_for_corr   <- NULL
}

if (!is.null(pl_for_corr)) {
    bc <- basis_correlation(pl_for_corr, label = corr_label)

    log_msg(sprintf(
        "\nBasis correlation matrix — %s (k = %d, n = %s):",
        corr_label, bc$k, format(bc$n_obs, big.mark = ",")
    ))
    log_msg(format_basis_correlation(bc$cor_mat))
    log_msg(sprintf(
        "  max |off-diagonal r| = %.3f",
        max(abs(bc$cor_mat[lower.tri(bc$cor_mat)]))
    ))

    ggsave(file.path(run_dirs$plots_dir, "basis_correlation_matrix.pdf"),
        bc$plot,
        width = 6.5, height = 5.5, dpi = 300
    )
}


# ==============================================================================
# 11. WRITE LOG
# ==============================================================================

log_msg(sprintf("\nRun completed: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

log_lines <- c(
    log_lines, "",
    strrep("=", 60), "SUMMARY", strrep("=", 60),
    "",
    "--- USER CONFIGURATION ---",
    sprintf("  PM2.5 source:          %s", PM25_SOURCE),
    sprintf("  Pollutant:             %s", POLLUTANT_TYPE),
    sprintf("  PM2.5 threshold:       %d", THRESHOLD),
    sprintf("  NO2 threshold (C):     %d", NO2_THRESHOLD_C),
    sprintf("  NO2 threshold (D):     %d", NO2_THRESHOLD_D),
    sprintf("  Lag range:             %d-%d months", MIN_LAG, MAX_LAG),
    sprintf("  Basis dimension (k):   PM2.5=%d, NO2=%d", LAG_K, NO2_LAG_K),
    sprintf("  Scale per:             %d high-exposure days", SCALE_PER),
    sprintf("  Threads:               %d", NTHREADS),
    sprintf("  Temp cross-basis df:   %d", TEMP_LAG_DF),
    sprintf("  Precip cross-basis df: %d", PRECIP_LAG_DF),
    sprintf("  Conley cutoff:         %s", if (is.null(CONLEY_CUTOFF)) "NULL (bam default)" else paste0(CONLEY_CUTOFF, " km")),
    sprintf("  Population weights:    %s", if (USE_POP_WEIGHTS) "YES" else "NO"),
    sprintf("  Additional covariates: %s", ADDITIONAL_COVARS),
    sprintf("  Stage A:               %s", ifelse(RUN_STAGE_A, "RUN", "SKIPPED")),
    ""
)

if (RUN_STAGE_A) {
    log_lines <- c(
        log_lines,
        sprintf("SEs: %s", attr(modelA, "vcov_type")),
        sprintf(
            "Stage A — AIC: %.1f | PM2.5 edf: %.2f/%d | elapsed: %.1f min",
            AIC(modelA), sum(modelA$edf[grepl("dl_mat", names(coef(modelA)))]),
            LAG_K, attr(modelA, "elapsed_min")
        ),
        sprintf(
            "Stage A cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
            SCALE_PER, THRESHOLD, cumA$pct_change, cumA$pct_change_lower, cumA$pct_change_upper
        ),
        sprintf(
            "Stage A avg monthly effect (per %d days >%d): %.3f%% [%.3f, %.3f]",
            SCALE_PER, THRESHOLD, avgA$pct_change, avgA$pct_change_lower, avgA$pct_change_upper
        )
    )
}

if (run_stageB) {
    # Collect EDF lines for all penalized terms
    edf_parts_B <- sprintf("PM2.5 edf: %.2f/%d",
        sum(modelB$edf[grepl("dl_mat", names(coef(modelB)))]), LAG_K)
    if (TEMP_PENALIZED) {
        edf_parts_B <- c(edf_parts_B, sprintf("temp edf: %.2f/%d",
            sum(modelB$edf[grepl("temp_cb", names(coef(modelB)))]), TEMP_LAG_K))
    }
    if (PRECIP_PENALIZED) {
        edf_parts_B <- c(edf_parts_B, sprintf("precip edf: %.2f/%d",
            sum(modelB$edf[grepl("precip_cb", names(coef(modelB)))]), PRECIP_LAG_K))
    }
    log_lines <- c(
        log_lines,
        sprintf(
            "Stage B — AIC: %.1f | %s | elapsed: %.1f min",
            AIC(modelB), paste(edf_parts_B, collapse = " | "),
            attr(modelB, "elapsed_min")
        ),
        sprintf(
            "Stage B cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
            SCALE_PER, THRESHOLD, cumB$pct_change, cumB$pct_change_lower, cumB$pct_change_upper
        ),
        sprintf(
            "Stage B avg monthly effect (per %d days >%d): %.3f%% [%.3f, %.3f]",
            SCALE_PER, THRESHOLD, avgB$pct_change, avgB$pct_change_lower, avgB$pct_change_upper
        )
    )
}

if (run_stageC) {
    edf_parts_C <- c(
        sprintf("PM2.5 edf: %.2f/%d",
            sum(modelC$edf[grepl("dl_mat", names(coef(modelC)))]), LAG_K),
        sprintf("NO2 edf: %.2f/%d",
            sum(modelC$edf[grepl("dl_no2", names(coef(modelC)))]), NO2_LAG_K)
    )
    if (TEMP_PENALIZED) {
        edf_parts_C <- c(edf_parts_C, sprintf("temp edf: %.2f/%d",
            sum(modelC$edf[grepl("temp_cb", names(coef(modelC)))]), TEMP_LAG_K))
    }
    if (PRECIP_PENALIZED) {
        edf_parts_C <- c(edf_parts_C, sprintf("precip edf: %.2f/%d",
            sum(modelC$edf[grepl("precip_cb", names(coef(modelC)))]), PRECIP_LAG_K))
    }
    log_lines <- c(
        log_lines,
        sprintf("Stage C — AIC: %.1f | %s | elapsed: %.1f min",
            AIC(modelC), paste(edf_parts_C, collapse = " | "), elapsed_C),
        sprintf(
            "  PM2.5 cumulative: %.3f%% [%.3f, %.3f]",
            cumC_pm$pct_change, cumC_pm$pct_change_lower, cumC_pm$pct_change_upper
        ),
        sprintf(
            "  PM2.5 avg monthly effect: %.3f%% [%.3f, %.3f]",
            avgC_pm$pct_change, avgC_pm$pct_change_lower, avgC_pm$pct_change_upper
        ),
        sprintf(
            "  NO2>%d cumulative: %.3f%% [%.3f, %.3f]",
            NO2_THRESHOLD_C, cumC_no2$pct_change, cumC_no2$pct_change_lower, cumC_no2$pct_change_upper
        ),
        sprintf(
            "  NO2>%d avg monthly effect: %.3f%% [%.3f, %.3f]",
            NO2_THRESHOLD_C, avgC_no2$pct_change, avgC_no2$pct_change_lower, avgC_no2$pct_change_upper
        )
    )
}

if (run_stageD) {
    edf_parts_D <- c(
        sprintf("PM2.5 edf: %.2f/%d",
            sum(modelD$edf[grepl("dl_mat", names(coef(modelD)))]), LAG_K),
        sprintf("NO2 edf: %.2f/%d",
            sum(modelD$edf[grepl("dl_no2", names(coef(modelD)))]), NO2_LAG_K)
    )
    if (TEMP_PENALIZED) {
        edf_parts_D <- c(edf_parts_D, sprintf("temp edf: %.2f/%d",
            sum(modelD$edf[grepl("temp_cb", names(coef(modelD)))]), TEMP_LAG_K))
    }
    if (PRECIP_PENALIZED) {
        edf_parts_D <- c(edf_parts_D, sprintf("precip edf: %.2f/%d",
            sum(modelD$edf[grepl("precip_cb", names(coef(modelD)))]), PRECIP_LAG_K))
    }
    log_lines <- c(
        log_lines,
        sprintf("Stage D — AIC: %.1f | %s | elapsed: %.1f min",
            AIC(modelD), paste(edf_parts_D, collapse = " | "), elapsed_D),
        sprintf(
            "  PM2.5 cumulative: %.3f%% [%.3f, %.3f]",
            cumD_pm$pct_change, cumD_pm$pct_change_lower, cumD_pm$pct_change_upper
        ),
        sprintf(
            "  PM2.5 avg monthly effect: %.3f%% [%.3f, %.3f]",
            avgD_pm$pct_change, avgD_pm$pct_change_lower, avgD_pm$pct_change_upper
        ),
        sprintf(
            "  NO2>%d cumulative: %.3f%% [%.3f, %.3f]",
            NO2_THRESHOLD_D, cumD_no2$pct_change, cumD_no2$pct_change_lower, cumD_no2$pct_change_upper
        ),
        sprintf(
            "  NO2>%d avg monthly effect: %.3f%% [%.3f, %.3f]",
            NO2_THRESHOLD_D, avgD_no2$pct_change, avgD_no2$pct_change_lower, avgD_no2$pct_change_upper
        )
    )
}

log_lines <- c(
    log_lines, "",
    "Files saved:",
    paste0("  ", list.files(run_dirs$run_dir, recursive = TRUE))
)

writeLines(log_lines, log_path)

cat("\n==============================================================\n")
cat("DONE. Run ID:", run_dirs$run_id, "\n")
cat("Outputs:", run_dirs$run_dir, "\n")
cat("Log:", log_path, "\n")
cat("==============================================================\n")
disarm_run_cleanup(.cleanup_state)
