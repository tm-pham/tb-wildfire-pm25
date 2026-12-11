# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Penalized Spline DLM - 36-MONTH LAG sensitivity (bam, paraPen)
# ------------------------------------------------------------------------------
# Description:
# Sensitivity analysis that extends the distributed-lag window from the primary
# 1-24 months to 1-36 months, holding EVERYTHING ELSE at the manuscript primary
# specification:
#   * penalized P-spline over the lag index (mgcv::bam, fREML, paraPen), k = 8
#   * PM2.5 > 25 ug/m3 GFED4.1s wildfire exceedance days
#   * municipality + state x year + state x month fixed effects (additive)
#   * temperature + precipitation as unpenalized natural-spline cross-bases
#   * log-population offset, Poisson log-link
#   * post-hoc Conley spatial-HAC SEs, 300 km cutoff
#   * prop_geneXpert + state x pandemic-phase covariates
#
# ONLY the lag window differs from run_spline_threshold_penalized.R (24 -> 36).
#
# Input: the compact 36-month-lag panel produced by build_lag36_minimal_panel.R
#   (brazil_tb_pm25_GFED_fire_lag36_minimal_analysis_data.rds). That file carries
#   the pm25_exceed25_dist_lag{1..36}mo / avg_temp_mean_lag{1..36}mo /
#   avg_precip_mean_lag{1..36}mo columns, which the full panel does not.
#
# Stages fitted here: A (exposure only, optional) and B (climate-adjusted,
# primary). NO2 co-pollutant stages (C/D) are intentionally omitted -- the
# minimal panel does not carry NO2 lags, and the lag-window sensitivity concerns
# the PM2.5 lag structure only.
#
# Output (its own timestamped folder, alongside the primary 24-month run):
#   {PANEL_RESULTS}/spline_dlm_threshold_penalized/
#   └── {YYYYMMDD_HHMMSS}_penalized[_{suffix}]/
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
RUN_STAGE_A <- FALSE  # Stage A: exceedance only (no climate)

# --- Exposure definition ---
POLLUTANT_TYPE <- "PM2.5"
THRESHOLD <- 25
TYPE_CLEAN <- tolower(gsub("[^A-Za-z0-9]", "", POLLUTANT_TYPE)) # -> "pm25"

# --- Response distribution ---
MODEL_FAMILY <- "poisson"

# --- Model parameters ---
# The ONE change vs. the primary run: MAX_LAG 24 -> 36.
MAX_LAG <- 36
MIN_LAG <- 1
LAG_K <- 8           # penalized P-spline basis dimension (= headline k=8)
SCALE_PER <- 14      # per +14 high-exposure days (P25->P95 contrast)
NTHREADS <- 1
TEMP_LAG_DF <- 3     # df for temperature cross-basis (unpenalized)
PRECIP_LAG_DF <- 3   # df for precipitation cross-basis (unpenalized; = headline)
TEMP_PENALIZED   <- FALSE
PRECIP_PENALIZED <- FALSE
TEMP_LAG_K       <- 8
PRECIP_LAG_K     <- 8
SCALE_PER_TEMP   <- 5
SCALE_PER_PRECIP <- 10
CONLEY_CUTOFF <- 300 # Conley spatial-HAC SE cutoff (km); manuscript default
LAG_RANGE <- c(MIN_LAG, MAX_LAG)

# --- Population weighting ---
USE_POP_WEIGHTS <- FALSE

# --- Fixed-effect structure (manuscript primary = additive) ---
#   "additive"          : muni + state x year + state x month (the settled spec)
#   "region_year_month" : saturated region x year x month
#   "state_year_month"  : saturated state x year x month (memory-heavy at 36 lags)
TIME_FE <- "additive"
stopifnot(TIME_FE %in% c("additive", "region_year_month", "state_year_month"))

# --- Sample restrictions ---
CLEAN_MODE <- "full"

# --- Covariates ---
INCLUDE_PANDEMIC_PHASE <- TRUE
ADDITIONAL_COVARS <- c(
    "prop_geneXpert",
    if (INCLUDE_PANDEMIC_PHASE) "state_pandemic_phase"
)

# --- Input panel (36-month-lag minimal build) ---
LAG36_PANEL <- "brazil_tb_pm25_GFED_fire_lag36_minimal_analysis_data.rds"

# --- Family object (derived) ---
stopifnot(MODEL_FAMILY %in% c("poisson", "nb"))
family_obj <- switch(MODEL_FAMILY,
    poisson = poisson(link = "log"),
    nb      = mgcv::nb(link = "log")
)

# --- Per-run identification ---
FE_TAG <- switch(TIME_FE,
    additive          = "feSY_SM",
    region_year_month = "feRYM",
    state_year_month  = "feSYM"
)
FE_LABEL <- switch(TIME_FE,
    additive          = "muni+state×year+state×month",
    region_year_month = "muni+region×year×month",
    state_year_month  = "muni+state×year×month"
)
RUN_SUFFIX <- sprintf("%s_exceed%d_k%d_lag%d_%d_%s",
    MODEL_FAMILY, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG, FE_TAG)
RUN_DESCRIPTION <- sprintf(
    "SENSITIVITY (36-month lag): Penalized P-spline DLM (%s): %s > %d exceedance, k=%d, lag months %d-%d, FE=%s",
    MODEL_FAMILY, POLLUTANT_TYPE, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG, FE_LABEL
)

cat("==============================================================\n")
cat(sprintf("PENALIZED SPLINE DLM (bam, paraPen): %s > %d EXCEEDANCE\n", POLLUTANT_TYPE, THRESHOLD))
cat(sprintf("SENSITIVITY: lag window %d-%d months | Family: %s\n", MIN_LAG, MAX_LAG, MODEL_FAMILY))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY SETUP
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized")
run_dirs <- create_run_output_dir(
    base_dir       = output_base,
    run_label      = "penalized",
    suffix         = RUN_SUFFIX,
    pandemic_phase = INCLUDE_PANDEMIC_PHASE,
    description    = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(
    run_dirs$log_dir,
    paste0("spline_dlm_threshold_penalized_lag36_run_", run_timestamp, ".txt")
)
log_lines <- character()


# ==============================================================================
# 2. LOAD AND PREPARE DATA
# ==============================================================================

log_msg("Loading 36-month-lag minimal analysis data...")

panel_path <- file.path(DATA_PROCESSED, "panel_regression_data", LAG36_PANEL)
if (!file.exists(panel_path)) {
    stop("36-month-lag panel not found: ", panel_path,
         "\nRun build_lag36_minimal_panel.R first.")
}

analysis_data <- readRDS(panel_path) %>%
    filter(date_month >= START_DATE & date_month <= END_DATE)

if (CLEAN_MODE == "full") {
    log_msg("Applying clean_panel_data() — full sample restrictions.")
    cleaned_result <- clean_panel_data(
        data = analysis_data,
        min_population = 1000,
        max_zero_frac = 1.0,
        min_pm25_coverage = 0.5,
        max_lag = MAX_LAG,               # 36 — trims 36-month warm-up window
        require_full_panel = TRUE,
        analysis_start_year = 2003
    )
    analysis_df <- cleaned_result$data
} else {
    log_msg("CLEAN_MODE = 'none': dropping first MAX_LAG months per muni + NA lat/lon + non-positive/NA population.")
    n_before <- nrow(analysis_data)
    analysis_df <- analysis_data %>%
        group_by(code_municip) %>%
        arrange(date_month, .by_group = TRUE) %>%
        slice(-(1:MAX_LAG)) %>%
        ungroup() %>%
        filter(!is.na(lat), !is.na(lon),
               !is.na(population), population > 0)
    log_msg(sprintf("  %d -> %d rows (dropped %d)",
        n_before, nrow(analysis_df), n_before - nrow(analysis_df)))
}

# Actual fit window: the rows bam will see after CLEAN_MODE processing.
ACTUAL_START_DATE <- as.Date(min(analysis_df$date_month))
ACTUAL_END_DATE   <- as.Date(max(analysis_df$date_month))

N_TB_CASES <- sum(analysis_df[[OUTCOME_VAR]], na.rm = TRUE)

write_run_readme(
    run_dir     = run_dirs$run_dir,
    script_name = "run_spline_threshold_penalized_lag36.R",
    description = RUN_DESCRIPTION,
    params = list(
        "PM25_SOURCE"       = PM25_SOURCE,
        "MODEL_FAMILY"      = MODEL_FAMILY,
        "POLLUTANT_TYPE"    = POLLUTANT_TYPE,
        "THRESHOLD"         = THRESHOLD,
        "MIN_LAG"           = MIN_LAG,
        "MAX_LAG"           = MAX_LAG,
        "LAG_K"             = LAG_K,
        "SCALE_PER"         = SCALE_PER,
        "TEMP_LAG_DF"       = TEMP_LAG_DF,
        "PRECIP_LAG_DF"     = PRECIP_LAG_DF,
        "CONLEY_CUTOFF"     = CONLEY_CUTOFF,
        "NTHREADS"          = NTHREADS,
        "CLEAN_MODE"        = CLEAN_MODE,
        "USE_POP_WEIGHTS"   = USE_POP_WEIGHTS,
        "TIME_FE"           = TIME_FE,
        "ADDITIONAL_COVARS" = ADDITIONAL_COVARS,
        "INPUT_PANEL"       = LAG36_PANEL,
        "OUTCOME_VAR"       = OUTCOME_VAR,
        "N_TB_CASES"        = format(N_TB_CASES, big.mark = ","),
        "START_DATE"        = as.character(ACTUAL_START_DATE),
        "END_DATE"          = as.character(ACTUAL_END_DATE),
        "CONFIGURED_START_DATE" = as.character(START_DATE),
        "CONFIGURED_END_DATE"   = as.character(END_DATE)
    ),
    sections = list(
        "Model structure" = c(
            "SENSITIVITY: distributed lag window extended to 1-36 months",
            "Stage A: PM2.5 exceedance only (optional)",
            "Stage B: PM2.5 exceedance + temperature + precipitation (primary)",
            "Fitting engine: bam(fREML) with paraPen (penalized P-spline)",
            sprintf("Fixed effects: %s", FE_LABEL),
            sprintf("Outcome: total_cases ~ offset(log(population)), %s log-link", MODEL_FAMILY)
        )
    )
)

append_run_readme_section(run_dirs$run_dir, "Data extent (observed)",
    summarize_data_extent(analysis_df))

log_msg(sprintf("Data: %d rows x %d cols", nrow(analysis_df), ncol(analysis_df)))
log_msg(sprintf("Municipalities: %d", n_distinct(analysis_df$code_municip)))
log_msg(sprintf("TB cases covered (sum of %s): %s", OUTCOME_VAR,
    format(N_TB_CASES, big.mark = ",")))

# Ensure factor columns for fixed effects
analysis_df <- prepare_bam_factors(analysis_df)

# --- Fixed-effect term set (selected by TIME_FE) ---
if (TIME_FE == "state_year_month") {
    analysis_df$state_year_month <- interaction(
        analysis_df$state_year, analysis_df$state_month, drop = TRUE
    )
    FE_TERMS <- c("code_municip", "state_year_month")
    log_msg(sprintf(
        "Fixed effects: municipality + state×year×month (%d saturated time levels)",
        nlevels(analysis_df$state_year_month)
    ))
} else if (TIME_FE == "region_year_month") {
    BRAZIL_REGION <- c(
        AC = "Norte", AP = "Norte", AM = "Norte", PA = "Norte",
        RO = "Norte", RR = "Norte", TO = "Norte",
        AL = "Nordeste", BA = "Nordeste", CE = "Nordeste", MA = "Nordeste",
        PB = "Nordeste", PE = "Nordeste", PI = "Nordeste", RN = "Nordeste",
        SE = "Nordeste",
        ES = "Sudeste", MG = "Sudeste", RJ = "Sudeste", SP = "Sudeste",
        PR = "Sul", RS = "Sul", SC = "Sul",
        DF = "Centro-Oeste", GO = "Centro-Oeste", MT = "Centro-Oeste",
        MS = "Centro-Oeste"
    )
    analysis_df$region <- factor(BRAZIL_REGION[as.character(analysis_df$abbrev_state)])
    unmapped <- setdiff(as.character(analysis_df$abbrev_state),
                        c(names(BRAZIL_REGION), NA))
    if (anyNA(analysis_df$region)) {
        stop("Unmapped state abbreviations for region FE: ",
             paste(unmapped, collapse = ", "))
    }
    analysis_df$region_year_month <- interaction(
        analysis_df$region, analysis_df$date_month, drop = TRUE
    )
    FE_TERMS <- c("code_municip", "region_year_month")
    log_msg(sprintf(
        "Fixed effects: municipality + region×year×month (%d saturated time levels)",
        nlevels(analysis_df$region_year_month)
    ))
} else {
    FE_TERMS <- c("code_municip", "state_year", "state_month")
    log_msg("Fixed effects: municipality + state×year + state×month (additive)")
}

# Optional: pandemic-phase factor covariate
if (INCLUDE_PANDEMIC_PHASE) {
    analysis_df <- add_pandemic_phase(analysis_df)
    log_msg(sprintf(
        "Pandemic phase levels: %s (n per level: %s)",
        paste(levels(analysis_df$pandemic_phase), collapse = ", "),
        paste(as.integer(table(analysis_df$pandemic_phase)), collapse = ", ")
    ))
}

# Population weights (normalized)
pop_wts <- if (USE_POP_WEIGHTS) analysis_df$population / mean(analysis_df$population) else NULL
if (USE_POP_WEIGHTS) log_msg("Population weighting: ENABLED")

log_msg(sprintf(
    "FE levels — municipality: %d | state-year: %d | state-month: %d",
    nlevels(analysis_df$code_municip),
    nlevels(analysis_df$state_year),
    nlevels(analysis_df$state_month)
))


# ==============================================================================
# 3. DERIVED CONFIGURATION
# ==============================================================================

EXCEED_LAG_VARS <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo")
TEMP_LAG_VARS   <- paste0("avg_temp_mean_lag", 1:MAX_LAG, "mo")
PRECIP_LAG_VARS <- paste0("avg_precip_mean_lag", 1:MAX_LAG, "mo")

stopifnot(all(EXCEED_LAG_VARS %in% names(analysis_df)))

log_msg(sprintf(
    "Config: threshold=%d, max_lag=%d, min_lag=%d, k=%d, scale_per=%d, nthreads=%d",
    THRESHOLD, MAX_LAG, MIN_LAG, LAG_K, SCALE_PER, NTHREADS
))
log_msg(sprintf(
    "Exceedance lags: %s ... %s (using lags %d-%d)",
    EXCEED_LAG_VARS[1], EXCEED_LAG_VARS[MAX_LAG], MIN_LAG, MAX_LAG
))

run_stageB <- all(TEMP_LAG_VARS %in% names(analysis_df)) &&
    all(PRECIP_LAG_VARS %in% names(analysis_df))
if (run_stageB) {
    log_msg(sprintf("Temp lags:   %s ... %s", TEMP_LAG_VARS[1], TEMP_LAG_VARS[MAX_LAG]))
    log_msg(sprintf("Precip lags: %s ... %s", PRECIP_LAG_VARS[1], PRECIP_LAG_VARS[MAX_LAG]))
} else {
    log_msg("Temperature and/or precipitation lag variables missing — Stage B will be skipped")
}


# ==============================================================================
# 4. STAGE A: EXCEEDANCE ONLY (optional)
# ==============================================================================

if (RUN_STAGE_A) {
    log_msg("\n============================================================")
    log_msg(sprintf("STAGE A: %s > %d exceedance only (penalized P-spline over lag)", POLLUTANT_TYPE, THRESHOLD))
    log_msg("============================================================")

    pl <- create_penalized_lag_block(
        data         = analysis_df,
        lag_varnames = EXCEED_LAG_VARS,
        k            = LAG_K,
        lag_range    = LAG_RANGE,
        prefix       = "dl_mat",
        verbose      = TRUE
    )

    log_msg("\nFitting Stage A model...")
    modelA <- fit_dlm(
        data = pl$data,
        mode = "penalized_ps",
        dl_prefix = pl$dl_prefix,
        penalty_S = pl$penalty_S,
        dl_k = pl$dl_k,
        outcome_var = OUTCOME_VAR,
        covar_terms = ADDITIONAL_COVARS,
        fe_terms = FE_TERMS,
        conley_cutoff = CONLEY_CUTOFF,
        conley_lat = "lat",
        conley_lon = "lon",
        nthreads = NTHREADS,
        pop_weights = pop_wts,
        family = family_obj,
        use_discrete = FALSE,
        verbose = TRUE
    )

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
        file.path(run_dirs$results_dir, "diagnostics_stageA.rds"),
        cb_prefixes = "dl_mat")
    attr(modelA, "train_start_date") <- ACTUAL_START_DATE
    attr(modelA, "train_end_date")   <- ACTUAL_END_DATE
    saveRDS(slim_bam_model(modelA), file.path(run_dirs$models_dir, "stageA_exceedance.rds"))
    saveRDS(lag_curveA, file.path(run_dirs$results_dir, "lag_response_stageA.rds"))

    p_stageA <- plot_lag_response_bam(
        lag_curveA,
        y_scale = "pct_change",
        color = COLOR_PRIMARY,
        ylab = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER),
        title = bquote("Lag-Response (36 mo):" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~ "exceedance" %->% "TB (penalized, no climate)")
    )
    ggsave(file.path(run_dirs$plots_dir, "lag_response_stageA.pdf"),
        p_stageA, width = 8, height = 5, dpi = 300)
    log_msg("✓ Stage A lag-response plot saved")
} else {
    log_msg("\nStage A skipped (RUN_STAGE_A = FALSE).")
}


# ==============================================================================
# 5. STAGE B: EXCEEDANCE + TEMPERATURE + PRECIPITATION (primary)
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

    # Exceedance penalized lag block
    pl_B <- create_penalized_lag_block(
        data         = analysis_df,
        lag_varnames = EXCEED_LAG_VARS,
        k            = LAG_K,
        lag_range    = LAG_RANGE,
        prefix       = "dl_mat",
        verbose      = FALSE
    )

    # Temperature: unpenalized natural-spline cross-basis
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

    # Precipitation: unpenalized natural-spline cross-basis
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
    rhs_terms_B <- c(
        "0 + dl_mat",
        if (TEMP_PENALIZED)   "temp_cb"   else cb_temp$cb_names,
        if (PRECIP_PENALIZED) "precip_cb" else cb_precip$cb_names,
        ADDITIONAL_COVARS,
        FE_TERMS
    )
    fml_B <- as.formula(sprintf("%s ~ %s + offset(log(population))",
        OUTCOME_VAR, paste(rhs_terms_B, collapse = " + ")))

    paraPen_B <- list(dl_mat = list(as.matrix(pl_B$penalty_S)))
    if (TEMP_PENALIZED)   paraPen_B$temp_cb   <- list(as.matrix(cb_temp$penalty_S))
    if (PRECIP_PENALIZED) paraPen_B$precip_cb <- list(as.matrix(cb_precip$penalty_S))

    # Pre-fit data sanity check
    {
        dat <- cb_precip$data
        dl_block <- if ("dl_mat" %in% names(dat)) dat$dl_mat else NULL
        log_msg("Pre-fit data check:")
        log_msg(sprintf("  rows:                %s", format(nrow(dat), big.mark = ",")))
        log_msg(sprintf("  total_cases NA:      %d", sum(is.na(dat[[OUTCOME_VAR]]))))
        log_msg(sprintf("  total_cases < 0:     %d",
            sum(dat[[OUTCOME_VAR]] < 0, na.rm = TRUE)))
        log_msg(sprintf("  population NA:       %d", sum(is.na(dat$population))))
        log_msg(sprintf("  population <= 0:     %d",
            sum(dat$population <= 0, na.rm = TRUE)))
        if (!is.null(dl_block)) {
            log_msg(sprintf("  dl_mat rows with NA: %d",
                sum(!stats::complete.cases(dl_block))))
        }
        for (cv in ADDITIONAL_COVARS) {
            if (cv %in% names(dat)) {
                log_msg(sprintf("  %s NA: %d", cv, sum(is.na(dat[[cv]]))))
            }
        }
    }

    log_msg("\nFitting Stage B model...")
    t0 <- Sys.time()
    bam_args_B <- list(
        formula  = fml_B,
        data     = cb_precip$data,
        family   = family_obj,
        method   = "fREML",
        nthreads = NTHREADS,
        drop.unused.levels = TRUE,
        control  = gam.control(trace = TRUE),
        paraPen  = paraPen_B
    )
    if (!is.null(pop_wts)) bam_args_B$weights <- pop_wts
    modelB <- do.call(bam, bam_args_B)
    elapsed_B <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    attr(modelB, "elapsed_min") <- elapsed_B

    # Conley vcov for the PM2.5 block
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

    stageB_env_prefixes <- c(
        "dl_mat",
        if (TEMP_PENALIZED) "temp_cb"   else cb_temp$cb_names,
        if (PRECIP_PENALIZED) "precip_cb" else cb_precip$cb_names
    )
    save_bam_diagnostics(modelB, cb_precip$data,
        file.path(run_dirs$results_dir, "diagnostics_stageB.rds"),
        cb_prefixes = stageB_env_prefixes)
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
        title_suffix     = " (36-month lag)",
        results_dir      = run_dirs$results_dir,
        plots_dir        = run_dirs$plots_dir,
        file_suffix      = "stageB"
    )

    # --- Plot Stage B ---
    edf_exceed_B <- sum(modelB$edf[grepl("dl_mat", names(coef(modelB)))])
    p_stageB <- plot_lag_response_bam(
        lag_curveB,
        y_scale = "pct_change",
        color = COLOR_PRIMARY,
        ylab = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER),
        title = bquote("Lag-Response (36 mo):" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~ "exceedance" %->% "TB (penalized, climate adjusted)")
    )
    ggsave(file.path(run_dirs$plots_dir, "lag_response_stageB.pdf"),
        p_stageB, width = 8, height = 5, dpi = 300)
    log_msg("✓ Stage B lag-response plot saved")
} else {
    log_msg("\nStage B skipped: climate lag variables not available.")
}


# ==============================================================================
# 6. SAVE PRIMARY MODEL AND SUMMARIES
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
if (RUN_STAGE_A) {
    cumulative_summary <- bind_rows(cumulative_summary, make_summary_row("A", cumA, avgA))
}
if (run_stageB) {
    cumulative_summary <- bind_rows(cumulative_summary, make_summary_row("B", cumB, avgB))
}
saveRDS(cumulative_summary, file.path(run_dirs$results_dir, "cumulative_effects.rds"))


# ==============================================================================
# 7. MODEL DIAGNOSTICS
# ==============================================================================

log_msg("\n--- Model diagnostics ---")

get_nb_theta <- function(model) {
    fam <- model$family
    if (is.null(fam) || is.null(fam$getTheta)) return(NA_real_)
    tryCatch(as.numeric(fam$getTheta(TRUE)), error = function(e) NA_real_)
}

if (RUN_STAGE_A) {
    log_msg("Stage A summary:")
    print(summary(modelA))
    log_msg(sprintf("\nStage A — AIC: %.1f | Deviance explained: %.1f%%",
        AIC(modelA), summary(modelA)$dev.expl * 100))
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
    log_msg(sprintf("\nStage B — AIC: %.1f | Deviance explained: %.1f%%",
        AIC(modelB), summary(modelB)$dev.expl * 100))
    edf_exceed_B <- sum(modelB$edf[grepl("dl_mat", names(coef(modelB)))])
    log_msg(sprintf("Stage B — Effective df for PM2.5 lag term: %.2f (of %d basis functions)", edf_exceed_B, LAG_K))
    theta_B <- get_nb_theta(modelB)
    if (!is.na(theta_B)) {
        log_msg(sprintf("Stage B — NB theta: %.4f", theta_B))
    }
    log_msg("\nLag-specific effects — Stage B:")
    lag_curveB %>%
        mutate(sig = ifelse(pct_change_lower > 0 | pct_change_upper < 0, "*", " ")) %>%
        select(lag, pct_change, pct_change_lower, pct_change_upper, rr, sig) %>%
        print(digits = 4)
}


# ==============================================================================
# 8. BASIS CORRELATION DIAGNOSTIC
# ==============================================================================

if (RUN_STAGE_A) {
    pl_for_corr <- pl
    corr_label  <- sprintf("Stage A (36 mo): %s > %d", POLLUTANT_TYPE, THRESHOLD)
} else if (run_stageB) {
    pl_for_corr <- pl_B
    corr_label  <- sprintf("Stage B (36 mo): %s > %d", POLLUTANT_TYPE, THRESHOLD)
} else {
    pl_for_corr <- NULL
}

if (!is.null(pl_for_corr)) {
    bc <- basis_correlation(pl_for_corr, label = corr_label)
    log_msg(sprintf(
        "\nBasis correlation matrix — %s (k = %d, n = %s):",
        corr_label, bc$k, format(bc$n_obs, big.mark = ",")
    ))
    log_msg(format_basis_correlation(bc$cor_mat))
    log_msg(sprintf("  max |off-diagonal r| = %.3f",
        max(abs(bc$cor_mat[lower.tri(bc$cor_mat)]))))
    ggsave(file.path(run_dirs$plots_dir, "basis_correlation_matrix.pdf"),
        bc$plot, width = 6.5, height = 5.5, dpi = 300)
}


# ==============================================================================
# 9. WRITE LOG
# ==============================================================================

log_msg(sprintf("\nRun completed: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

log_lines <- c(
    log_lines, "",
    strrep("=", 60), "SUMMARY (36-MONTH LAG SENSITIVITY)", strrep("=", 60), "",
    "--- USER CONFIGURATION ---",
    sprintf("  PM2.5 source:          %s", PM25_SOURCE),
    sprintf("  Model family:          %s", MODEL_FAMILY),
    sprintf("  Pollutant:             %s", POLLUTANT_TYPE),
    sprintf("  PM2.5 threshold:       %d", THRESHOLD),
    sprintf("  Lag range:             %d-%d months", MIN_LAG, MAX_LAG),
    sprintf("  Basis dimension (k):   %d", LAG_K),
    sprintf("  Scale per:             %d high-exposure days", SCALE_PER),
    sprintf("  Fixed effects:         %s", FE_LABEL),
    sprintf("  Conley cutoff:         %s", if (is.null(CONLEY_CUTOFF)) "NULL (bam default)" else paste0(CONLEY_CUTOFF, " km")),
    sprintf("  Input panel:           %s", LAG36_PANEL),
    sprintf("  Stage A:               %s", ifelse(RUN_STAGE_A, "RUN", "SKIPPED")),
    ""
)

if (RUN_STAGE_A) {
    log_lines <- c(
        log_lines,
        sprintf("SEs: %s", attr(modelA, "vcov_type")),
        sprintf("Stage A — AIC: %.1f | PM2.5 edf: %.2f/%d | elapsed: %.1f min",
            AIC(modelA), sum(modelA$edf[grepl("dl_mat", names(coef(modelA)))]),
            LAG_K, attr(modelA, "elapsed_min")),
        sprintf("Stage A cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
            SCALE_PER, THRESHOLD, cumA$pct_change, cumA$pct_change_lower, cumA$pct_change_upper),
        sprintf("Stage A avg monthly effect (per %d days >%d): %.3f%% [%.3f, %.3f]",
            SCALE_PER, THRESHOLD, avgA$pct_change, avgA$pct_change_lower, avgA$pct_change_upper)
    )
}

if (run_stageB) {
    log_lines <- c(
        log_lines,
        sprintf("SEs: %s", attr(modelB, "vcov_type")),
        sprintf("Stage B — AIC: %.1f | PM2.5 edf: %.2f/%d | elapsed: %.1f min",
            AIC(modelB), sum(modelB$edf[grepl("dl_mat", names(coef(modelB)))]),
            LAG_K, attr(modelB, "elapsed_min")),
        sprintf("Stage B cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
            SCALE_PER, THRESHOLD, cumB$pct_change, cumB$pct_change_lower, cumB$pct_change_upper),
        sprintf("Stage B avg monthly effect (per %d days >%d): %.3f%% [%.3f, %.3f]",
            SCALE_PER, THRESHOLD, avgB$pct_change, avgB$pct_change_lower, avgB$pct_change_upper)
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
