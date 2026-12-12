# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Penalized Spline DLM - Threshold Exceedance (bam, paraPen)
# ------------------------------------------------------------------------------
# Description:
# Fits a distributed lag model for threshold exceedance counts (e.g., number of
# days exceeding a PM2.5 threshold) using a penalized P-spline basis over the
# lag dimension, fitted via mgcv::bam() with paraPen. The smoothing parameter
# is estimated via fREML.
#
# Municipality, state×year, and state×month are included as parametric factor
# terms (true fixed effects — no shrinkage).
#
# Multi-stage approach:
#   Stage A: Exceedance only (no climate covariates) — OPTIONAL, off by default
#   Stage B: Exceedance + temperature + precipitation (climate as unpenalized cross-basis)
#   Stage C: Stage B + NO2 exceedance >25 (penalized P-spline over lag)
#   Stage D: Stage B + NO2 exceedance >40 (penalized P-spline over lag)
#
# Outputs (each run in its own timestamped folder):
#   {PANEL_RESULTS}/spline_dlm_threshold_penalized/
#   └── {YYYYMMDD_HHMMSS}_penalized[_{suffix}]/
#       ├── README.txt
#       ├── models/
#       ├── results/
#       ├── plots/
#       └── log/
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================

# GFED primary; the qfed CHPC job sets PM25_SOURCE=wildfire (QFED2.5 panel)
if (!nzchar(Sys.getenv("PM25_SOURCE"))) Sys.setenv(PM25_SOURCE = "GFED_fire")
PM25_SOURCE <- Sys.getenv("PM25_SOURCE")

source(here::here("00_config/init.R"))

# ==============================================================================
# USER CONFIGURATION — edit these before each run
# ==============================================================================

# --- Stage toggles ---
RUN_STAGE_A <- FALSE # Stage A: exceedance only (no climate)
RUN_STAGE_C <- as.logical(Sys.getenv("RUN_STAGE_C", "FALSE"))  # Stage C: Stage B + NO2 > NO2_THRESHOLD_C; CHPC no2 job sets it
# STAGE_B_REF_RUN: name of a finished main run folder (under
#   spline_dlm_threshold_penalized/) whose Stage B lag-response is reused
#   instead of refitting Stage B, so a NO2 co-pollutant run only fits Stage C.
#   It must share threshold, k, lag window, FE and sample. "" (default) = fit Stage B.
STAGE_B_REF_RUN <- Sys.getenv("STAGE_B_REF_RUN", "")
FIT_STAGE_B <- STAGE_B_REF_RUN == ""
RUN_STAGE_D <- FALSE  # Stage D: Stage B + NO2 > NO2_THRESHOLD_D

# --- Exposure definition ---
POLLUTANT_TYPE <- "PM2.5" # pollutant label (used in titles/docs)
THRESHOLD <- as.integer(Sys.getenv("THRESHOLD", "25")) # exceedance threshold (e.g., 15, 25, 35); CHPC jobs set THRESHOLD
TYPE_CLEAN <- tolower(gsub("[^A-Za-z0-9]", "", POLLUTANT_TYPE)) # -> "pm25"

# --- NO2 configuration ---
NO2_THRESHOLD_C <- 25 # NO2 threshold for Stage C
NO2_THRESHOLD_D <- 40 # NO2 threshold for Stage D
NO2_LAG_K <- 8 # Basis dimension for NO2 penalized P-spline

# --- Response distribution ---
# "poisson" : Poisson GLM with log link (original/default).
# "nb"      : Negative binomial via mgcv::nb() — theta estimated by fREML.
#             Use when DHARMa shows overdispersion / mild zero-inflation in
#             the Poisson fit. NB forces discrete=FALSE in bam() because
#             discrete estimation does not support iterative theta updates.
MODEL_FAMILY <- "poisson"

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

# --- Fixed-effect structure (time dimension) ---
# All options keep municipality FEs; they differ in how the time block controls
# time-varying confounding:
#   "additive"          : state×year + state×month (default; the settled spec).
#   "region_year_month" : a single SATURATED region×year×month FE (5 macro-regions
#                         × months, roughly 1,260 levels). Absorbs region-level
#                         time-varying confounding and most of the common
#                         residual temporal structure flagged by the ACF
#                         diagnostic, at moderate cost. A middle ground.
#   "state_year_month"  : a single SATURATED state×year×month FE (roughly 6,800
#                         levels). Strongest control -- absorbs ALL state-level
#                         time-varying confounding -- but substantially slower
#                         and far more memory-hungry (bam does not absorb FEs),
#                         and CIs widen the most.
# The saturated options nest the additive FEs and narrow identification to
# within-(region|state)-month variation across municipalities.
TIME_FE <- "additive"
stopifnot(TIME_FE %in% c("additive", "region_year_month", "state_year_month"))

# --- Sample restrictions ---
# "full" : apply all clean_panel_data() filters (population, zero-frac,
#          PM2.5 coverage, lag completeness, reporting consistency).
# "none" : skip clean_panel_data(). Only drops the first MAX_LAG months per
#          municipality (lag incompleteness) and rows with NA lat/lon
#          (required for Conley SEs). Maximizes sample size.
CLEAN_MODE <- "full"

# --- Covariates ---
# INCLUDE_PANDEMIC_PHASE = TRUE adds a 5-level pandemic-phase factor
# (pre_pandemic, wave1_ancestral, wave2_gamma, wave3_omicron, post_acute)
# as a covariate in the model. See add_pandemic_phase() for the date cutoffs.
INCLUDE_PANDEMIC_PHASE <- TRUE
ADDITIONAL_COVARS <- c(
    "prop_geneXpert",
    if (INCLUDE_PANDEMIC_PHASE) "state_pandemic_phase"
)

# --- Sensitivity toggles (independent; combine freely) ---
# FIT_WINDOW_START / FIT_WINDOW_END: restrict the fit window to an arbitrary
#   date range. NULL leaves the corresponding config.R global (START_DATE /
#   END_DATE) untouched; set either or both to a "YYYY-MM-DD" string (or Date)
#   to override just that edge. Because the lag columns are pre-built in the
#   panel, moving the window start forward keeps each retained row's full
#   exposure lag history -- no warm-up year is lost. Examples:
#     FIT_WINDOW_START <- "2010-01-01"                 # 2010 onward
#     FIT_WINDOW_START <- "2015-01-01"; FIT_WINDOW_END <- "2019-12-31"  # 2015-2019
#     FIT_WINDOW_END   <- "2019-12-31"                 # pre-pandemic cut-off
# RESTRICT_FROM_2015: legacy convenience shorthand for FIT_WINDOW_START =
#   2015-01-01 (national GeneXpert rollout largely complete by then). Kept for
#   backward compatibility; it only sets the start edge if FIT_WINDOW_START has
#   not already been set above, so an explicit FIT_WINDOW_START wins.
# DROP_GENEXPERT: drop prop_geneXpert from the covariate set (propagates to
#   every stage), e.g. when diagnostic-capacity scale-up is not being treated
#   as a time-varying confounder.
# All default NULL/FALSE = primary spec untouched. Each distinct window /
#   covariate combination lands in its own suffixed run folder.
# Env knobs FIT_WINDOW_START / FIT_WINDOW_END ("YYYY-MM-DD") set either edge
# from the CHPC JOBS list (period-split jobs); unset/empty = NULL.
FIT_WINDOW_START   <- if (nzchar(Sys.getenv("FIT_WINDOW_START"))) Sys.getenv("FIT_WINDOW_START") else NULL
FIT_WINDOW_END     <- if (nzchar(Sys.getenv("FIT_WINDOW_END")))   Sys.getenv("FIT_WINDOW_END")   else NULL
RESTRICT_FROM_2015 <- FALSE
DROP_GENEXPERT     <- as.logical(Sys.getenv("DROP_GENEXPERT", "FALSE"))
# EXCLUDE_NEVER_EXPOSED: drop municipalities whose exposure lags are zero in
#   every fitted row (never above THRESHOLD over the lag window). They add no
#   exposure contrast and enter only through the FEs and climate terms (R4-4).
EXCLUDE_NEVER_EXPOSED <- as.logical(Sys.getenv("EXCLUDE_NEVER_EXPOSED", "FALSE"))
if (RESTRICT_FROM_2015 && is.null(FIT_WINDOW_START)) {
    FIT_WINDOW_START <- as.Date("2015-01-01")
}
# Apply the window overrides on top of the config.R globals for this run.
if (!is.null(FIT_WINDOW_START)) START_DATE <- as.Date(FIT_WINDOW_START)
if (!is.null(FIT_WINDOW_END))   END_DATE   <- as.Date(FIT_WINDOW_END)
stopifnot(START_DATE <= END_DATE)
if (DROP_GENEXPERT) {
    ADDITIONAL_COVARS <- setdiff(ADDITIONAL_COVARS, "prop_geneXpert")
}
# A window ending before the first pandemic phase (2020-03) leaves
# state_pandemic_phase with one level per state, i.e. a state constant that is
# collinear with the municipality FE -> drop the covariate (and the _phaseFE
# folder tag, via pandemic_phase = INCLUDE_PANDEMIC_PHASE below).
PANDEMIC_PHASE_AUTO_DROPPED <- INCLUDE_PANDEMIC_PHASE && END_DATE < as.Date("2020-03-01")
if (PANDEMIC_PHASE_AUTO_DROPPED) {
    INCLUDE_PANDEMIC_PHASE <- FALSE
    ADDITIONAL_COVARS <- setdiff(ADDITIONAL_COVARS, "state_pandemic_phase")
}

# --- Family object (derived from MODEL_FAMILY) ---
stopifnot(MODEL_FAMILY %in% c("poisson", "nb"))
family_obj <- switch(MODEL_FAMILY,
    poisson = poisson(link = "log"),
    nb      = mgcv::nb(link = "log")
)
# discrete=TRUE is off for the DLM fits (exact, non-binned estimator). It also only
# works with Poisson here; nb() needs iterative theta.
USE_DISCRETE <- FALSE

# --- Per-run identification ---
# suffix:      appended to folder name
# description: free-text rationale saved as README.txt in the run folder
# FE tag makes the output folder self-identifying so a saturated-FE sensitivity
# run sits alongside the primary additive-FE run instead of overwriting it.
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
    "Penalized P-spline DLM (%s): %s > %d exceedance, k=%d, lag months %d-%d, FE=%s",
    MODEL_FAMILY, POLLUTANT_TYPE, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG, FE_LABEL
)
# Runs from 2026-11-22 on use the corrected Conley scores (other terms
# partialled out, paneldlm 364a3c2) and ns lag bases with an intercept
# (paneldlm 21658d2); earlier runs used the legacy versions of both.
RUN_DESCRIPTION <- paste0(RUN_DESCRIPTION,
    "; Conley scores with FE/covariates partialled out; climate ns lag bases with intercept")
# Custom fit window -> self-identifying suffix + description note. The plain
# RESTRICT_FROM_2015 case (start = 2015-01-01, no end override) keeps its
# historical "_from2015" tag so those runs sit alongside earlier ones; any
# other window gets a "_winYYYYMM_YYYYMM" tag (an unset edge shows as "open").
if (!is.null(FIT_WINDOW_START) || !is.null(FIT_WINDOW_END)) {
    is_plain_2015 <- RESTRICT_FROM_2015 && is.null(FIT_WINDOW_END) &&
        !is.null(FIT_WINDOW_START) && as.Date(FIT_WINDOW_START) == as.Date("2015-01-01")
    if (is_plain_2015) {
        RUN_SUFFIX <- paste0(RUN_SUFFIX, "_from2015")
        RUN_DESCRIPTION <- paste0(RUN_DESCRIPTION,
            " | SENSITIVITY: fit window >= 2015-01-01")
    } else {
        start_tag <- if (!is.null(FIT_WINDOW_START)) format(as.Date(FIT_WINDOW_START), "%Y%m") else "open"
        end_tag   <- if (!is.null(FIT_WINDOW_END))   format(as.Date(FIT_WINDOW_END),   "%Y%m") else "open"
        RUN_SUFFIX <- paste0(RUN_SUFFIX, sprintf("_win%s_%s", start_tag, end_tag))
        RUN_DESCRIPTION <- paste0(RUN_DESCRIPTION,
            sprintf(" | SENSITIVITY: fit window %s to %s",
                if (!is.null(FIT_WINDOW_START)) as.character(as.Date(FIT_WINDOW_START)) else "config start",
                if (!is.null(FIT_WINDOW_END))   as.character(as.Date(FIT_WINDOW_END))   else "config end"))
    }
}
if (DROP_GENEXPERT) {
    RUN_SUFFIX <- paste0(RUN_SUFFIX, "_noGX")
    RUN_DESCRIPTION <- paste0(RUN_DESCRIPTION,
        " | SENSITIVITY: prop_geneXpert dropped")
}
if (PANDEMIC_PHASE_AUTO_DROPPED) {
    RUN_DESCRIPTION <- paste0(RUN_DESCRIPTION,
        " | state_pandemic_phase dropped (window ends before 2020-03, single level)")
}
if (EXCLUDE_NEVER_EXPOSED) {
    RUN_SUFFIX <- paste0(RUN_SUFFIX, "_everExposed")
    RUN_DESCRIPTION <- paste0(RUN_DESCRIPTION,
        " | SENSITIVITY: never-exposed municipalities excluded")
}
if (RUN_STAGE_C) {
    RUN_SUFFIX <- paste0(RUN_SUFFIX, "_no2C")
    RUN_DESCRIPTION <- paste0(RUN_DESCRIPTION,
        sprintf(" | Stage C: NO2 > %d co-pollutant adjustment", NO2_THRESHOLD_C))
}

cat("==============================================================\n")
cat(sprintf("PENALIZED SPLINE DLM (bam, paraPen): %s > %d EXCEEDANCE\n", POLLUTANT_TYPE, THRESHOLD))
cat(sprintf("Family: %s\n", MODEL_FAMILY))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY SETUP
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized")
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
    paste0("spline_dlm_threshold_penalized_run_", run_timestamp, ".txt")
)
log_lines <- character()



# ==============================================================================
# 2. LOAD AND PREPARE DATA
# ==============================================================================
# Done before write_run_readme() so the recorded START_DATE / END_DATE
# reflect the *actual* date range bam will fit on (post lag-completeness
# and any cleaning), not just the configured filter window.

log_msg("Loading analysis data...")

analysis_data <- readRDS(file.path(
    DATA_PROCESSED, "panel_regression_data",
    REGRESSION_DATA
)) %>%
    filter(date_month >= START_DATE & date_month <= END_DATE)

if (CLEAN_MODE == "full") {
    log_msg("Applying clean_panel_data() — full sample restrictions.")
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
} else {
    log_msg("CLEAN_MODE = 'none': dropping rows with an incomplete exposure lag window + NA lat/lon + non-positive/NA population.")
    n_before <- nrow(analysis_data)
    # A row lacks a valid lag window only when its pre-built exposure lag
    # columns are NA -- i.e. the first MAX_LAG months of each muni's
    # *full-panel* series. Test NA-completeness on those columns directly
    # rather than slicing off the first MAX_LAG rows by position: the lag
    # columns are pre-built over the whole 2003-2023 panel, so after a
    # forward-shifted FIT_WINDOW_START a positional slice would wrongly drop
    # early in-window rows (e.g. 2015-2016) whose lags are fully populated
    # from the pre-window months. Requiring lags MIN_LAG:MAX_LAG (the ones the
    # model uses) to be non-NA is the correct, window-invariant test.
    exceed_lag_cols <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD,
        "_dist_lag", MIN_LAG:MAX_LAG, "mo")
    stopifnot(all(exceed_lag_cols %in% names(analysis_data)))
    analysis_df <- analysis_data %>%
        filter(dplyr::if_all(dplyr::all_of(exceed_lag_cols), ~ !is.na(.x))) %>%
        filter(!is.na(lat), !is.na(lon),
               !is.na(population), population > 0)
    log_msg(sprintf("  %d -> %d rows (dropped %d)",
        n_before, nrow(analysis_df), n_before - nrow(analysis_df)))
}

if (EXCLUDE_NEVER_EXPOSED) {
    exceed_lag_cols <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD,
        "_dist_lag", MIN_LAG:MAX_LAG, "mo")
    row_exposed <- rowSums(as.matrix(analysis_df[exceed_lag_cols]) > 0, na.rm = TRUE) > 0
    ever_exposed <- tapply(row_exposed, as.character(analysis_df$code_municip), any)
    n_never <- sum(!ever_exposed)
    analysis_df <- analysis_df[as.character(analysis_df$code_municip) %in%
        names(ever_exposed)[ever_exposed], ]
    log_msg(sprintf("EXCLUDE_NEVER_EXPOSED: dropped %d of %d municipalities (%.1f%%) never above %d in the lag window; %d rows remain.",
        n_never, length(ever_exposed), 100 * n_never / length(ever_exposed),
        THRESHOLD, nrow(analysis_df)))
}

# Actual fit window: the rows bam will see after CLEAN_MODE processing.
ACTUAL_START_DATE <- as.Date(min(analysis_df$date_month))
ACTUAL_END_DATE   <- as.Date(max(analysis_df$date_month))

# TB cases covered by the fitted panel = sum of the outcome over every
# muni-month bam will see. Distinct from the muni-month ROW count (a balanced
# panel pins rows to munis x months, so rows never reach the case total);
# report and save it so the epidemiological N is unambiguous in the run record.
# Count only rows bam keeps: rows with an incomplete lag history (the first
# MAX_LAG months, 2003-04) or NA model inputs are dropped at fit time, so a
# plain sum over analysis_df overstates the fitted N (22 Nov run: 1,670,743
# vs 1,504,346 fitted = Table 1).
.fit_cols <- intersect(
    c(OUTCOME_VAR, "population",
      paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo"),
      paste0("avg_temp_mean_lag",   1:MAX_LAG, "mo"),
      paste0("avg_precip_mean_lag", 1:MAX_LAG, "mo"),
      ADDITIONAL_COVARS),
    names(analysis_df))
.fit_rows <- stats::complete.cases(as.data.frame(analysis_df)[, .fit_cols, drop = FALSE])
N_TB_CASES <- sum(analysis_df[[OUTCOME_VAR]][.fit_rows])

write_run_readme(
    run_dir     = run_dirs$run_dir,
    script_name = "run_spline_threshold_penalized.R",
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
        "TIME_FE"           = TIME_FE,
        "ADDITIONAL_COVARS" = ADDITIONAL_COVARS,
        "RUN_STAGE_A"       = RUN_STAGE_A,
        "RUN_STAGE_C"       = RUN_STAGE_C,
        "RUN_STAGE_D"       = RUN_STAGE_D,
        "OUTCOME_VAR"       = OUTCOME_VAR,
        "N_TB_CASES"        = format(N_TB_CASES, big.mark = ","),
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

# --- Fixed-effect term set (selected by TIME_FE above) ---
# Saturated time FEs are built by interacting guaranteed-present columns rather
# than depending on raw year/month columns surviving the panel build:
#   * state×year×month via interaction(state_year, state_month) -- both factors
#     already carry the state, so their interaction uniquely identifies
#     (state, year, month).
#   * region×year×month via interaction(region, date_month), where region is the
#     IBGE macro-region mapped from abbrev_state.
# state_year / state_month are left on analysis_df either way so
# save_bam_diagnostics() can still key the residual series on date_month.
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
    # IBGE 5 macro-regions from the 27 state abbreviations.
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
        fe_terms = FE_TERMS,
        conley_cutoff = CONLEY_CUTOFF,
        conley_lat = "lat",
        conley_lon = "lon",
        nthreads = NTHREADS,
        pop_weights = pop_wts,
        family = family_obj,
        use_discrete = USE_DISCRETE,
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
        file.path(run_dirs$results_dir, "diagnostics_stageA.rds"),
        cb_prefixes = "dl_mat")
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
        ylab = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER),
        title = bquote("Lag-Response:" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~ "exceedance" %->% "TB (penalized, no climate)")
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

    if (FIT_STAGE_B) {
        # --- Build formula + paraPen dynamically ---
        # Penalized blocks contribute a single matrix term to the RHS and a
        # penalty matrix to paraPen; unpenalized cross-bases contribute their
        # cb_b1...cb_bk scalar columns and no paraPen entry.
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

        # Pre-fit data sanity check. Catches the conditions that produce a
        # non-finite deviance during bgam.fit: NA / non-positive population
        # (offset blows up to -Inf / NaN), NA outcome, NA dl_mat rows, etc.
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

        # Conley vcov for the PM2.5 block (the exposure of interest)
        if (!is.null(CONLEY_CUTOFF)) {
            attr(modelB, "conley_vcov") <- vcov_conley_bam(
                model = modelB, data = cb_precip$data,
                cutoff = CONLEY_CUTOFF, dl_prefix = "dl_mat",
                lat = "lat", lon = "lon", verbose = TRUE
            )
            attr(modelB, "vcov_type") <- conley_vcov_label(attr(modelB, "conley_vcov"), CONLEY_CUTOFF)
            attr(modelB, "conley_partial_out") <- isTRUE(attr(attr(modelB, "conley_vcov"), "partial_out"))
            log_msg(sprintf("Stage B SEs: %s", attr(modelB, "vcov_type")))
            append_run_readme_section(run_dirs$run_dir, "Conley estimator (Stage B)",
                              attr(modelB, "vcov_type"))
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

        # Cross-basis blocks to persist for the posterior-predictive ACF envelope.
        # Penalized blocks are stored as matrix columns; unpenalized cross-bases
        # appear as the scalar columns cb_temp$cb_names / cb_precip$cb_names.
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
            title_suffix     = "",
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
            title = bquote("Lag-Response:" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~ "exceedance" %->% "TB (penalized, climate adjusted)")
        )
        ggsave(file.path(run_dirs$plots_dir, "lag_response_stageB.pdf"),
            p_stageB,
            width = 8, height = 5, dpi = 300
        )
        log_msg("✓ Stage B lag-response plot saved")

        # --- Conley cutoff sensitivity sweep (single fit, multiple kernels) ------
        # The fitted coefficients are identical across cutoffs; only the Conley
        # spatial-HAC vcov (hence the CIs) changes with the distance kernel. So we
        # re-run vcov_conley_bam() at each cutoff on the SAME modelB and re-extract
        # the lag-response -- no refit needed. The primary 300 km plot above is left
        # untouched; this adds ONE extra faceted comparison plot plus a CSV table.
        if (!is.null(CONLEY_CUTOFF)) {
            CONLEY_CUTOFF_LADDER <- sort(unique(c(150, 300, 500, CONLEY_CUTOFF)))
            log_msg(sprintf("\nConley cutoff sweep: %s km (single fit, re-kerneled)",
                paste(CONLEY_CUTOFF_LADDER, collapse = ", ")))

            mk_cutoff_label <- function(cut) {
                if (cut == CONLEY_CUTOFF) sprintf("Conley cutoff: %d km (primary)", cut)
                else sprintf("Conley cutoff: %d km", cut)
            }
            cutoff_levels <- vapply(CONLEY_CUTOFF_LADDER, mk_cutoff_label, character(1))

            sweep_curves <- lapply(CONLEY_CUTOFF_LADDER, function(cut) {
                vc <- vcov_conley_bam(
                    model = modelB, data = cb_precip$data,
                    cutoff = cut, dl_prefix = "dl_mat",
                    lat = "lat", lon = "lon", verbose = FALSE
                )
                lc <- extract_lag_response_bam(
                    model = modelB, lag_basis = pl_B$lag_basis, cb_names = NULL,
                    dl_prefix = pl_B$dl_prefix, lag_positions = pl_B$lag_positions,
                    scale_per = SCALE_PER, vcov_override = vc
                )
                cumc <- attr(lc, "cumulative")
                list(curve = lc, cum = cumc,
                     avg = avg_from_cumulative(cumc, nrow(lc)), cutoff = cut,
                     partial_out = isTRUE(attr(vc, "partial_out")))
            })

            # Faceted lag-response: point estimate is identical across facets; the
            # ribbon (95% CI) is the only thing that changes with the cutoff.
            sweep_df <- do.call(rbind, lapply(sweep_curves, function(s) {
                data.frame(
                    lag              = s$curve$lag,
                    pct_change       = s$curve$pct_change,
                    pct_change_lower = s$curve$pct_change_lower,
                    pct_change_upper = s$curve$pct_change_upper,
                    cutoff_km        = s$cutoff,
                    facet_label      = factor(mk_cutoff_label(s$cutoff),
                                              levels = cutoff_levels)
                )
            }))

            p_sweep <- ggplot(sweep_df, aes(x = lag, y = pct_change)) +
                geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
                geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
                    fill = COLOR_PRIMARY, alpha = 0.25) +
                geom_line(color = COLOR_PRIMARY, linewidth = 1.1) +
                geom_point(color = COLOR_PRIMARY, size = 1.6) +
                facet_wrap(~ facet_label, nrow = 1) +
                scale_x_continuous(breaks = seq(MIN_LAG, MAX_LAG, by = 3)) +
                labs(
                    x = "Lag (months)",
                    y = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER),
                    title = bquote("Conley cutoff sensitivity:" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~ "exceedance" %->% "TB"),
                    subtitle = "Identical point estimates; ribbons are 95% CIs from the spatial-HAC vcov at each cutoff"
                ) +
                theme_project(base_size = 12) +
                theme(
                    panel.grid.minor = element_blank(),
                    plot.title = element_text(face = "bold"),
                    plot.subtitle = element_text(color = "gray40", size = 10)
                )
            ggsave(file.path(run_dirs$plots_dir, "lag_response_stageB_conley_cutoff_sweep.pdf"),
                p_sweep,
                width = 4 * length(CONLEY_CUTOFF_LADDER), height = 5, dpi = 300)
            saveRDS(sweep_df,
                file.path(run_dirs$results_dir, "conley_cutoff_sweep_stageB.rds"))
            log_msg("✓ Stage B Conley cutoff sweep (faceted) plot saved")

            # Summary table: avg-monthly + cumulative effect and CI at each cutoff.
            sweep_table <- do.call(rbind, lapply(sweep_curves, function(s) {
                data.frame(
                    cutoff_km            = s$cutoff,
                    avg_pct              = s$avg$pct_change,
                    avg_pct_lower        = s$avg$pct_change_lower,
                    avg_pct_upper        = s$avg$pct_change_upper,
                    cumulative_pct       = s$cum$pct_change,
                    cumulative_pct_lower = s$cum$pct_change_lower,
                    cumulative_pct_upper = s$cum$pct_change_upper,
                    conley_partial_out   = s$partial_out
                )
            }))
            write.csv(sweep_table,
                file.path(run_dirs$results_dir, "conley_cutoff_sweep_stageB.csv"),
                row.names = FALSE)
            for (i in seq_len(nrow(sweep_table))) {
                log_msg(sprintf(
                    "  cutoff %3d km | avg %.3f%% [%.3f, %.3f] | cumulative %.2f%% [%.2f, %.2f]",
                    sweep_table$cutoff_km[i],
                    sweep_table$avg_pct[i], sweep_table$avg_pct_lower[i], sweep_table$avg_pct_upper[i],
                    sweep_table$cumulative_pct[i], sweep_table$cumulative_pct_lower[i],
                    sweep_table$cumulative_pct_upper[i]
                ))
            }
        } else {
            log_msg("Conley cutoff sweep skipped (CONLEY_CUTOFF is NULL).")
        }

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
        # Reuse Stage B from a finished main run: only its lag-response is
        # needed (for the Stage B vs C comparison), so skip the refit.
        stageB_ref_dir <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized", STAGE_B_REF_RUN)
        stageB_ref_suffix <- sprintf("%s_exceed%d_k%d_lag%d_%d_%s",
            MODEL_FAMILY, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG, FE_TAG)
        stopifnot(dir.exists(stageB_ref_dir),
                  grepl(paste0(stageB_ref_suffix, "(_phaseFE)?$"), STAGE_B_REF_RUN))
        check_stageB_reference(
            stageB_ref_dir,
            expect = list(PM25_SOURCE = PM25_SOURCE,
                          MODEL_FAMILY = MODEL_FAMILY,
                          THRESHOLD = THRESHOLD,
                          MIN_LAG = MIN_LAG,
                          MAX_LAG = MAX_LAG,
                          LAG_K = LAG_K,
                          SCALE_PER = SCALE_PER,
                          TEMP_LAG_DF = TEMP_LAG_DF,
                          PRECIP_LAG_DF = PRECIP_LAG_DF,
                          CONLEY_CUTOFF = CONLEY_CUTOFF,
                          CLEAN_MODE = CLEAN_MODE,
                          USE_POP_WEIGHTS = USE_POP_WEIGHTS,
                          TIME_FE = TIME_FE,
                          ADDITIONAL_COVARS = ADDITIONAL_COVARS,
                          START_DATE = as.character(ACTUAL_START_DATE),
                          END_DATE = as.character(ACTUAL_END_DATE)),
            n_rows = nrow(analysis_df),
            vintage_marker = "Conley scores with FE/covariates partialled out")
        lag_curveB <- readRDS(file.path(stageB_ref_dir, "results", "lag_response_stageB.rds"))
        if (!is.null(attr(lag_curveB, "scale_per"))) {
            stopifnot(attr(lag_curveB, "scale_per") == SCALE_PER)
        }
        cumB <- attr(lag_curveB, "cumulative")
        avgB <- avg_from_cumulative(cumB, nrow(lag_curveB))
        edf_exceed_B <- NA_real_
        saveRDS(lag_curveB, file.path(run_dirs$results_dir, "lag_response_stageB.rds"))
        log_msg(sprintf("Stage B NOT refitted: lag-response reused from %s", STAGE_B_REF_RUN))
        log_msg(sprintf(
            "Stage B avg monthly effect (per %d days >%d): %.3f%% [%.3f, %.3f]",
            SCALE_PER, THRESHOLD, avgB$pct_change, avgB$pct_change_lower, avgB$pct_change_upper
        ))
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
    rhs_C <- paste(c(
        "0 + dl_mat", "dl_no2",
        stageB_climate_covars, FE_TERMS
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
        family = family_obj,
        method = "fREML",
        discrete = USE_DISCRETE,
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
        attr(modelC, "vcov_type") <- conley_vcov_label(conley_C_pm, CONLEY_CUTOFF)
        attr(modelC, "conley_partial_out") <- isTRUE(attr(conley_C_pm, "partial_out")) &&
            isTRUE(attr(conley_C_no2, "partial_out"))
        log_msg(sprintf("Stage C SEs: PM2.5 %s | NO2 %s", attr(modelC, "vcov_type"),
                        conley_vcov_label(conley_C_no2, CONLEY_CUTOFF)))
        append_run_readme_section(run_dirs$run_dir, "Conley estimator (Stage C)",
                          c(paste("PM2.5 block:", attr(modelC, "vcov_type")),
                            paste("NO2 block:", conley_vcov_label(conley_C_no2, CONLEY_CUTOFF))))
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

    stageC_env_prefixes <- c(
        "dl_mat", "dl_no2",
        if (TEMP_PENALIZED) "temp_cb"   else cb_temp$cb_names,
        if (PRECIP_PENALIZED) "precip_cb" else cb_precip$cb_names
    )
    save_bam_diagnostics(modelC, pl_C_no2$data,
        file.path(run_dirs$results_dir, "diagnostics_stageC.rds"),
        cb_prefixes = stageC_env_prefixes)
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
        ylab = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER),
        title = bquote("Lag-Response: NO2 >" ~ .(NO2_THRESHOLD_C) ~ "exceedance" %->% "TB")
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
        stageB_climate_covars, FE_TERMS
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
        family = family_obj,
        method = "fREML",
        discrete = USE_DISCRETE,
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
        attr(modelD, "vcov_type") <- conley_vcov_label(conley_D_pm, CONLEY_CUTOFF)
        attr(modelD, "conley_partial_out") <- isTRUE(attr(conley_D_pm, "partial_out")) &&
            isTRUE(attr(conley_D_no2, "partial_out"))
        log_msg(sprintf("Stage D SEs: PM2.5 %s | NO2 %s", attr(modelD, "vcov_type"),
                        conley_vcov_label(conley_D_no2, CONLEY_CUTOFF)))
        append_run_readme_section(run_dirs$run_dir, "Conley estimator (Stage D)",
                          c(paste("PM2.5 block:", attr(modelD, "vcov_type")),
                            paste("NO2 block:", conley_vcov_label(conley_D_no2, CONLEY_CUTOFF))))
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

    stageD_env_prefixes <- c(
        "dl_mat", "dl_no2",
        if (TEMP_PENALIZED) "temp_cb"   else cb_temp$cb_names,
        if (PRECIP_PENALIZED) "precip_cb" else cb_precip$cb_names
    )
    save_bam_diagnostics(modelD, pl_D_no2$data,
        file.path(run_dirs$results_dir, "diagnostics_stageD.rds"),
        cb_prefixes = stageD_env_prefixes)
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
        ylab = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER),
        title = bquote("Lag-Response: NO2 >" ~ .(NO2_THRESHOLD_D) ~ "exceedance" %->% "TB")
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
if (run_stageB && FIT_STAGE_B) {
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

# Negative-binomial dispersion theta. mgcv::nb() exposes the estimate via
# family$getTheta(TRUE); returns NA when the fit is Poisson (no theta).
get_nb_theta <- function(model) {
    fam <- model$family
    if (is.null(fam) || is.null(fam$getTheta)) return(NA_real_)
    tryCatch(as.numeric(fam$getTheta(TRUE)),
             error = function(e) NA_real_)
}

if (RUN_STAGE_A) {
    log_msg("Stage A summary:")
    print(summary(modelA))

    log_msg(sprintf(
        "\nStage A — AIC: %.1f | Deviance explained: %.1f%%",
        AIC(modelA), summary(modelA)$dev.expl * 100
    ))

    edf_exceed <- sum(modelA$edf[grepl("dl_mat", names(coef(modelA)))])
    log_msg(sprintf("Stage A — Effective df for PM2.5 lag term: %.2f (of %d basis functions)", edf_exceed, LAG_K))

    theta_A <- get_nb_theta(modelA)
    if (!is.na(theta_A)) {
        log_msg(sprintf("Stage A — NB theta: %.4f  (mean = mu + mu^2 / theta; smaller theta = more overdispersion)", theta_A))
    }

    log_msg("\nLag-specific effects — Stage A:")
    lag_curveA %>%
        mutate(sig = ifelse(pct_change_lower > 0 | pct_change_upper < 0, "*", " ")) %>%
        select(lag, pct_change, pct_change_lower, pct_change_upper, rr, sig) %>%
        print(digits = 4)
}

if (run_stageB && FIT_STAGE_B) {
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

    theta_B <- get_nb_theta(modelB)
    if (!is.na(theta_B)) {
        log_msg(sprintf("Stage B — NB theta: %.4f  (mean = mu + mu^2 / theta; smaller theta = more overdispersion)", theta_B))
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

    theta_C <- get_nb_theta(modelC)
    if (!is.na(theta_C)) {
        log_msg(sprintf("Stage C — NB theta: %.4f  (mean = mu + mu^2 / theta; smaller theta = more overdispersion)", theta_C))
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

    theta_D <- get_nb_theta(modelD)
    if (!is.na(theta_D)) {
        log_msg(sprintf("Stage D — NB theta: %.4f  (mean = mu + mu^2 / theta; smaller theta = more overdispersion)", theta_D))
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
    sprintf("  Model family:          %s", MODEL_FAMILY),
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
    theta_A_summary <- get_nb_theta(modelA)
    log_lines <- c(
        log_lines,
        sprintf("SEs: %s", attr(modelA, "vcov_type")),
        sprintf(
            "Stage A — AIC: %.1f | PM2.5 edf: %.2f/%d%s | elapsed: %.1f min",
            AIC(modelA), sum(modelA$edf[grepl("dl_mat", names(coef(modelA)))]),
            LAG_K,
            if (!is.na(theta_A_summary)) sprintf(" | NB theta: %.4f", theta_A_summary) else "",
            attr(modelA, "elapsed_min")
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

if (run_stageB && FIT_STAGE_B) {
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
    theta_B_summary <- get_nb_theta(modelB)
    if (!is.na(theta_B_summary)) {
        edf_parts_B <- c(edf_parts_B, sprintf("NB theta: %.4f", theta_B_summary))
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
    theta_C_summary <- get_nb_theta(modelC)
    if (!is.na(theta_C_summary)) {
        edf_parts_C <- c(edf_parts_C, sprintf("NB theta: %.4f", theta_C_summary))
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
    theta_D_summary <- get_nb_theta(modelD)
    if (!is.na(theta_D_summary)) {
        edf_parts_D <- c(edf_parts_D, sprintf("NB theta: %.4f", theta_D_summary))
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
