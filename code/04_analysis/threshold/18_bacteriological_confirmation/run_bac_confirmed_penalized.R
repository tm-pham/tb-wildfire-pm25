# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Penalized Spline DLM - Threshold Exceedance, bacteriologically
#        confirmed cases only (sensitivity analysis)
# ------------------------------------------------------------------------------
# Description:
# Re-fits the headline Stage B penalized P-spline DLM (PM2.5 exceedance +
# temperature + precipitation) on the panel of bacteriologically-confirmed
# TB notifications only. Restricting to laboratory-confirmed cases tightens
# the case definition and tests robustness against case-detection effects
# that may differentially affect clinically-diagnosed cases.
#
# This is a sensitivity analysis. The model structure, fixed effects, Conley
# vcov, and lag basis are identical to the main analysis -- only the outcome
# variable changes: cases_bac_confirmed instead of total_cases.
#
# Prerequisite:
#   Run 02_data_processing/create_panel_data/09_prepare_bac_confirmed_panel_data.R
#   first to create
#   brazil_tb_pm25_{PM25_SOURCE}_collapsed_bac_confirmed_analysis_data.rds
#
# Run order:
#   1. code/02_data_processing/create_panel_data/09_prepare_bac_confirmed_panel_data.R
#   2. This script
#
# Outputs (each run in its own timestamped folder):
#   {PANEL_RESULTS}/bac_confirmed/
#   +-- {YYYYMMDD_HHMMSS}_penalized_bac_confirmed[_{suffix}]/
#       +-- README.txt
#       +-- models/
#       +-- results/
#       +-- plots/
#       +-- log/
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================

Sys.setenv(PM25_SOURCE = "GFED_fire")
PM25_SOURCE <- Sys.getenv("PM25_SOURCE")

# Which bac panel to fit (see 09_prepare_bac_confirmed_panel_data.R):
# "culture_xpert" (default) or "smear_inclusive".
BAC_RULE <- Sys.getenv("BAC_RULE", unset = "culture_xpert")
BAC_FILE_SUFFIX <- if (BAC_RULE == "culture_xpert") "" else paste0("_", BAC_RULE)

source(here::here("00_config/init.R"))

# ==============================================================================
# USER CONFIGURATION
# ==============================================================================

# --- Lag basis mode ---
USE_PENALIZED <- TRUE     # TRUE = penalized P-splines; FALSE = unpenalized ns()
LAG_DF        <- 3        # df for unpenalized ns (used when USE_PENALIZED = FALSE)

# --- Exposure definition ---
POLLUTANT_TYPE <- "PM2.5"
THRESHOLD <- 25
TYPE_CLEAN <- tolower(gsub("[^A-Za-z0-9]", "", POLLUTANT_TYPE))

# --- Model parameters ---
MAX_LAG <- 24
MIN_LAG <- 1
LAG_K <- 8
SCALE_PER <- 14
NTHREADS <- 1
TEMP_LAG_DF <- 3
PRECIP_LAG_DF <- 3
TEMP_PENALIZED   <- FALSE
PRECIP_PENALIZED <- FALSE
TEMP_LAG_K       <- 8
PRECIP_LAG_K     <- 8
SCALE_PER_TEMP   <- 5
SCALE_PER_PRECIP <- 10
CONLEY_CUTOFF <- 300
LAG_RANGE <- c(MIN_LAG, MAX_LAG)

# --- Population weighting ---
USE_POP_WEIGHTS <- FALSE

# --- Sample restrictions ---
# "full" : apply all clean_panel_data() filters.
# "none" : drop first MAX_LAG months per muni + NA lat/lon only.
CLEAN_MODE <- "full"

# --- Study period restriction ---
STUDY_START <- NULL   # e.g. as.Date("2008-01-01")
STUDY_END   <- NULL   # e.g. as.Date("2019-12-31")

# --- Covariates ---
INCLUDE_PANDEMIC_PHASE <- TRUE
ADDITIONAL_COVARS <- c(
    "prop_geneXpert",
    if (INCLUDE_PANDEMIC_PHASE) "state_pandemic_phase"
)

# --- Outcome (bacteriologically confirmed only) ---
OUTCOME_VAR_BAC <- "cases_bac_confirmed"
OUTCOME_LABEL   <- "bacteriologically confirmed TB"

# --- Per-run identification ---
basis_label <- if (USE_PENALIZED) sprintf("penalized_k%d", LAG_K) else sprintf("ns_df%d", LAG_DF)
RUN_SUFFIX <- sprintf("exceed%d_%s_lag%d_%d", THRESHOLD, basis_label, MIN_LAG, MAX_LAG)
RUN_DESCRIPTION <- sprintf(
    "Bac-confirmed sensitivity, spline DLM: %s > %d exceedance, %s, lag months %d-%d",
    POLLUTANT_TYPE, THRESHOLD, basis_label, MIN_LAG, MAX_LAG
)

cat("==============================================================\n")
cat(sprintf("BAC-CONFIRMED SENSITIVITY: %s > %d EXCEEDANCE\n",
    POLLUTANT_TYPE, THRESHOLD))
cat(sprintf("Outcome: %s\n", OUTCOME_VAR_BAC))
cat(sprintf("Basis: %s\n",
    if (USE_PENALIZED) paste0("Penalized P-spline, k=", LAG_K)
    else paste0("Unpenalized ns, df=", LAG_DF)))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY SETUP
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "bac_confirmed")
run_dirs <- create_run_output_dir(
    base_dir    = output_base,
    run_label   = paste0("penalized_bac_confirmed", BAC_FILE_SUFFIX),
    suffix      = RUN_SUFFIX,
    pandemic_phase = INCLUDE_PANDEMIC_PHASE
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(
    run_dirs$log_dir,
    paste0("bac_confirmed_run_", run_timestamp, ".txt")
)
log_lines <- character()


# ==============================================================================
# 2. LOAD BAC-CONFIRMED PANEL DATA
# ==============================================================================

bac_data_file <- file.path(
    DATA_PROCESSED, "panel_regression_data",
    sprintf("brazil_tb_pm25_%s_collapsed_bac_confirmed%s_analysis_data.rds",
            PM25_SOURCE, BAC_FILE_SUFFIX)
)

if (!file.exists(bac_data_file)) {
    stop(sprintf(
        "Bac-confirmed panel data not found: %s\nRun 09_prepare_bac_confirmed_panel_data.R first.",
        basename(bac_data_file)
    ))
}

log_msg("Loading bac-confirmed panel data...")
analysis_data <- readRDS(bac_data_file)

# Read the bac-confirmation rule from the panel-prep attribute (set by
# 09_prepare_bac_confirmed_panel_data.R). Falls back to a sentinel if the
# panel was produced before the attribute was added.
BAC_RULE_FIELDS <- attr(analysis_data, "bac_rule_fields")
if (is.null(BAC_RULE_FIELDS)) {
    BAC_RULE_FIELDS <- "<rule not recorded in panel attr — re-run 09_prepare_bac_confirmed_panel_data.R>"
}
log_msg(sprintf("Bac-confirmation rule (from panel attr): %s",
    paste(BAC_RULE_FIELDS, collapse = ", ")))

# dplyr filter() drops attributes, so capture them before the next pipe
# (the attribute is for downstream documentation, not for filtering).
bac_rule_for_readme <- BAC_RULE_FIELDS

# Study period restriction
eff_start <- if (!is.null(STUDY_START)) STUDY_START else START_DATE
eff_end   <- if (!is.null(STUDY_END))   STUDY_END   else END_DATE
analysis_data <- analysis_data %>%
    filter(date_month >= eff_start & date_month <= eff_end)
log_msg(sprintf("Study period: %s to %s",
    as.character(eff_start), as.character(eff_end)))

if (!OUTCOME_VAR_BAC %in% names(analysis_data)) {
    stop(sprintf("Missing outcome column: %s", OUTCOME_VAR_BAC))
}

log_msg(sprintf("Loaded: %s rows x %d cols",
    format(nrow(analysis_data), big.mark = ","), ncol(analysis_data)))

# Sample restrictions
if (CLEAN_MODE == "full") {
    log_msg("Applying clean_panel_data() — full sample restrictions.")
    cleaned_result <- clean_panel_data(
        data = analysis_data,
        min_population = 1000,
        max_zero_frac = 1.0,
        min_pm25_coverage = 0.5,
        max_lag = 18,
        require_full_panel = TRUE,
        analysis_start_year = 2003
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

ACTUAL_START_DATE <- as.Date(min(analysis_df$date_month))
ACTUAL_END_DATE   <- as.Date(max(analysis_df$date_month))

write_run_readme(
    run_dir     = run_dirs$run_dir,
    script_name = "run_bac_confirmed_penalized.R",
    description = RUN_DESCRIPTION,
    params = list(
        "PM25_SOURCE"       = PM25_SOURCE,
        "POLLUTANT_TYPE"    = POLLUTANT_TYPE,
        "THRESHOLD"         = THRESHOLD,
        "USE_PENALIZED"     = USE_PENALIZED,
        "MIN_LAG"           = MIN_LAG,
        "MAX_LAG"           = MAX_LAG,
        "LAG_K"             = LAG_K,
        "LAG_DF"            = LAG_DF,
        "SCALE_PER"         = SCALE_PER,
        "TEMP_LAG_DF"       = TEMP_LAG_DF,
        "PRECIP_LAG_DF"     = PRECIP_LAG_DF,
        "TEMP_PENALIZED"    = TEMP_PENALIZED,
        "PRECIP_PENALIZED"  = PRECIP_PENALIZED,
        "TEMP_LAG_K"        = TEMP_LAG_K,
        "PRECIP_LAG_K"      = PRECIP_LAG_K,
        "CONLEY_CUTOFF"     = CONLEY_CUTOFF,
        "NTHREADS"          = NTHREADS,
        "USE_POP_WEIGHTS"   = USE_POP_WEIGHTS,
        "CLEAN_MODE"        = CLEAN_MODE,
        "STUDY_START"       = if (is.null(STUDY_START)) "NULL (config default)" else as.character(STUDY_START),
        "STUDY_END"         = if (is.null(STUDY_END))   "NULL (config default)" else as.character(STUDY_END),
        "ADDITIONAL_COVARS" = ADDITIONAL_COVARS,
        "OUTCOME_VAR"       = OUTCOME_VAR_BAC,
        "OUTCOME_LABEL"     = OUTCOME_LABEL,
        "BAC_RULE_FIELDS"   = paste(bac_rule_for_readme, collapse = ", "),
        "START_DATE"        = as.character(ACTUAL_START_DATE),
        "END_DATE"          = as.character(ACTUAL_END_DATE),
        "CONFIGURED_START_DATE" = as.character(START_DATE),
        "CONFIGURED_END_DATE"   = as.character(END_DATE)
    ),
    sections = list(
        "Model structure" = c(
            "Stage B: PM2.5 exceedance + temperature + precipitation",
            sprintf("Fitting engine: bam(fREML) with %s",
                if (USE_PENALIZED) "paraPen (penalized P-spline)" else "unpenalized ns cross-basis"),
            "Fixed effects: code_municip, state_year, state_month",
            sprintf("Outcome: %s ~ offset(log(population)), Poisson log-link", OUTCOME_VAR_BAC),
            "Sensitivity analysis: restricts cases to bacteriologically confirmed only",
            sprintf("Confirmation rule: a case is bac-confirmed if positive on ANY of: %s",
                paste(bac_rule_for_readme, collapse = ", "))
        )
    )
)

append_run_readme_section(run_dirs$run_dir, "Data extent (observed)",
    summarize_data_extent(analysis_df))

log_msg(sprintf("After cleaning: %d rows, %d municipalities",
    nrow(analysis_df), n_distinct(analysis_df$code_municip)))

analysis_df <- prepare_bam_factors(analysis_df)

if (INCLUDE_PANDEMIC_PHASE) {
    analysis_df <- add_pandemic_phase(analysis_df)
}

pop_wts <- if (USE_POP_WEIGHTS) analysis_df$population / mean(analysis_df$population) else NULL

log_msg(sprintf(
    "FE levels — municipality: %d | state-year: %d | state-month: %d",
    nlevels(analysis_df$code_municip),
    nlevels(analysis_df$state_year),
    nlevels(analysis_df$state_month)
))

# Outcome distribution
total_bac <- sum(analysis_df[[OUTCOME_VAR_BAC]], na.rm = TRUE)
zeros_bac <- sum(analysis_df[[OUTCOME_VAR_BAC]] == 0, na.rm = TRUE)
log_msg(sprintf(
    "  %s: %s total cases, %.1f%% zero-case months",
    OUTCOME_LABEL, format(total_bac, big.mark = ","),
    100 * zeros_bac / nrow(analysis_df)
))
if ("total_cases" %in% names(analysis_df)) {
    total_all <- sum(analysis_df$total_cases, na.rm = TRUE)
    log_msg(sprintf(
        "  Confirmed share of notified cases (analysis sample): %.1f%%",
        100 * total_bac / total_all
    ))
}


# ==============================================================================
# 3. DERIVED CONFIGURATION
# ==============================================================================

EXCEED_LAG_VARS <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo")
TEMP_LAG_VARS   <- paste0("avg_temp_mean_lag", 1:MAX_LAG, "mo")
PRECIP_LAG_VARS <- paste0("avg_precip_mean_lag", 1:MAX_LAG, "mo")

stopifnot(all(EXCEED_LAG_VARS %in% names(analysis_df)))

run_climate <- all(TEMP_LAG_VARS %in% names(analysis_df)) &&
    all(PRECIP_LAG_VARS %in% names(analysis_df))

if (!run_climate) {
    stop("Temperature and/or precipitation lag variables missing.")
}

log_msg(sprintf(
    "Config: threshold=%d, max_lag=%d, min_lag=%d, %s, scale_per=%d",
    THRESHOLD, MAX_LAG, MIN_LAG, basis_label, SCALE_PER
))


# ==============================================================================
# 3b. BASIS CORRELATION DIAGNOSTIC (PM2.5 lag block)
# ==============================================================================
if (USE_PENALIZED) {
    pl_diag <- create_penalized_lag_block(
        data         = analysis_df,
        lag_varnames = EXCEED_LAG_VARS,
        k            = LAG_K,
        lag_range    = LAG_RANGE,
        prefix       = "dl_mat",
        verbose      = FALSE
    )
    bc <- basis_correlation(
        pl_diag,
        label = sprintf("Bac-confirmed: %s > %d (k = %d)",
                        POLLUTANT_TYPE, THRESHOLD, LAG_K)
    )
    log_msg(sprintf(
        "\nBasis correlation matrix — PM2.5 lag block (k = %d, n = %s):",
        bc$k, format(bc$n_obs, big.mark = ",")
    ))
    log_msg(format_basis_correlation(bc$cor_mat))
    log_msg(sprintf(
        "  max |off-diagonal r| = %.3f",
        max(abs(bc$cor_mat[lower.tri(bc$cor_mat)]))
    ))
    ggsave(file.path(run_dirs$plots_dir, "basis_correlation_matrix.pdf"),
        bc$plot, width = 6.5, height = 5.5, dpi = 300
    )
    rm(pl_diag)
}


# ==============================================================================
# 4. FIT STAGE B (PM2.5 + climate, outcome = bac-confirmed)
# ==============================================================================

log_msg(sprintf(
    "\n============================================================\n%s: %s > %d + Climate (%s)",
    OUTCOME_LABEL, POLLUTANT_TYPE, THRESHOLD, basis_label
))

# --- PM2.5 lag block ---
if (USE_PENALIZED) {
    pl <- create_penalized_lag_block(
        data         = analysis_df,
        lag_varnames = EXCEED_LAG_VARS,
        k            = LAG_K,
        lag_range    = LAG_RANGE,
        prefix       = "dl_mat",
        verbose      = FALSE
    )
} else {
    pl <- create_spline_crossbasis(
        data         = analysis_df,
        lag_varnames = EXCEED_LAG_VARS,
        lag_df       = LAG_DF,
        lag_range    = LAG_RANGE,
        prefix       = "dl_mat",
        verbose      = FALSE
    )
}

temp_penalized_eff   <- TEMP_PENALIZED   && USE_PENALIZED
precip_penalized_eff <- PRECIP_PENALIZED && USE_PENALIZED

# --- Temperature cross-basis ---
if (temp_penalized_eff) {
    cb_temp <- create_penalized_lag_block(
        data = pl$data, lag_varnames = TEMP_LAG_VARS,
        k = TEMP_LAG_K, lag_range = LAG_RANGE,
        prefix = "temp_cb", verbose = FALSE
    )
} else {
    cb_temp <- create_spline_crossbasis(
        data = pl$data, lag_varnames = TEMP_LAG_VARS,
        lag_df = TEMP_LAG_DF, lag_range = LAG_RANGE,
        prefix = "temp_cb", verbose = FALSE
    )
}

# --- Precipitation cross-basis ---
if (precip_penalized_eff) {
    cb_precip <- create_penalized_lag_block(
        data = cb_temp$data, lag_varnames = PRECIP_LAG_VARS,
        k = PRECIP_LAG_K, lag_range = LAG_RANGE,
        prefix = "precip_cb", verbose = FALSE
    )
} else {
    cb_precip <- create_spline_crossbasis(
        data = cb_temp$data, lag_varnames = PRECIP_LAG_VARS,
        lag_df = PRECIP_LAG_DF, lag_range = LAG_RANGE,
        prefix = "precip_cb", verbose = FALSE
    )
}

fit_data <- cb_precip$data
covar_terms <- c(
    if (!temp_penalized_eff)   cb_temp$cb_names,
    if (!precip_penalized_eff) cb_precip$cb_names,
    ADDITIONAL_COVARS
)

# --- Fit model ---
log_msg(sprintf("Fitting model (outcome = %s)...", OUTCOME_VAR_BAC))
if (USE_PENALIZED) {
    dl_prefixes_h    <- c("dl_mat",
        if (temp_penalized_eff)   "temp_cb",
        if (precip_penalized_eff) "precip_cb")
    penalty_S_list_h <- c(list(pl$penalty_S),
        if (temp_penalized_eff)   list(cb_temp$penalty_S),
        if (precip_penalized_eff) list(cb_precip$penalty_S))
    model <- fit_dlm(
        data = fit_data,
        mode = "penalized_ps",
        dl_prefix = dl_prefixes_h,
        penalty_S = if (length(penalty_S_list_h) == 1) penalty_S_list_h[[1]] else penalty_S_list_h,
        dl_k = pl$dl_k,
        outcome_var = OUTCOME_VAR_BAC,
        covar_terms = covar_terms,
        conley_cutoff = CONLEY_CUTOFF,
        conley_lat = "lat",
        conley_lon = "lon",
        nthreads = NTHREADS,
        pop_weights = pop_wts,
        lag_basis = pl$lag_basis,
        lag_positions = pl$lag_positions,
        lag_varnames = pl$lag_varnames,
        verbose = TRUE
    )
} else {
    model <- fit_dlm(
        data = fit_data,
        mode = "unpenalized_ns",
        cb_names = pl$cb_names,
        outcome_var = OUTCOME_VAR_BAC,
        covar_terms = covar_terms,
        conley_cutoff = CONLEY_CUTOFF,
        conley_lat = "lat",
        conley_lon = "lon",
        verbose = TRUE
    )
}

# --- Extract lag-response ---
lag_curve <- extract_lag_response_bam(
    model         = model,
    lag_basis     = pl$lag_basis,
    cb_names      = if (!USE_PENALIZED) pl$cb_names else NULL,
    dl_prefix     = if (USE_PENALIZED) pl$dl_prefix else "dl_mat",
    lag_positions = pl$lag_positions,
    scale_per     = SCALE_PER,
    vcov_override = attr(model, "conley_vcov")
)

cum <- attr(lag_curve, "cumulative")
log_msg(sprintf(
    "%s cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
    OUTCOME_LABEL, SCALE_PER, THRESHOLD, cum$pct_change,
    cum$pct_change_lower, cum$pct_change_upper
))

# Average monthly effect (geometric mean across lags)
n_lags_model <- MAX_LAG - MIN_LAG + 1
avg_pct    <- (cum$rr      ^(1 / n_lags_model) - 1) * 100
avg_pct_lo <- (cum$rr_lower^(1 / n_lags_model) - 1) * 100
avg_pct_hi <- (cum$rr_upper^(1 / n_lags_model) - 1) * 100
log_msg(sprintf(
    "%s avg monthly effect (per %d days >%d): %.3f%% [%.3f, %.3f]",
    OUTCOME_LABEL, SCALE_PER, THRESHOLD, avg_pct, avg_pct_lo, avg_pct_hi
))

# --- Save outputs ---
save_bam_diagnostics(model, fit_data,
    file.path(run_dirs$results_dir, "diagnostics_stageB.rds"))
attr(model, "train_start_date") <- ACTUAL_START_DATE
attr(model, "train_end_date")   <- ACTUAL_END_DATE
saveRDS(slim_bam_model(model),
    file.path(run_dirs$models_dir, "stageB_bac_confirmed.rds"))
saveRDS(lag_curve,
    file.path(run_dirs$results_dir, "lag_response_bac_confirmed.rds"))

cumulative_summary <- data.frame(
    outcome          = OUTCOME_VAR_BAC,
    pct_change       = cum$pct_change,
    pct_change_lower = cum$pct_change_lower,
    pct_change_upper = cum$pct_change_upper,
    rr               = cum$rr,
    rr_lower         = cum$rr_lower,
    rr_upper         = cum$rr_upper,
    avg_pct          = avg_pct,
    avg_pct_lower    = avg_pct_lo,
    avg_pct_upper    = avg_pct_hi,
    stringsAsFactors = FALSE
)
saveRDS(cumulative_summary,
    file.path(run_dirs$results_dir, "cumulative_effects_bac_confirmed.rds"))

# --- Climate lag-response ---
extract_and_plot_climate_lag_response(
    model            = model,
    cb_temp          = cb_temp,
    cb_precip        = cb_precip,
    scale_per_temp   = SCALE_PER_TEMP,
    scale_per_precip = SCALE_PER_PRECIP,
    stage_label      = "B",
    title_suffix     = " - bac-confirmed",
    results_dir      = run_dirs$results_dir,
    plots_dir        = run_dirs$plots_dir,
    file_suffix      = "bac_confirmed"
)

# --- Lag-response plot ---
p <- plot_lag_response_bam(
    lag_curve,
    y_scale = "pct_change",
    color = "#1B7837",
    ylab = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER),
    title = bquote(
        "Lag-Response:" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~
            "exceedance" %->% "bacteriologically confirmed TB"
    )
)
ggsave(file.path(run_dirs$plots_dir, "lag_response_bac_confirmed.pdf"),
    p, width = 8, height = 5, dpi = 300
)
log_msg("Saved lag-response plot for bacteriologically confirmed cases")

edf_exceed <- if (USE_PENALIZED) {
    sum(model$edf[grepl("dl_mat", names(coef(model)))])
} else {
    length(pl$cb_names)
}


# ==============================================================================
# 5. WRITE LOG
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
    sprintf("  Lag range:             %d-%d months", MIN_LAG, MAX_LAG),
    sprintf("  Basis:                 %s", basis_label),
    sprintf("  Scale per:             %d high-exposure days", SCALE_PER),
    sprintf("  Threads:               %d", NTHREADS),
    sprintf("  Study period:          %s to %s",
        as.character(ACTUAL_START_DATE), as.character(ACTUAL_END_DATE)),
    sprintf("  Conley cutoff:         %s",
        if (is.null(CONLEY_CUTOFF)) "NULL (bam default)" else paste0(CONLEY_CUTOFF, " km")),
    sprintf("  Population weights:    %s", if (USE_POP_WEIGHTS) "YES" else "NO"),
    sprintf("  Additional covariates: %s",
        paste(ADDITIONAL_COVARS, collapse = ", ")),
    sprintf("  Outcome:               %s (%s)", OUTCOME_VAR_BAC, OUTCOME_LABEL),
    "",
    sprintf("Bac-confirmed - edf: %.2f", edf_exceed),
    sprintf("  Cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
        SCALE_PER, THRESHOLD, cum$pct_change,
        cum$pct_change_lower, cum$pct_change_upper),
    sprintf("  Avg monthly effect (per %d days >%d): %.3f%% [%.3f, %.3f]",
        SCALE_PER, THRESHOLD, avg_pct, avg_pct_lo, avg_pct_hi),
    "",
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
