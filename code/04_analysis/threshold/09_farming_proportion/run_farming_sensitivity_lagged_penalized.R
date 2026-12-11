# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Sensitivity Analysis - Farming Proportion at Prespecified Lags
# ------------------------------------------------------------------------------
# Description:
# Same baseline structure as run_farming_sensitivity_penalized.R, but the
# farming proportion and its year-over-year change (delta) enter the model at
# user-prespecified year-lags rather than at lag 0. The default lags align with
# the PM2.5 distributed-lag window (1-24 months = year-lags 1 and 2); change
# FARMING_LAG_YEARS to use other lags.
#
# Baseline and sensitivity are fit on the IDENTICAL farming-restricted sample
# (early muni-years lacking Farming_lag_{K+1} are dropped from both), so the
# in-script comparison isolates the effect of adding farming. The saved PM2.5
# lag-responses also support a separate comparison against the primary analysis
# (run_penalized_DLNM_pm25.R), which runs on the full sample.
#
# Models:
#   Baseline:    PM2.5 Exceedance + Climate + NO2 >25 (penalized P-spline)
#   Sensitivity: Baseline + farming_prop_lagK + delta_farming_lagK
#                (one pair per K in FARMING_LAG_YEARS)
#
# MapBiomas Collection 10 ships precomputed Farming_lag_K columns (annual,
# K = 0..38). We pull Farming_lag_K directly for farming_prop_lagK and compute
# delta_farming_lagK = Farming_lag_K - Farming_lag_{K+1} per municipality.
#
# Outputs:
#   {PANEL_RESULTS}/farming_sensitivity_lagged/
#   └── {YYYYMMDD_HHMMSS}_farming_sens_lagged/
#       ├── models/
#       ├── results/
#       ├── plots/
#       └── log/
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

POLLUTANT_TYPE <- "PM2.5"
THRESHOLD <- 25
TYPE_CLEAN <- tolower(gsub("[^A-Za-z0-9]", "", POLLUTANT_TYPE))

# Set INCLUDE_NO2 = FALSE to drop the NO2 distributed-lag block from both the
# baseline and sensitivity models (NO2 threshold/lag-K params then unused).
INCLUDE_NO2 <- FALSE
NO2_THRESHOLD <- 25
NO2_LAG_K <- 8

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
USE_POP_WEIGHTS <- FALSE

# --- Farming lag configuration ---
# Year-lags at which to include farming_prop and delta_farming. Integer vector;
# may be a scalar. Default = c(1, 2) covers the PM2.5 1-24 month lag window at
# annual resolution (MapBiomas farming proportion is annual). Change to e.g.
# FARMING_LAG_YEARS <- 1 to use a single 12-month lag, or c(2, 3) to test
# longer lags.
FARMING_LAG_YEARS <- c(1, 2)
stopifnot(
    is.numeric(FARMING_LAG_YEARS),
    all(FARMING_LAG_YEARS == as.integer(FARMING_LAG_YEARS)),
    all(FARMING_LAG_YEARS >= 0),
    length(FARMING_LAG_YEARS) >= 1
)
FARMING_LAG_YEARS <- as.integer(sort(unique(FARMING_LAG_YEARS)))

CLEAN_MODE <- "full"

INCLUDE_PANDEMIC_PHASE <- TRUE
ADDITIONAL_COVARS <- c(
    "prop_geneXpert",
    if (INCLUDE_PANDEMIC_PHASE) "state_pandemic_phase"
)

farming_lag_tag <- paste(FARMING_LAG_YEARS, collapse = "-")
no2_tag <- if (INCLUDE_NO2) sprintf("no2_%d", NO2_THRESHOLD) else "no2_off"
RUN_SUFFIX <- sprintf(
    "exceed%d_%s_lag%d_%d_farmlagY%s",
    THRESHOLD, no2_tag, MIN_LAG, MAX_LAG, farming_lag_tag
)
RUN_DESCRIPTION <- sprintf(
    "Farming Proportion (lagged) Sensitivity: %s > %d, %s, farming year-lags = {%s}",
    POLLUTANT_TYPE, THRESHOLD,
    if (INCLUDE_NO2) sprintf("NO2 > %d", NO2_THRESHOLD) else "NO2 excluded",
    farming_lag_tag
)

cat("==============================================================\n")
cat(sprintf("SENSITIVITY: FARMING PROPORTION AT YEAR-LAGS {%s}\n", farming_lag_tag))
cat(sprintf("PM2.5 > %d EXCEEDANCE\n", THRESHOLD))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")

# ==============================================================================
# 1. OUTPUT DIRECTORY SETUP
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "farming_sensitivity_lagged")
run_dirs <- create_run_output_dir(
    base_dir    = output_base,
    run_label   = "farming_sens_lagged",
    suffix      = RUN_SUFFIX,
    pandemic_phase = INCLUDE_PANDEMIC_PHASE,
    description = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

write_run_readme(
    run_dir     = run_dirs$run_dir,
    script_name = "run_farming_sensitivity_lagged_penalized.R",
    description = RUN_DESCRIPTION,
    params = list(
        "PM25_SOURCE"        = PM25_SOURCE,
        "POLLUTANT_TYPE"     = POLLUTANT_TYPE,
        "THRESHOLD"          = THRESHOLD,
        "INCLUDE_NO2"        = INCLUDE_NO2,
        "NO2_THRESHOLD"      = NO2_THRESHOLD,
        "NO2_LAG_K"          = NO2_LAG_K,
        "MIN_LAG"            = MIN_LAG,
        "MAX_LAG"            = MAX_LAG,
        "LAG_K"              = LAG_K,
        "SCALE_PER"          = SCALE_PER,
        "TEMP_LAG_DF"        = TEMP_LAG_DF,
        "PRECIP_LAG_DF"      = PRECIP_LAG_DF,
        "TEMP_PENALIZED"     = TEMP_PENALIZED,
        "PRECIP_PENALIZED"   = PRECIP_PENALIZED,
        "TEMP_LAG_K"         = TEMP_LAG_K,
        "PRECIP_LAG_K"       = PRECIP_LAG_K,
        "CONLEY_CUTOFF"      = CONLEY_CUTOFF,
        "USE_POP_WEIGHTS"    = USE_POP_WEIGHTS,
        "CLEAN_MODE"         = CLEAN_MODE,
        "ADDITIONAL_COVARS"  = ADDITIONAL_COVARS,
        "FARMING_LAG_YEARS"  = paste(FARMING_LAG_YEARS, collapse = ", "),
        "OUTCOME_VAR"        = OUTCOME_VAR,
        "START_DATE"         = as.character(START_DATE),
        "END_DATE"           = as.character(END_DATE)
    ),
    sections = list(
        "Model structure" = c(
            sprintf("Sensitivity: PM2.5 exceedance + climate + NO2 + farming at year-lags {%s}",
                    farming_lag_tag),
            "Baseline: Stage C model (PM2.5 + climate + NO2)",
            "Baseline and sensitivity share the farming-restricted sample.",
            "Sensitivity adds, for each K in FARMING_LAG_YEARS:",
            "  farming_prop_lagK   = MapBiomas Farming_lag_K",
            "  delta_farming_lagK  = Farming_lag_K - Farming_lag_{K+1}",
            "Default FARMING_LAG_YEARS = c(1, 2) covers PM2.5 1-24 month window.",
            "Fitting engine: bam(fREML) with paraPen",
            "Fixed effects: code_municip, state_year, state_month",
            "Outcome: total_cases ~ offset(log(population)), Poisson log-link"
        )
    )
)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(run_dirs$log_dir, paste0("farming_sensitivity_lagged_run_", run_timestamp, ".txt"))
log_lines <- character()


# ==============================================================================
# 2. LOAD AND PREPARE MAIN DATA
# ==============================================================================

log_msg("Loading core analysis data...")

analysis_data <- readRDS(file.path(DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA)) %>%
    filter(date_month >= START_DATE & date_month <= END_DATE)

if (CLEAN_MODE == "full") {
    log_msg("Applying clean_panel_data() - full sample restrictions.")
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

append_run_readme_section(run_dirs$run_dir, "Data extent (observed)",
    summarize_data_extent(analysis_df))

# ==============================================================================
# 3. LOAD MAPBIOMAS FARMING DATA AT PRESPECIFIED LAGS
# ==============================================================================

log_msg(sprintf(
    "Loading MapBiomas land use data; pulling farming at year-lags {%s} (and K+1 for delta)...",
    farming_lag_tag
))

land_use_path <- file.path(DATA_RAW, "Brazil_land_use/Municipal_Time_Series_of_LULC_in_Proportion_Complete.parquet")
if (!file.exists(land_use_path)) {
    stop("MapBiomas dataset missing: ", land_use_path)
}

land_use_raw <- arrow::read_parquet(land_use_path)

# Need Farming_lag_K and Farming_lag_{K+1} for each K to form the delta
required_year_lags <- sort(unique(c(FARMING_LAG_YEARS, FARMING_LAG_YEARS + 1L)))
required_cols <- paste0("Farming_lag_", required_year_lags)
missing_cols <- setdiff(required_cols, names(land_use_raw))
if (length(missing_cols)) {
    stop(
        "MapBiomas parquet is missing required Farming_lag columns: ",
        paste(missing_cols, collapse = ", "),
        ". Available farming columns: ",
        paste(grep("^Farming_lag_", names(land_use_raw), value = TRUE), collapse = ", ")
    )
}

farming_wide <- land_use_raw %>%
    select(geocode, ano_obito, all_of(required_cols)) %>%
    rename(year = ano_obito) %>%
    mutate(code_municip = as.integer(substr(as.character(geocode), 1, 6))) %>%
    select(-geocode)

# Build farming_prop_lagK and delta_farming_lagK columns for each K
farming_lag_var_names <- character(0)
delta_lag_var_names <- character(0)
for (K in FARMING_LAG_YEARS) {
    prop_col  <- sprintf("farming_prop_lag%d", K)
    delta_col <- sprintf("delta_farming_lag%d", K)
    farming_wide[[prop_col]]  <- farming_wide[[paste0("Farming_lag_", K)]]
    farming_wide[[delta_col]] <-
        farming_wide[[paste0("Farming_lag_", K)]] -
        farming_wide[[paste0("Farming_lag_", K + 1L)]]
    farming_lag_var_names <- c(farming_lag_var_names, prop_col)
    delta_lag_var_names   <- c(delta_lag_var_names, delta_col)
}

farming_keep <- c("code_municip", "year", farming_lag_var_names, delta_lag_var_names)
farming_wide <- farming_wide %>% select(all_of(farming_keep))

# Merge into analysis_df
analysis_df <- analysis_df %>%
    left_join(farming_wide, by = c("code_municip", "year"))

orig_rows <- nrow(analysis_df)
analysis_df <- analysis_df %>%
    filter(if_all(all_of(c(farming_lag_var_names, delta_lag_var_names)), ~ !is.na(.)))
dropped <- orig_rows - nrow(analysis_df)
log_msg(sprintf(
    "Dropped %d rows missing farming covariates at requested lags (early years lack Farming_lag_{K+1}).",
    dropped
))

analysis_df <- prepare_bam_factors(analysis_df)

if (INCLUDE_PANDEMIC_PHASE) {
    analysis_df <- add_pandemic_phase(analysis_df)
}

pop_wts <- if (USE_POP_WEIGHTS) analysis_df$population / mean(analysis_df$population) else NULL

log_msg(sprintf("Final merged data: %d rows x %d cols", nrow(analysis_df), ncol(analysis_df)))
log_msg(sprintf("Municipalities: %d", n_distinct(analysis_df$code_municip)))
log_msg(sprintf("Farming covariates added: %s",
    paste(c(farming_lag_var_names, delta_lag_var_names), collapse = ", ")))

# ==============================================================================
# 4. VARIABLE IDENTIFICATION
# ==============================================================================

EXCEED_LAG_VARS <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo")
TEMP_LAG_VARS <- paste0("avg_temp_mean_lag", 1:MAX_LAG, "mo")
PRECIP_LAG_VARS <- paste0("avg_precip_mean_lag", 1:MAX_LAG, "mo")

stopifnot(all(EXCEED_LAG_VARS %in% names(analysis_df)))
stopifnot(all(TEMP_LAG_VARS %in% names(analysis_df)))
stopifnot(all(PRECIP_LAG_VARS %in% names(analysis_df)))

if (INCLUDE_NO2) {
    NO2_EXCEED_LAG_VARS <- paste0("no2_exceed", NO2_THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo")
    stopifnot(all(NO2_EXCEED_LAG_VARS %in% names(analysis_df)))
}

# ==============================================================================
# 5. SETUP BLOCK MATRICES (PM2.5, NO2 [optional], TEMP, PRECIP)
# ==============================================================================

pl_pm <- create_penalized_lag_block(data = analysis_df, lag_varnames = EXCEED_LAG_VARS, k = LAG_K, lag_range = LAG_RANGE, prefix = "dl_mat", verbose = FALSE)

if (INCLUDE_NO2) {
    pl_no2 <- create_penalized_lag_block(data = pl_pm$data, lag_varnames = NO2_EXCEED_LAG_VARS, k = NO2_LAG_K, lag_range = LAG_RANGE, prefix = "dl_no2", verbose = FALSE)
    data_after_pollutants <- pl_no2$data
} else {
    pl_no2 <- NULL
    data_after_pollutants <- pl_pm$data
}

if (TEMP_PENALIZED) {
    cb_temp <- create_penalized_lag_block(data = data_after_pollutants, lag_varnames = TEMP_LAG_VARS,
        k = TEMP_LAG_K, lag_range = LAG_RANGE, prefix = "temp_cb", verbose = FALSE)
} else {
    cb_temp <- create_spline_crossbasis(data = data_after_pollutants, lag_varnames = TEMP_LAG_VARS,
        lag_df = TEMP_LAG_DF, lag_range = LAG_RANGE, prefix = "temp_cb", verbose = FALSE)
}
if (PRECIP_PENALIZED) {
    cb_precip <- create_penalized_lag_block(data = cb_temp$data, lag_varnames = PRECIP_LAG_VARS,
        k = PRECIP_LAG_K, lag_range = LAG_RANGE, prefix = "precip_cb", verbose = FALSE)
} else {
    cb_precip <- create_spline_crossbasis(data = cb_temp$data, lag_varnames = PRECIP_LAG_VARS,
        lag_df = PRECIP_LAG_DF, lag_range = LAG_RANGE, prefix = "precip_cb", verbose = FALSE)
}

model_data <- cb_precip$data
climate_covars <- c(
    if (TEMP_PENALIZED)   "temp_cb"   else cb_temp$cb_names,
    if (PRECIP_PENALIZED) "precip_cb" else cb_precip$cb_names,
    ADDITIONAL_COVARS
)
fe_terms <- c("code_municip", "state_year", "state_month")

paraPen_list <- list(
    dl_mat = list(as.matrix(pl_pm$penalty_S))
)
if (INCLUDE_NO2)      paraPen_list$dl_no2    <- list(as.matrix(pl_no2$penalty_S))
if (TEMP_PENALIZED)   paraPen_list$temp_cb   <- list(as.matrix(cb_temp$penalty_S))
if (PRECIP_PENALIZED) paraPen_list$precip_cb <- list(as.matrix(cb_precip$penalty_S))

bc <- basis_correlation(
    pl_pm,
    label = sprintf("Farming-lagged sensitivity: %s > %d (k = %d)",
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

# ==============================================================================
# 6. BASELINE MODEL
# ==============================================================================

log_msg("\n============================================================")
log_msg(sprintf(
    "BASELINE: %s > %d + Climate%s",
    POLLUTANT_TYPE, THRESHOLD,
    if (INCLUDE_NO2) sprintf(" + NO2 > %d", NO2_THRESHOLD) else " (NO2 excluded)"
))
log_msg("============================================================")

base_terms <- c("0 + dl_mat", if (INCLUDE_NO2) "dl_no2", climate_covars, fe_terms)
rhs_base <- paste(base_terms, collapse = " + ")
fml_base <- as.formula(sprintf("%s ~ %s + offset(log(population))", OUTCOME_VAR, rhs_base))

log_msg("Fitting Baseline model...")
t0 <- Sys.time()
bam_args_base <- list(
    formula = fml_base, data = model_data, family = poisson(link = "log"),
    method = "fREML", discrete = TRUE, nthreads = NTHREADS,
    drop.unused.levels = TRUE, control = gam.control(trace = TRUE), paraPen = paraPen_list
)
if (!is.null(pop_wts)) bam_args_base$weights <- pop_wts
model_base <- do.call(bam, bam_args_base)
attr(model_base, "elapsed_min") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

if (!is.null(CONLEY_CUTOFF)) {
    conley_base <- vcov_conley_bam(model = model_base, data = model_data, cutoff = CONLEY_CUTOFF, dl_prefix = "dl_mat", lat = "lat", lon = "lon", verbose = TRUE)
} else conley_base <- NULL

lag_curve_base <- extract_lag_response_bam(
    model = model_base, lag_basis = pl_pm$lag_basis, dl_prefix = "dl_mat",
    lag_positions = pl_pm$lag_positions, scale_per = SCALE_PER, vcov_override = conley_base
)

cum_base <- attr(lag_curve_base, "cumulative")
log_msg(sprintf("Baseline PM2.5 cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]", SCALE_PER, THRESHOLD, cum_base$pct_change, cum_base$pct_change_lower, cum_base$pct_change_upper))

saveRDS(slim_bam_model(model_base), file.path(run_dirs$models_dir, "model_baseline.rds"))

extract_and_plot_climate_lag_response(
    model            = model_base,
    cb_temp          = cb_temp,
    cb_precip        = cb_precip,
    scale_per_temp   = SCALE_PER_TEMP,
    scale_per_precip = SCALE_PER_PRECIP,
    stage_label      = "baseline",
    title_suffix     = " - farming-lagged sensitivity baseline",
    results_dir      = run_dirs$results_dir,
    plots_dir        = run_dirs$plots_dir,
    file_suffix      = "baseline"
)
saveRDS(lag_curve_base, file.path(run_dirs$results_dir, "lag_response_baseline_pm25.rds"))

# ==============================================================================
# 7. SENSITIVITY MODEL (+ FARMING AT PRESPECIFIED YEAR-LAGS)
# ==============================================================================

log_msg("\n============================================================")
log_msg(sprintf("SENSITIVITY: Baseline + farming covariates at year-lags {%s}", farming_lag_tag))
log_msg("============================================================")

farming_terms <- c(farming_lag_var_names, delta_lag_var_names)
farm_rhs_terms <- c("0 + dl_mat", if (INCLUDE_NO2) "dl_no2", climate_covars, farming_terms, fe_terms)
rhs_farm <- paste(farm_rhs_terms, collapse = " + ")
fml_farm <- as.formula(sprintf("%s ~ %s + offset(log(population))", OUTCOME_VAR, rhs_farm))

log_msg("Fitting Farming Sensitivity (lagged) model...")
t0 <- Sys.time()
bam_args_farm <- list(
    formula = fml_farm, data = model_data, family = poisson(link = "log"),
    method = "fREML", discrete = TRUE, nthreads = NTHREADS,
    drop.unused.levels = TRUE, control = gam.control(trace = TRUE), paraPen = paraPen_list
)
if (!is.null(pop_wts)) bam_args_farm$weights <- pop_wts
model_farm <- do.call(bam, bam_args_farm)
attr(model_farm, "elapsed_min") <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

if (!is.null(CONLEY_CUTOFF)) {
    conley_farm <- vcov_conley_bam(model = model_farm, data = model_data, cutoff = CONLEY_CUTOFF, dl_prefix = "dl_mat", lat = "lat", lon = "lon", verbose = TRUE)
} else conley_farm <- NULL

lag_curve_farm <- extract_lag_response_bam(
    model = model_farm, lag_basis = pl_pm$lag_basis, dl_prefix = "dl_mat",
    lag_positions = pl_pm$lag_positions, scale_per = SCALE_PER, vcov_override = conley_farm
)

cum_farm <- attr(lag_curve_farm, "cumulative")
log_msg(sprintf("Farming-Lagged Sensitivity PM2.5 cumulative: %.3f%% [%.3f, %.3f]",
    cum_farm$pct_change, cum_farm$pct_change_lower, cum_farm$pct_change_upper))

# Per-term summary for each farming covariate (uses Conley SEs when available)
vc_farm <- if (!is.null(conley_farm)) conley_farm else vcov(model_farm)
farm_summary <- lapply(farming_terms, function(nm) {
    if (!nm %in% rownames(vc_farm)) return(NULL)
    est <- coef(model_farm)[[nm]]
    se  <- sqrt(diag(vc_farm))[[nm]]
    data.frame(term = nm, estimate = est, se = se,
               lower = est - 1.96 * se, upper = est + 1.96 * se,
               z = est / se, p_value = 2 * pnorm(abs(est / se), lower.tail = FALSE),
               stringsAsFactors = FALSE)
})
farm_summary <- do.call(rbind, farm_summary)
log_msg("Farming term estimates (log-scale; SE source: Conley if CONLEY_CUTOFF set, else Bayesian posterior):")
log_msg(paste(capture.output(print(farm_summary, row.names = FALSE)), collapse = "\n"))
saveRDS(farm_summary, file.path(run_dirs$results_dir, "farming_term_estimates.rds"))

saveRDS(slim_bam_model(model_farm), file.path(run_dirs$models_dir, "model_farming_lagged.rds"))

extract_and_plot_climate_lag_response(
    model            = model_farm,
    cb_temp          = cb_temp,
    cb_precip        = cb_precip,
    scale_per_temp   = SCALE_PER_TEMP,
    scale_per_precip = SCALE_PER_PRECIP,
    stage_label      = "farming_lagged",
    title_suffix     = sprintf(" - farming sensitivity (year-lags {%s})", farming_lag_tag),
    results_dir      = run_dirs$results_dir,
    plots_dir        = run_dirs$plots_dir,
    file_suffix      = "farming_lagged"
)
saveRDS(lag_curve_farm, file.path(run_dirs$results_dir, "lag_response_farming_lagged_pm25.rds"))

# ==============================================================================
# 8. COMPARE & PLOT
# ==============================================================================

log_msg("\nGenerating comparison plots...")

edf_base <- sum(model_base$edf[grepl("dl_mat", names(coef(model_base)))])
edf_farm <- sum(model_farm$edf[grepl("dl_mat", names(coef(model_farm)))])

p_comp <- plot_stage_comparison(
    lag_curve_base, lag_curve_farm,
    "Baseline", sprintf("+ Farming (year-lags {%s})", farming_lag_tag),
    sprintf("Effect of Adding Lagged Farming Covariates on PM2.5 > %d Exceedance", THRESHOLD),
    sprintf("PM2.5 lag-response | edf: Base=%.1f, Farm=%.1f | 95%% CI", edf_base, edf_farm)
)
ggsave(file.path(run_dirs$plots_dir, "lag_response_baseline_vs_farming_lagged.pdf"),
    p_comp, width = 9, height = 5.5, dpi = 300)

cumulative_summary <- data.frame(
    model = c("Baseline", sprintf("Farming_Lagged_Y%s", farming_lag_tag)),
    pct_change = c(cum_base$pct_change, cum_farm$pct_change),
    pct_change_lower = c(cum_base$pct_change_lower, cum_farm$pct_change_lower),
    pct_change_upper = c(cum_base$pct_change_upper, cum_farm$pct_change_upper)
)
saveRDS(cumulative_summary, file.path(run_dirs$results_dir, "cumulative_comparison.rds"))

log_msg(sprintf("\nRun completed: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
writeLines(log_lines, log_path)

cat("\n==============================================================\n")
cat("DONE. Outputs:", run_dirs$run_dir, "\n")
cat("Log:", log_path, "\n")
cat("==============================================================\n")
disarm_run_cleanup(.cleanup_state)
