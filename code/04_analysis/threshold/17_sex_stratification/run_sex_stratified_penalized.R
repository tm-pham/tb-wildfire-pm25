# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Penalized/Unpenalized Spline DLM - Threshold Exceedance, Sex-Stratified
# ------------------------------------------------------------------------------
# Description:
# Loads the existing PM2.5/climate/FE panel data, joins on a slim sex-stratified
# case-count table (created by
# 02_data_processing/create_panel_data/07_prepare_sex_stratified_counts.R), and
# fits the spline DLM separately for male and female TB cases.
#
# Disk-saving note:
# Unlike the age- and HIV-stratified pipelines, this script does NOT rely on a
# duplicated panel-on-disk. The slim case-count file (~few MB) and the
# (optional) slim sex-population file (<1 MB) are joined into the panel in
# memory at runtime.
#
# Sex groups:
#   Male   : SINAN CS_SEXO == "M"
#   Female : SINAN CS_SEXO == "F"
#   (Cases with CS_SEXO == "I" / NA are excluded from sex-specific counts.)
#
# Stage B (PM2.5 exceedance + temperature + precipitation) is fitted per group.
#
# Prerequisites:
#   1. 02_data_processing/create_panel_data/07_prepare_sex_stratified_counts.R
#   2. (optional, only if USE_SEX_SPECIFIC_POP = TRUE)
#      02_data_processing/create_panel_data/01c_fetch_sex_populations.R
#
# Outputs (each run in its own timestamped folder):
#   {PANEL_RESULTS}/sex_stratified/
#   +-- {YYYYMMDD_HHMMSS}_sex_{suffix}/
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

source(here::here("00_config/init.R"))


# ==============================================================================
# USER CONFIGURATION
# ==============================================================================

# --- Lag basis mode ---
USE_PENALIZED <- TRUE     # TRUE = penalized P-splines; FALSE = unpenalized ns()
LAG_DF        <- 3        # df for unpenalized ns (used when USE_PENALIZED = FALSE)

# --- Exposure definition ---
POLLUTANT_TYPE <- "PM2.5"
THRESHOLD      <- 25
TYPE_CLEAN     <- tolower(gsub("[^A-Za-z0-9]", "", POLLUTANT_TYPE))

# --- Model parameters ---
MAX_LAG          <- as.integer(Sys.getenv("MAX_LAG", "24"))  # env override: MAX_LAG=36 (lag-window sensitivity)
stopifnot(MAX_LAG <= 36)  # full panel carries lags to 24, lag-36 minimal panel to 36
MIN_LAG          <- 1
LAG_K            <- as.integer(Sys.getenv("LAG_K", "8"))  # env override: LAG_K=6 (k sensitivity)
SCALE_PER        <- 14
NTHREADS         <- 1
TEMP_LAG_DF      <- 3
PRECIP_LAG_DF    <- 3
TEMP_PENALIZED   <- FALSE
PRECIP_PENALIZED <- FALSE
TEMP_LAG_K       <- 8
PRECIP_LAG_K     <- 8
SCALE_PER_TEMP   <- 5
SCALE_PER_PRECIP <- 10
CONLEY_CUTOFF    <- 300
LAG_RANGE        <- c(MIN_LAG, MAX_LAG)

# --- Population weighting ---
USE_POP_WEIGHTS <- FALSE

# --- Sample restrictions ---
# "full" : apply all clean_panel_data() filters.
# "none" : drop first MAX_LAG months per muni + NA lat/lon only.
CLEAN_MODE <- "full"

# --- Study period restriction ---
STUDY_START <- NULL   # e.g. as.Date("2008-01-01")
STUDY_END   <- NULL   # e.g. as.Date("2019-12-31")

# --- Population offset ---
# TRUE  : load sex-specific muni population (linearly interpolated 2010<->2022)
#         from 01c_fetch_sex_populations.R and use it as the per-group offset.
# FALSE : use the existing total-municipal `population` column for both groups.
#         Coefficients are essentially unchanged (FEs absorb the M/F split,
#         which is roughly constant within muni); only the absolute baseline
#         rate differs.
USE_SEX_SPECIFIC_POP <- TRUE

# --- Covariates ---
INCLUDE_PANDEMIC_PHASE <- TRUE
ADDITIONAL_COVARS <- c(
    "prop_geneXpert",
    if (INCLUDE_PANDEMIC_PHASE) "state_pandemic_phase"
)

# --- Sex group definitions ---
SEX_GROUPS <- list(
    "male"   = "Male",
    "female" = "Female"
)

# Order in which the two models are fitted (each is saved as soon as it
# finishes). Env override: SEX_FIT_ORDER=female,male. Plot/legend order
# still follows SEX_GROUPS.
SEX_FIT_ORDER <- trimws(strsplit(Sys.getenv("SEX_FIT_ORDER", "male,female"), ",")[[1]])
# A single group (e.g. SEX_FIT_ORDER=female) fits only that group.
stopifnot(length(SEX_FIT_ORDER) >= 1, all(SEX_FIT_ORDER %in% names(SEX_GROUPS)),
          !anyDuplicated(SEX_FIT_ORDER))

SEX_GROUP_COLORS <- c(
    "Male"   = "#2F7F7A",
    "Female" = "#C7771A"
)

# --- Per-run identification ---
basis_label <- if (USE_PENALIZED) sprintf("penalized_k%d", LAG_K) else sprintf("ns_df%d", LAG_DF)
RUN_SUFFIX <- sprintf("exceed%d_%s_lag%d_%d", THRESHOLD, basis_label, MIN_LAG, MAX_LAG)
if (!setequal(SEX_FIT_ORDER, names(SEX_GROUPS))) {
    RUN_SUFFIX <- paste0(RUN_SUFFIX, "_", paste(SEX_FIT_ORDER, collapse = "_"), "Only")
}
RUN_DESCRIPTION <- sprintf(
    "Sex-stratified spline DLM: %s > %d exceedance, %s, lag months %d-%d",
    POLLUTANT_TYPE, THRESHOLD, basis_label, MIN_LAG, MAX_LAG
)

cat("==============================================================\n")
cat(sprintf("SEX-STRATIFIED SPLINE DLM: %s > %d EXCEEDANCE\n",
    POLLUTANT_TYPE, THRESHOLD))
cat(sprintf("Basis: %s\n",
    if (USE_PENALIZED) paste0("Penalized P-spline, k=", LAG_K)
    else paste0("Unpenalized ns, df=", LAG_DF)))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY SETUP
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "sex_stratified")
run_dirs <- create_run_output_dir(
    base_dir  = output_base,
    run_label = "sex",
    suffix    = RUN_SUFFIX,
    pandemic_phase = INCLUDE_PANDEMIC_PHASE
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

write_run_readme(
    run_dir     = run_dirs$run_dir,
    script_name = "run_sex_stratified_penalized.R",
    description = RUN_DESCRIPTION,
    params = list(
        "PM25_SOURCE"          = PM25_SOURCE,
        "POLLUTANT_TYPE"       = POLLUTANT_TYPE,
        "THRESHOLD"            = THRESHOLD,
        "USE_PENALIZED"        = USE_PENALIZED,
        "MIN_LAG"              = MIN_LAG,
        "MAX_LAG"              = MAX_LAG,
        "LAG_K"                = LAG_K,
        "LAG_DF"               = LAG_DF,
        "SCALE_PER"            = SCALE_PER,
        "TEMP_LAG_DF"          = TEMP_LAG_DF,
        "PRECIP_LAG_DF"        = PRECIP_LAG_DF,
        "TEMP_PENALIZED"       = TEMP_PENALIZED,
        "PRECIP_PENALIZED"     = PRECIP_PENALIZED,
        "TEMP_LAG_K"           = TEMP_LAG_K,
        "PRECIP_LAG_K"         = PRECIP_LAG_K,
        "CONLEY_CUTOFF"        = CONLEY_CUTOFF,
        "NTHREADS"             = NTHREADS,
        "USE_POP_WEIGHTS"      = USE_POP_WEIGHTS,
        "USE_SEX_SPECIFIC_POP" = USE_SEX_SPECIFIC_POP,
        "CLEAN_MODE"           = CLEAN_MODE,
        "STUDY_START"          = if (is.null(STUDY_START)) "NULL (config default)" else as.character(STUDY_START),
        "STUDY_END"            = if (is.null(STUDY_END))   "NULL (config default)" else as.character(STUDY_END),
        "ADDITIONAL_COVARS"    = ADDITIONAL_COVARS,
        "SEX_GROUPS"           = paste(names(SEX_GROUPS), collapse = ", "),
        "SEX_FIT_ORDER"        = paste(SEX_FIT_ORDER, collapse = ", "),
        "OUTCOME_VAR"          = OUTCOME_VAR,
        "START_DATE"           = as.character(START_DATE),
        "END_DATE"             = as.character(END_DATE)
    ),
    sections = list(
        "Model structure" = c(
            "Stage B fitted per sex: PM2.5 exceedance + temperature + precipitation",
            sprintf("Fitting engine: bam(fREML) with %s",
                if (USE_PENALIZED) "paraPen (penalized P-spline)" else "unpenalized ns cross-basis"),
            "Fixed effects: code_municip, state_year, state_month",
            if (USE_SEX_SPECIFIC_POP)
                "Outcome: cases_<sex> ~ offset(log(pop_<sex>)), Poisson log-link"
            else
                "Outcome: cases_<sex> ~ offset(log(population)) [TOTAL], Poisson log-link",
            "Sex groups: Male (CS_SEXO == 'M'), Female (CS_SEXO == 'F')",
            "Cases with CS_SEXO == 'I' / NA are excluded from sex-specific counts."
        )
    )
)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(
    run_dirs$log_dir,
    paste0("sex_stratified_run_", run_timestamp, ".txt")
)
log_lines <- character()



# ==============================================================================
# 2. LOAD PANEL DATA AND ATTACH SEX-STRATIFIED COUNTS
# ==============================================================================

# --- 2a. Load existing (non-duplicated) panel regression data ---
# Lags beyond 24 months: the full panel stops at lag 24, so read the lag-36
# minimal panel (21_lag36/build_lag36_minimal_panel.R; same v3 panel, fit
# columns only, exceedance + climate lags rebuilt to 36).
PANEL_NAME <- if (MAX_LAG > 24) {
    "brazil_tb_pm25_GFED_fire_lag36_minimal_analysis_data.rds"
} else REGRESSION_DATA
panel_file <- file.path(DATA_PROCESSED, "panel_regression_data", PANEL_NAME)
if (!file.exists(panel_file)) {
    stop("Panel data not found: ", panel_file)
}
log_msg(sprintf("Loading panel: %s", basename(panel_file)))
analysis_data <- readRDS(panel_file)

# --- 2b. Load slim sex-stratified case counts and join ---
sex_counts_file <- file.path(
    DATA_PROCESSED, "panel_regression_data",
    "brazil_tb_sex_case_counts.rds"
)
if (!file.exists(sex_counts_file)) {
    stop(sprintf(
        "Sex-stratified case counts not found: %s\nRun 07_prepare_sex_stratified_counts.R first.",
        basename(sex_counts_file)
    ))
}
log_msg(sprintf("Joining sex case counts: %s", basename(sex_counts_file)))
sex_counts <- readRDS(sex_counts_file)

analysis_data <- analysis_data %>%
    left_join(sex_counts, by = c("code_municip", "date_month"))

# Cells with no matching slim row -> 0 cases of either sex.
analysis_data$cases_male  [is.na(analysis_data$cases_male)]   <- 0L
analysis_data$cases_female[is.na(analysis_data$cases_female)] <- 0L

rm(sex_counts)

# --- 2c. Optional: attach sex-specific population columns (interpolated) ---
offset_col_map <- c(male = "population", female = "population")
if (USE_SEX_SPECIFIC_POP) {
    sex_pop_file <- file.path(
        DATA_PROCESSED, "sex_populations",
        "sex_populations_census2010_2022.rds"
    )
    if (!file.exists(sex_pop_file)) {
        stop(sprintf(
            "Sex-specific population file not found: %s\nRun 01c_fetch_sex_populations.R or set USE_SEX_SPECIFIC_POP <- FALSE.",
            basename(sex_pop_file)
        ))
    }
    log_msg(sprintf("Attaching sex-specific population: %s", basename(sex_pop_file)))
    sex_pop <- readRDS(sex_pop_file)

    # Wide format: rows = (muni, sex), cols = census years.
    sex_pop_wide <- sex_pop %>%
        tidyr::pivot_wider(
            id_cols      = c(code_municip, sex),
            names_from   = census_year,
            names_prefix = "pop_",
            values_from  = population
        )

    panel_years <- sort(unique(as.integer(format(analysis_data$date_month, "%Y"))))

    interpolate_one <- function(p2010, p2022, years_out) {
        if (is.na(p2010) && is.na(p2022)) return(rep(NA_real_, length(years_out)))
        if (is.na(p2010)) return(rep(p2022, length(years_out)))
        if (is.na(p2022)) return(rep(p2010, length(years_out)))
        approx(c(2010, 2022), c(p2010, p2022), xout = years_out, rule = 2)$y
    }

    yearly_sex_pop <- sex_pop_wide %>%
        rowwise() %>%
        mutate(
            year_pop = list(tibble(
                year       = panel_years,
                population = interpolate_one(pop_2010, pop_2022, panel_years)
            ))
        ) %>%
        ungroup() %>%
        select(code_municip, sex, year_pop) %>%
        tidyr::unnest(year_pop) %>%
        tidyr::pivot_wider(
            id_cols      = c(code_municip, year),
            names_from   = sex,
            names_prefix = "pop_",
            values_from  = population
        )

    analysis_data <- analysis_data %>%
        mutate(year = as.integer(format(date_month, "%Y"))) %>%
        left_join(yearly_sex_pop, by = c("code_municip", "year")) %>%
        select(-year)

    rm(sex_pop, sex_pop_wide, yearly_sex_pop)

    pop_cols <- c("pop_male", "pop_female")
    missing_pop_cols <- setdiff(pop_cols, names(analysis_data))
    if (length(missing_pop_cols) > 0) {
        stop("Missing sex-population columns after merge: ",
             paste(missing_pop_cols, collapse = ", "))
    }
    for (col in pop_cols) {
        na_frac <- mean(is.na(analysis_data[[col]]))
        log_msg(sprintf("  %-10s : %.2f%% NA", col, 100 * na_frac))
    }

    offset_col_map <- c(male = "pop_male", female = "pop_female")
}


# --- 2d. Apply study period restriction ---
eff_start <- if (!is.null(STUDY_START)) STUDY_START else START_DATE
eff_end   <- if (!is.null(STUDY_END))   STUDY_END   else END_DATE
analysis_data <- analysis_data %>%
    filter(date_month >= eff_start & date_month <= eff_end)
log_msg(sprintf("Study period: %s to %s", as.character(eff_start), as.character(eff_end)))
log_msg(sprintf("Loaded: %s rows x %d cols",
    format(nrow(analysis_data), big.mark = ","), ncol(analysis_data)))


# --- 2e. Sample restrictions ---
if (CLEAN_MODE == "full") {
    log_msg("Applying clean_panel_data() - full sample restrictions.")
    cleaned_result <- clean_panel_data(
        data                = analysis_data,
        # Same restrictions as the headline run (01_spline_DLM): the earlier
        # min_population = 500 / max_zero_frac = 0.3 / max_lag = 18 values
        # dropped 4,951 of 5,544 municipalities on the 2026-10-29 panel
        # (cluster run 20261102_143628 kept 593 munis / 149,436 rows).
        min_population      = 1000,
        max_zero_frac       = 1.0,
        min_pm25_coverage   = 0.5,
        max_lag             = MAX_LAG,   # trims the MAX_LAG-month warm-up
        require_full_panel  = TRUE,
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
rm(analysis_data)
gc(verbose = FALSE)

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
    "FE levels - municipality: %d | state-year: %d | state-month: %d",
    nlevels(analysis_df$code_municip),
    nlevels(analysis_df$state_year),
    nlevels(analysis_df$state_month)
))

# Report per-sex case distributions
for (s in names(SEX_GROUPS)) {
    case_col <- paste0("cases_", s)
    total <- sum(analysis_df[[case_col]], na.rm = TRUE)
    zeros <- sum(analysis_df[[case_col]] == 0, na.rm = TRUE)
    log_msg(sprintf(
        "  %s: %s total cases, %.1f%% zero-case months",
        SEX_GROUPS[[s]], format(total, big.mark = ","),
        100 * zeros / nrow(analysis_df)
    ))
}

# Coverage of sex-specific cases vs total_cases (sex == 'I' / NA dropped).
cases_sex_sum <- sum(analysis_df$cases_male + analysis_df$cases_female, na.rm = TRUE)
cases_total   <- sum(analysis_df$total_cases, na.rm = TRUE)
log_msg(sprintf(
    "  Sex-specific cases capture %.2f%% of total_cases (remainder = CS_SEXO 'I' / NA)",
    100 * cases_sex_sum / cases_total
))


# ==============================================================================
# 3. DERIVED CONFIGURATION
# ==============================================================================

EXCEED_LAG_VARS <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo")
TEMP_LAG_VARS   <- paste0("avg_temp_mean_lag",   1:MAX_LAG, "mo")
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
# Design X is identical across sex strata (only the outcome differs), so the
# basis correlation matrix is computed once on analysis_df.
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
        label = sprintf("Sex stratification: %s > %d (k = %d)",
                        POLLUTANT_TYPE, THRESHOLD, LAG_K)
    )
    log_msg(sprintf(
        "\nBasis correlation matrix - PM2.5 lag block (k = %d, n = %s):",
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
# 4. FIT STAGE B PER SEX GROUP
# ==============================================================================

sex_results <- list()

for (s in SEX_FIT_ORDER) {
    outcome_col <- paste0("cases_", s)
    label       <- SEX_GROUPS[[s]]
    offset_col  <- offset_col_map[[s]]

    log_msg(sprintf(
        "\n============================================================\n%s: %s > %d + Climate (%s)",
        label, POLLUTANT_TYPE, THRESHOLD, basis_label
    ))

    # --- Lag block (penalized or unpenalized) ---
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

    # Climate penalization is only meaningful in the penalized_ps backend.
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

    fit_data    <- cb_precip$data
    covar_terms <- c(
        if (!temp_penalized_eff)   cb_temp$cb_names,
        if (!precip_penalized_eff) cb_precip$cb_names,
        ADDITIONAL_COVARS
    )

    # --- Fit ---
    log_msg(sprintf("Fitting model for %s (offset = %s)...", label, offset_col))
    if (USE_PENALIZED) {
        dl_prefixes_s    <- c("dl_mat",
            if (temp_penalized_eff)   "temp_cb",
            if (precip_penalized_eff) "precip_cb")
        penalty_S_list_s <- c(list(pl$penalty_S),
            if (temp_penalized_eff)   list(cb_temp$penalty_S),
            if (precip_penalized_eff) list(cb_precip$penalty_S))
        model <- fit_dlm(
            data          = fit_data,
            mode          = "penalized_ps",
            dl_prefix     = dl_prefixes_s,
            penalty_S     = if (length(penalty_S_list_s) == 1) penalty_S_list_s[[1]] else penalty_S_list_s,
            dl_k          = pl$dl_k,
            outcome_var   = outcome_col,
            offset_var    = offset_col,
            covar_terms   = covar_terms,
            conley_cutoff = CONLEY_CUTOFF,
            conley_lat    = "lat",
            conley_lon    = "lon",
            nthreads      = NTHREADS,
            pop_weights   = pop_wts,
            lag_basis     = pl$lag_basis,
            lag_positions = pl$lag_positions,
            lag_varnames  = pl$lag_varnames,
            verbose       = TRUE
        )
    } else {
        model <- fit_dlm(
            data          = fit_data,
            mode          = "unpenalized_ns",
            cb_names      = pl$cb_names,
            outcome_var   = outcome_col,
            offset_var    = offset_col,
            covar_terms   = covar_terms,
            conley_cutoff = CONLEY_CUTOFF,
            conley_lat    = "lat",
            conley_lon    = "lon",
            verbose       = TRUE
        )
    }

    # --- Lag-response ---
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
        label, SCALE_PER, THRESHOLD, cum$pct_change,
        cum$pct_change_lower, cum$pct_change_upper
    ))

    # --- Save per-group outputs ---
    saveRDS(slim_bam_model(model),
        file.path(run_dirs$models_dir, sprintf("model_%s.rds", s)))
    saveRDS(lag_curve,
        file.path(run_dirs$results_dir, sprintf("lag_response_%s.rds", s)))

    # --- Climate lag-response ---
    extract_and_plot_climate_lag_response(
        model            = model,
        cb_temp          = cb_temp,
        cb_precip        = cb_precip,
        scale_per_temp   = SCALE_PER_TEMP,
        scale_per_precip = SCALE_PER_PRECIP,
        stage_label      = "B",
        title_suffix     = sprintf(" - %s", label),
        results_dir      = run_dirs$results_dir,
        plots_dir        = run_dirs$plots_dir,
        file_suffix      = s
    )

    # --- Per-group lag-response plot ---
    p <- plot_lag_response_bam(
        lag_curve,
        y_scale = "pct_change",
        color   = SEX_GROUP_COLORS[label],
        ylab    = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER),
        title   = bquote(
            "Lag-Response:" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~
                "exceedance" %->% "TB -" ~ .(label)
        )
    )
    ggsave(file.path(run_dirs$plots_dir, sprintf("lag_response_%s.pdf", s)),
        p, width = 8, height = 5, dpi = 300
    )
    log_msg(sprintf("Saved lag-response plot for %s", label))

    edf_exceed <- if (USE_PENALIZED) {
        sum(model$edf[grepl("dl_mat", names(coef(model)))])
    } else {
        length(pl$cb_names)
    }

    sex_results[[s]] <- list(
        model      = model,
        lag_curve  = lag_curve,
        cumulative = cum,
        edf        = edf_exceed
    )
}


# ==============================================================================
# 5. COMPARISON ACROSS SEX GROUPS
# ==============================================================================

log_msg("\n============================================================")
log_msg("SEX GROUP COMPARISON")
log_msg("============================================================")

comparison_df <- bind_rows(lapply(names(sex_results), function(s) {
    sex_results[[s]]$lag_curve %>%
        mutate(sex_group = SEX_GROUPS[[s]])
})) %>%
    mutate(sex_group = factor(sex_group, levels = unname(unlist(SEX_GROUPS))))

cumulative_summary <- bind_rows(lapply(names(sex_results), function(s) {
    cum <- sex_results[[s]]$cumulative
    data.frame(
        sex_group        = SEX_GROUPS[[s]],
        pct_change       = cum$pct_change,
        pct_change_lower = cum$pct_change_lower,
        pct_change_upper = cum$pct_change_upper,
        rr               = cum$rr,
        rr_lower         = cum$rr_lower,
        rr_upper         = cum$rr_upper,
        edf              = sex_results[[s]]$edf,
        stringsAsFactors = FALSE
    )
}))

saveRDS(cumulative_summary,
    file.path(run_dirs$results_dir, "cumulative_effects_by_sex.rds"))
saveRDS(comparison_df,
    file.path(run_dirs$results_dir, "lag_response_all_sex.rds"))

log_msg("\nCumulative effects by sex:")
print(cumulative_summary, digits = 4)

# --- Overlay comparison plot ---
p_comparison <- ggplot(comparison_df,
        aes(x = lag, color = sex_group, fill = sex_group)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
        alpha = 0.10, color = NA) +
    geom_line(aes(y = pct_change), linewidth = 1) +
    geom_point(aes(y = pct_change), size = 2) +
    scale_color_manual(values = SEX_GROUP_COLORS) +
    scale_fill_manual(values = SEX_GROUP_COLORS) +
    scale_x_continuous(breaks = MIN_LAG:MAX_LAG) +
    labs(
        x = "Lag (months)",
        y = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER),
        title = sprintf("Sex-Stratified Lag-Response: %s > %d Exceedance",
            POLLUTANT_TYPE, THRESHOLD),
        subtitle = sprintf(
            "%s | Per %d high-exposure days | 95%% CI",
            basis_label, SCALE_PER
        ),
        color = NULL, fill = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(
        panel.grid = element_blank(),
        axis.line  = element_line(colour = "black"),
        plot.title = element_text(face = "bold"),
        legend.position = c(0.80, 0.88),
        legend.background = element_rect(fill = "white", color = "gray80")
    )

ggsave(file.path(run_dirs$plots_dir, "lag_response_sex_comparison.pdf"),
    p_comparison, width = 9, height = 5.5, dpi = 300
)
log_msg("Saved sex group comparison plot")

# --- Faceted plot ---
p_facet <- ggplot(comparison_df, aes(x = lag)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper,
        fill = sex_group), alpha = 0.15) +
    geom_line(aes(y = pct_change, color = sex_group), linewidth = 1) +
    geom_point(aes(y = pct_change, color = sex_group), size = 1.5) +
    scale_color_manual(values = SEX_GROUP_COLORS) +
    scale_fill_manual(values = SEX_GROUP_COLORS) +
    scale_x_continuous(breaks = seq(MIN_LAG, MAX_LAG, by = 3)) +
    facet_wrap(~sex_group, ncol = 1, scales = "free_y") +
    labs(
        x = "Lag (months)",
        y = sprintf("%% change\nper %d additional high-exposure days", SCALE_PER),
        title = sprintf("Sex-Stratified Lag-Response: %s > %d Exceedance",
            POLLUTANT_TYPE, THRESHOLD),
        subtitle = "Separate y-axis scales per sex group"
    ) +
    theme_classic(base_size = 10) +
    theme(
        panel.grid = element_blank(),
        axis.line  = element_line(colour = "black"),
        plot.title = element_text(face = "bold", size = 11),
        legend.position = "none",
        strip.text = element_text(face = "bold", size = 9)
    )

ggsave(file.path(run_dirs$plots_dir, "lag_response_sex_faceted.pdf"),
    p_facet, width = 7, height = 5.5, dpi = 300
)
log_msg("Saved faceted sex group plot")

# --- Forest plot (average monthly effect, geometric mean) ---
n_lags_model <- MAX_LAG - MIN_LAG + 1
cumulative_summary$sex_group <- factor(cumulative_summary$sex_group,
    levels = rev(unname(unlist(SEX_GROUPS)))
)
cumulative_summary <- cumulative_summary %>%
    mutate(
        avg_pct    = (rr^(1 / n_lags_model)       - 1) * 100,
        avg_pct_lo = (rr_lower^(1 / n_lags_model) - 1) * 100,
        avg_pct_hi = (rr_upper^(1 / n_lags_model) - 1) * 100
    )

p_forest <- ggplot(cumulative_summary,
        aes(x = avg_pct, y = sex_group, color = sex_group)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    geom_pointrange(aes(xmin = avg_pct_lo, xmax = avg_pct_hi),
        size = 0.8, linewidth = 0.7) +
    scale_color_manual(values = SEX_GROUP_COLORS, guide = "none") +
    labs(
        x = sprintf("Avg monthly %% change in TB notification rate\n(geometric mean, per %d additional high-exposure days)", SCALE_PER),
        y = NULL,
        title = sprintf("Average Monthly Effect by Sex: %s > %d",
            POLLUTANT_TYPE, THRESHOLD),
        subtitle = sprintf("%s (lags %d-%d) | 95%% CI", basis_label, MIN_LAG, MAX_LAG)
    ) +
    theme_classic(base_size = 12) +
    theme(
        panel.grid = element_blank(),
        axis.line  = element_line(colour = "black"),
        plot.title = element_text(face = "bold")
    )

ggsave(file.path(run_dirs$plots_dir, "avg_effect_forest.pdf"),
    p_forest, width = 8, height = 4, dpi = 300
)
log_msg("Saved average effect forest plot")


# ==============================================================================
# 6. WRITE LOG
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
    sprintf("  Study period:          %s to %s", as.character(eff_start), as.character(eff_end)),
    sprintf("  Conley cutoff:         %s",
        if (is.null(CONLEY_CUTOFF)) "NULL (bam default)" else paste0(CONLEY_CUTOFF, " km")),
    sprintf("  Population weights:    %s", if (USE_POP_WEIGHTS) "YES" else "NO"),
    sprintf("  Sex-specific pop:      %s", if (USE_SEX_SPECIFIC_POP) "YES" else "NO (total pop)"),
    sprintf("  Additional covariates: %s", paste(ADDITIONAL_COVARS, collapse = ", ")),
    sprintf("  Sex groups:            %s", paste(unname(unlist(SEX_GROUPS)), collapse = ", ")),
    ""
)

for (s in names(sex_results)) {
    label <- SEX_GROUPS[[s]]
    cum   <- sex_results[[s]]$cumulative
    log_lines <- c(
        log_lines,
        sprintf("%s - edf: %.2f", label, sex_results[[s]]$edf),
        sprintf("  Cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
            SCALE_PER, THRESHOLD, cum$pct_change,
            cum$pct_change_lower, cum$pct_change_upper)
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
