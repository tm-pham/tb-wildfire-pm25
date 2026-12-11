# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Distant PM2.5 NCE (substitution/placebo) - Penalized Spline DLM
# ------------------------------------------------------------------------------
# Description:
# Negative-control-exposure (NCE) falsification for the headline penalized
# spline DLM, SUBSTITUTION (placebo) design: the real PM2.5 exposure is REPLACED
# by the exceedance history of a randomly chosen DISTANT donor municipality
# (>= MIN_DIST_KM away). The headline model is refitted on this donor exposure
# alone (no local term); the donor lag-response should be NULL.
#
# This is the per-lag complement to run_distant_random_nce.R run in substitution
# mode (collapsed-lag fepois, 1,000-draw permutation null). Here a single seeded
# donor assignment is used because each penalized fit is ~6-7 h.
#
# Model:
#   total_cases ~ 0 + dl_exp (donor PM2.5 exceedance, penalized P-spline, lags
#                             1-24mo)
#     + temp_cb + precip_cb + prop_geneXpert [+ state_pandemic_phase]
#     + code_municip + state_year + state_month + offset(log(population))
# Engine: bam(fREML), NO discrete (project rule). Conley HAC SEs on dl_exp.
#
# Outputs:
#   {PANEL_RESULTS}/spline_dlm_distant/
#   └── {YYYYMMDD_HHMMSS}_penalized_placebo[_{suffix}]/
#       ├── README.txt, models/, results/, plots/, log/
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

# --- Exposure definition ---
POLLUTANT_TYPE <- "PM2.5"
THRESHOLD      <- 25      # primary exceedance threshold (settled decision)
TYPE_CLEAN     <- tolower(gsub("[^A-Za-z0-9]", "", POLLUTANT_TYPE))  # -> "pm25"

# --- Lag dimensions ---
MAX_LAG   <- 24
MIN_LAG   <- 1
EXPOSURE_K <- 8          # penalized P-spline basis dim for the donor block
LAG_RANGE  <- c(MIN_LAG, MAX_LAG)

# --- Random donor pairing ---
MIN_DIST_KM       <- 1500  # minimum acceptable donor distance (km)
SEED              <- as.integer(Sys.getenv("DISTANT_SEED", "1"))  # donor-assignment seed;
                           # one run per seed (CHPC jobs distant_s02..s40 set
                           # DISTANT_SEED; seed 1 = the original single pairing)
stopifnot(!is.na(SEED), SEED >= 1L)
MIN_COVERAGE_FRAC <- 0.9   # only munis with >= this fraction of monthly coverage
                           # of the exposure are eligible as DONORS.

# --- Model parameters ---
SCALE_PER        <- 14     # report effects per +SCALE_PER high-exposure days
NTHREADS         <- 1
TEMP_LAG_DF      <- 3
PRECIP_LAG_DF    <- 3
SCALE_PER_TEMP   <- 5
SCALE_PER_PRECIP <- 10
CONLEY_CUTOFF    <- 300    # Conley spatial SE cutoff in km (NULL = bam default)

# --- Population weighting ---
USE_POP_WEIGHTS <- FALSE

# --- Sample restrictions ---
CLEAN_MODE <- "full"

# --- Covariates (match the headline penalized DLM) ---
INCLUDE_PANDEMIC_PHASE <- TRUE
ADDITIONAL_COVARS <- c(
    "prop_geneXpert",
    if (INCLUDE_PANDEMIC_PHASE) "state_pandemic_phase"
)

# --- Optional overlay: the headline (real-exposure) lag-response curve, saved
# by the main penalized run (e.g. lag_response_stageB.rds). If the file exists,
# it is overlaid on the placebo curve for a real-vs-placebo comparison figure;
# otherwise the placebo curve is plotted on its own. Set to NULL to skip.
HEADLINE_LOCAL_CURVE_RDS <- NULL

RUN_SUFFIX <- sprintf(
    "exceed%d_k%d_lag%d_%d_mind%d_seed%d",
    THRESHOLD, EXPOSURE_K, MIN_LAG, MAX_LAG, MIN_DIST_KM, SEED
)
RUN_DESCRIPTION <- sprintf(
    "Distant PM2.5 NCE (substitution/placebo, penalized DLM): %s >%d, lags %d-%d, min_dist=%dkm, seed=%d",
    POLLUTANT_TYPE, THRESHOLD, MIN_LAG, MAX_LAG, MIN_DIST_KM, SEED
)

cat("==============================================================\n")
cat(sprintf("DISTANT PM2.5 NCE (substitution/placebo) - PENALIZED DLM: %s > %d\n",
    POLLUTANT_TYPE, THRESHOLD))
cat(sprintf("  donor min_dist = %d km  |  seed = %d  |  Conley = %s km\n",
    MIN_DIST_KM, SEED, ifelse(is.null(CONLEY_CUTOFF), "NULL", CONLEY_CUTOFF)))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "spline_dlm_distant")
run_dirs <- create_run_output_dir(
    base_dir       = output_base,
    run_label      = "penalized_placebo",
    suffix         = RUN_SUFFIX,
    pandemic_phase = INCLUDE_PANDEMIC_PHASE,
    description    = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(run_dirs$log_dir,
    paste0("penalized_placebo_run_", run_timestamp, ".txt"))
log_lines <- character()


# ==============================================================================
# 2. LOAD AND CLEAN PANEL
# ==============================================================================

log_msg("Loading analysis panel...")
analysis_data <- readRDS(file.path(
    DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA
)) %>%
    filter(date_month >= START_DATE & date_month <= END_DATE)

if (CLEAN_MODE == "full") {
    log_msg("Applying clean_panel_data() - full sample restrictions (headline spec).")
    cleaned_result <- clean_panel_data(
        data                = analysis_data,
        min_population       = 1000,
        max_zero_frac        = 1.0,
        min_pm25_coverage    = 0.5,
        max_lag              = 24,
        require_full_panel   = TRUE,
        analysis_start_year  = 2003
    )
    analysis_df <- cleaned_result$data
} else {
    log_msg("CLEAN_MODE = 'none': dropping first MAX_LAG months per muni + NA lat/lon/population.")
    n_before <- nrow(analysis_data)
    analysis_df <- analysis_data %>%
        group_by(code_municip) %>%
        arrange(date_month, .by_group = TRUE) %>%
        slice(-(1:MAX_LAG)) %>%
        ungroup() %>%
        filter(!is.na(lat), !is.na(lon), !is.na(population), population > 0)
    log_msg(sprintf("  %d -> %d rows (dropped %d)",
        n_before, nrow(analysis_df), n_before - nrow(analysis_df)))
}

n_before_geo <- nrow(analysis_df)
analysis_df <- analysis_df[!is.na(analysis_df$lat) & !is.na(analysis_df$lon), ]
if (nrow(analysis_df) < n_before_geo) {
    log_msg(sprintf("Dropped %d rows with NA lat/lon",
        n_before_geo - nrow(analysis_df)))
}

ACTUAL_START_DATE <- as.Date(min(analysis_df$date_month))
ACTUAL_END_DATE   <- as.Date(max(analysis_df$date_month))
N_TB_CASES        <- sum(analysis_df[[OUTCOME_VAR]], na.rm = TRUE)

write_run_readme(
    run_dir     = run_dirs$run_dir,
    script_name = "run_distant_penalized_nce.R",
    description = RUN_DESCRIPTION,
    params = list(
        "PM25_SOURCE"       = PM25_SOURCE,
        "POLLUTANT_TYPE"    = POLLUTANT_TYPE,
        "THRESHOLD"         = THRESHOLD,
        "MIN_LAG"           = MIN_LAG,
        "MAX_LAG"           = MAX_LAG,
        "EXPOSURE_K"        = EXPOSURE_K,
        "MIN_DIST_KM"       = MIN_DIST_KM,
        "SEED"              = SEED,
        "MIN_COVERAGE_FRAC" = MIN_COVERAGE_FRAC,
        "SCALE_PER"         = SCALE_PER,
        "TEMP_LAG_DF"       = TEMP_LAG_DF,
        "PRECIP_LAG_DF"     = PRECIP_LAG_DF,
        "CONLEY_CUTOFF"     = ifelse(is.null(CONLEY_CUTOFF), "NULL", CONLEY_CUTOFF),
        "NTHREADS"          = NTHREADS,
        "CLEAN_MODE"        = CLEAN_MODE,
        "USE_POP_WEIGHTS"   = USE_POP_WEIGHTS,
        "ADDITIONAL_COVARS" = ADDITIONAL_COVARS,
        "OUTCOME_VAR"       = OUTCOME_VAR,
        "N_TB_CASES"        = format(N_TB_CASES, big.mark = ","),
        "START_DATE"        = as.character(ACTUAL_START_DATE),
        "END_DATE"          = as.character(ACTUAL_END_DATE)
    ),
    sections = list(
        "Model structure" = c(
            "Distant PM2.5 NCE, SUBSTITUTION (placebo) design on the penalized DLM.",
            "The real exposure is REPLACED by a random distant donor's exceedance",
            "history; the headline model is refitted on the donor exposure alone.",
            sprintf("Donor PM2.5 lags %d-%d (penalized P-spline, k=%d), donor >= %d km away",
                    MIN_LAG, MAX_LAG, EXPOSURE_K, MIN_DIST_KM),
            "Climate: temperature + precipitation unpenalized natural-spline cross-bases",
            "Fitting engine: bam(fREML) with paraPen -- NO discrete=TRUE (project rule)",
            "Fixed effects: code_municip + state_year + state_month",
            "Outcome: total_cases ~ ... + offset(log(population)), Poisson log-link",
            sprintf("Conley spatial HAC SEs (cutoff = %s km)",
                    ifelse(is.null(CONLEY_CUTOFF), "NULL", CONLEY_CUTOFF))
        )
    )
)

append_run_readme_section(run_dirs$run_dir, "Data extent (observed)",
    summarize_data_extent(analysis_df))

log_msg(sprintf("Panel: %d rows x %d cols | %d municipalities | %s TB cases",
    nrow(analysis_df), ncol(analysis_df),
    dplyr::n_distinct(analysis_df$code_municip),
    format(N_TB_CASES, big.mark = ",")))

analysis_df <- prepare_bam_factors(analysis_df)
if (INCLUDE_PANDEMIC_PHASE) {
    analysis_df <- add_pandemic_phase(analysis_df)
    log_msg(sprintf("Pandemic-phase levels: %s",
        paste(levels(analysis_df$pandemic_phase), collapse = ", ")))
}
pop_wts <- if (USE_POP_WEIGHTS) {
    analysis_df$population / mean(analysis_df$population)
} else NULL
if (USE_POP_WEIGHTS) log_msg("Population weighting: ENABLED")


# ==============================================================================
# 3. VARIABLE NAMES
# ==============================================================================

EXCEED_LAG_VARS  <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo")
TEMP_LAG_VARS    <- paste0("avg_temp_mean_lag",   1:MAX_LAG, "mo")
PRECIP_LAG_VARS  <- paste0("avg_precip_mean_lag", 1:MAX_LAG, "mo")
DONOR_LAG_VARS   <- make_distant_lag_varnames(EXCEED_LAG_VARS)  # rnce_<local>

stopifnot(all(EXCEED_LAG_VARS %in% names(analysis_df)))
has_climate <- all(TEMP_LAG_VARS %in% names(analysis_df)) &&
    all(PRECIP_LAG_VARS %in% names(analysis_df))
if (!has_climate) log_msg("WARNING: climate lag variables missing - climate adjustment omitted.")

log_msg(sprintf("Real exposure lags: %s ... %s", EXCEED_LAG_VARS[1], EXCEED_LAG_VARS[MAX_LAG]))
log_msg(sprintf("Donor (placebo) lags: %s ... %s", DONOR_LAG_VARS[1], DONOR_LAG_VARS[MAX_LAG]))


# ==============================================================================
# 4. RANDOM DONOR PAIRING (single seeded draw)
# ==============================================================================

log_msg("\nBuilding municipality centroids (EPSG:5880) and distance matrix...")
centroids <- analysis_df %>%
    distinct(code_municip, lat, lon) %>%
    filter(!is.na(lat), !is.na(lon)) %>%
    arrange(code_municip)
cent_sf <- sf::st_as_sf(centroids, coords = c("lon", "lat"), crs = 4326) %>%
    sf::st_transform(crs = 5880)

munis <- as.character(unique(analysis_df$code_municip))
cent_sf <- cent_sf[match(munis, as.character(cent_sf$code_municip)), ]

D_m  <- sf::st_distance(cent_sf)
D_km <- as.numeric(D_m) / 1000
dim(D_km) <- dim(D_m)
diag(D_km) <- -Inf

good_munis   <- high_coverage_munis(analysis_df, EXCEED_LAG_VARS[1],
                                    min_frac = MIN_COVERAGE_FRAC)
eligible_idx <- which(munis %in% good_munis)
log_msg(sprintf("Eligible donor pool: %d / %d munis (>= %.0f%% coverage)",
    length(eligible_idx), length(munis), 100 * MIN_COVERAGE_FRAC))

pair_table <- generate_random_distant_pairs(
    munis, D_km, min_dist_km = MIN_DIST_KM, seed = SEED, eligible_idx = eligible_idx
)
log_msg(sprintf(
    "Random donor assignment (seed %d): %d pairs | distance mean %.0f km, min %.0f km, max %.0f km",
    SEED, nrow(pair_table), mean(pair_table$dist_km),
    min(pair_table$dist_km), max(pair_table$dist_km)
))
saveRDS(pair_table, file.path(run_dirs$results_dir, "pair_table.rds"))

append_run_readme_section(run_dirs$run_dir, "Random donor assignment", c(
    sprintf("Seed                : %d", SEED),
    sprintf("Min distance floor  : %d km", MIN_DIST_KM),
    sprintf("Eligible donors     : %d / %d munis (>= %.0f%% coverage)",
            length(eligible_idx), length(munis), 100 * MIN_COVERAGE_FRAC),
    sprintf("Donor distance (km) : mean %.0f, min %.0f, max %.0f",
            mean(pair_table$dist_km), min(pair_table$dist_km), max(pair_table$dist_km))
))


# ==============================================================================
# 5. ATTACH DONOR LAG BLOCK (the substituted exposure)
# ==============================================================================

log_msg("\nAttaching donor PM2.5 exceedance lag block (the substituted exposure)...")
working_data <- attach_distant_lag_block(
    panel            = analysis_df,
    pair_table       = pair_table,
    local_lag_vars   = EXCEED_LAG_VARS,
    distant_lag_vars = DONOR_LAG_VARS
)
working_data <- as.data.frame(working_data)

# The data.table self-join coerces the factor join key (code_municip) back to
# character; re-assert the FE factors so the fit matches the headline spec.
working_data <- prepare_bam_factors(working_data)

n_na_donor <- sum(!stats::complete.cases(working_data[, DONOR_LAG_VARS, drop = FALSE]))
log_msg(sprintf("Rows with >=1 NA donor lag: %d / %d (%.2f%%) - dropped by na.action at fit time",
    n_na_donor, nrow(working_data), 100 * n_na_donor / nrow(working_data)))

# --- Real vs donor collinearity diagnostic (per-lag raw correlation) ---
raw_cor_df <- data.frame(lag = MIN_LAG:MAX_LAG, pearson = NA_real_, n = NA_integer_)
for (i in seq_along(EXCEED_LAG_VARS)) {
    lv <- working_data[[EXCEED_LAG_VARS[i]]]
    dv <- working_data[[DONOR_LAG_VARS[i]]]
    ok <- stats::complete.cases(lv, dv)
    if (sum(ok) >= 100L) {
        raw_cor_df$pearson[i] <- stats::cor(lv[ok], dv[ok])
        raw_cor_df$n[i]       <- sum(ok)
    }
}
saveRDS(raw_cor_df, file.path(run_dirs$results_dir, "real_vs_donor_lag_correlations.rds"))
log_msg(sprintf("Real-vs-donor raw correlation: mean |r| = %.3f, max |r| = %.3f (per lag)",
    mean(abs(raw_cor_df$pearson), na.rm = TRUE),
    max(abs(raw_cor_df$pearson), na.rm = TRUE)))


# ==============================================================================
# 6. FIT PLACEBO MODEL (donor exposure substituted for the real one)
# ==============================================================================

log_msg("\n============================================================")
log_msg("Fitting penalized DLM on the DONOR exposure (placebo)...")
log_msg("Engine: bam(fREML), no discrete | this is the slow step (~6-7 h).")
log_msg("============================================================")

fit <- fit_substitution_nce_penalized(
    data              = working_data,
    exposure_lag_vars = DONOR_LAG_VARS,
    temp_lag_vars     = if (has_climate) TEMP_LAG_VARS   else NULL,
    precip_lag_vars   = if (has_climate) PRECIP_LAG_VARS else NULL,
    additional_covars = ADDITIONAL_COVARS,
    fe_terms          = c("code_municip", "state_year", "state_month"),
    lag_range         = LAG_RANGE,
    exposure_k        = EXPOSURE_K,
    temp_lag_df       = TEMP_LAG_DF,
    precip_lag_df     = PRECIP_LAG_DF,
    outcome_var       = OUTCOME_VAR,
    conley_cutoff     = CONLEY_CUTOFF,
    scale_per         = SCALE_PER,
    family            = poisson(link = "log"),
    pop_weights       = pop_wts,
    nthreads          = NTHREADS,
    verbose           = TRUE
)
cum_placebo <- fit$cum
log_msg(sprintf("Model fitted in %.1f minutes | n = %s | edf = %.1f",
    fit$elapsed_min, format(fit$n_obs, big.mark = ","), fit$edf))
log_msg(sprintf("PLACEBO (donor) cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
    SCALE_PER, THRESHOLD, cum_placebo$pct_change,
    cum_placebo$pct_change_lower, cum_placebo$pct_change_upper))


# ==============================================================================
# 7. SECURE THE RESULT  (cheap saves first, THEN disarm cleanup)
# ==============================================================================
# A single fit is ~6-7 h. arm_run_cleanup() installs a GLOBAL error handler that
# DELETES the entire run directory on any uncaught error while armed
# (disarm_run_cleanup only fires at script end). So the moment the fit exists we
# persist the essentials, then disarm, so a plotting glitch below can never
# throw away a 6-7 h fit.

log_msg("\nSecuring scientific outputs before post-processing...")

saveRDS(fit$curve,
    file.path(run_dirs$results_dir, "lag_response_pm25_donor_placebo.rds"))

placebo_sig <- cum_placebo$pct_change_lower > 0 || cum_placebo$pct_change_upper < 0
summary_df <- data.frame(
    component  = "PM2.5 Donor (placebo)",
    pct_change = cum_placebo$pct_change,
    lower      = cum_placebo$pct_change_lower,
    upper      = cum_placebo$pct_change_upper,
    stringsAsFactors = FALSE
)
saveRDS(summary_df, file.path(run_dirs$results_dir, "cumulative_summary.rds"))

attr(fit$model, "train_start_date") <- ACTUAL_START_DATE
attr(fit$model, "train_end_date")   <- ACTUAL_END_DATE
saveRDS(slim_bam_model(fit$model),
    file.path(run_dirs$models_dir, "model_penalized_placebo.rds"))

append_run_readme_section(run_dirs$run_dir, "Result", c(
    sprintf("Placebo (donor) cumulative : %.3f%% [%.3f, %.3f]  (per %d days >%d, Conley 95%% CI)",
            cum_placebo$pct_change, cum_placebo$pct_change_lower,
            cum_placebo$pct_change_upper, SCALE_PER, THRESHOLD),
    sprintf("Placebo significant        : %s",
            ifelse(placebo_sig, "YES (flag)", "no (passes falsification)")),
    sprintf("Fit n                      : %s muni-months", format(fit$n_obs, big.mark = ",")),
    sprintf("edf                        : %.1f", fit$edf)
))

# Flush the log and DISARM: the expensive result is now on disk.
writeLines(log_lines, log_path)
disarm_run_cleanup(.cleanup_state)
log_msg("[OK] Model + curve saved; cleanup DISARMED. Remaining steps are best-effort.")


# ==============================================================================
# 8. BEST-EFFORT DIAGNOSTICS & PLOTS
# ==============================================================================

try_step <- function(label, fn) {
    tryCatch(fn(), error = function(e)
        log_msg(sprintf("[WARN] %s failed (skipped): %s", label, conditionMessage(e))))
}
y_lab <- sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER)

log_msg("Generating diagnostics and lag-response plots (best-effort)...")

# --- Model diagnostics ---
try_step("bam diagnostics", function() {
    diag_path <- file.path(run_dirs$results_dir, "diagnostics_penalized_placebo.rds")
    save_bam_diagnostics(fit$model, fit$working_data, diag_path,
        cb_prefixes = "dl_exp")
    plot_bam_diagnostics(
        diag_df = readRDS(diag_path),
        model   = fit$model,
        path    = file.path(run_dirs$plots_dir, "diagnostics_penalized_placebo.pdf"),
        title   = sprintf("Distant PM2.5 NCE placebo (penalized) - exceed%d, lags %d-%d",
                          THRESHOLD, MIN_LAG, MAX_LAG)
    )
})

# --- Climate lag-response ---
if (fit$has_climate) {
    try_step("climate lag-response", function() {
        extract_and_plot_climate_lag_response(
            model            = fit$model,
            cb_temp          = fit$cb_temp,
            cb_precip        = fit$cb_precip,
            scale_per_temp   = SCALE_PER_TEMP,
            scale_per_precip = SCALE_PER_PRECIP,
            stage_label      = "penalized_placebo",
            title_suffix     = "",
            results_dir      = run_dirs$results_dir,
            plots_dir        = run_dirs$plots_dir,
            file_suffix      = "penalized_placebo"
        )
    })
}

# --- Placebo lag-response ---
try_step("placebo lag-response plot", function() {
    p <- plot_lag_response_bam(
        fit$curve, y_scale = "pct_change", color = "#7F7F7F", ylab = y_lab,
        title = bquote("Placebo NCE lag-response (distant donor):" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD))
    )
    ggsave(file.path(run_dirs$plots_dir, "lag_response_pm25_donor_placebo.pdf"),
        p, width = 8, height = 5, dpi = 300)
})

# --- Real-vs-placebo overlay (if the headline curve is available) ---
try_step("real-vs-placebo overlay plot", function() {
    placebo_df <- fit$curve %>% mutate(source = "Placebo (distant donor)", time = lag)
    have_real <- !is.null(HEADLINE_LOCAL_CURVE_RDS) && file.exists(HEADLINE_LOCAL_CURVE_RDS)
    plot_df <- if (have_real) {
        real_curve <- readRDS(HEADLINE_LOCAL_CURVE_RDS)
        bind_rows(real_curve %>% mutate(source = "Real (local)", time = lag), placebo_df)
    } else {
        log_msg("  (no headline curve supplied -- plotting placebo only)")
        placebo_df
    }
    pal <- c("Real (local)" = COLOR_PRIMARY, "Placebo (distant donor)" = "#7F7F7F")
    p <- ggplot(plot_df, aes(x = time, y = pct_change, color = source, fill = source)) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
        geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
            alpha = 0.12, color = NA) +
        geom_line(linewidth = 1) + geom_point(size = 2) +
        scale_color_manual(values = pal) + scale_fill_manual(values = pal) +
        scale_x_continuous(breaks = seq(MIN_LAG, MAX_LAG, by = 3)) +
        labs(x = "Lag (months)", y = y_lab,
            title = bquote("Distant PM2.5 NCE (placebo):" ~ .(POLLUTANT_TYPE) ~ ">" ~ .(THRESHOLD) ~ "exceedance" %->% "TB"),
            subtitle = sprintf(
                "Placebo cumulative: %.2f%% [%.2f%%, %.2f%%]  (donor >= %d km, seed %d)",
                cum_placebo$pct_change, cum_placebo$pct_change_lower,
                cum_placebo$pct_change_upper, MIN_DIST_KM, SEED),
            color = NULL, fill = NULL) +
        theme_template() +
        theme(panel.grid.minor = element_blank(),
              plot.title = element_text(face = "bold"), legend.position = "bottom")
    ggsave(file.path(run_dirs$plots_dir, "real_vs_placebo_combined.pdf"),
        p, width = 10, height = 5.5, dpi = 300)
    ggsave(file.path(run_dirs$plots_dir, "real_vs_placebo_combined.png"),
        p, width = 10, height = 5.5, dpi = 300)
})

# --- Per-lag real-vs-donor correlation ---
try_step("real-vs-donor correlation plot", function() {
    p <- ggplot(raw_cor_df, aes(x = lag, y = pearson)) +
        geom_hline(yintercept = 0, color = "grey40", linetype = "dashed") +
        geom_line(color = "#2166AC", linewidth = 0.6) +
        geom_point(color = "#2166AC", size = 1.8) +
        coord_cartesian(ylim = c(-0.3, 1)) +
        labs(x = "Lag (months)", y = "Pearson correlation",
            title = sprintf("Real vs donor PM2.5 exceedance correlation per lag (T=%d, seed=%d)",
                             THRESHOLD, SEED)) +
        theme_project()
    ggsave(file.path(run_dirs$plots_dir, "real_vs_donor_correlations.pdf"),
        p, width = 8, height = 5, dpi = 300)
})


# ==============================================================================
# 9. FINAL SUMMARY
# ==============================================================================

log_msg("\n============================================================")
log_msg(sprintf("SUMMARY - placebo cumulative effect (per %d days >%d)", SCALE_PER, THRESHOLD))
log_msg("============================================================")
print(summary_df, row.names = FALSE)
if (placebo_sig) {
    log_msg("[WARN] Placebo (donor) effect is SIGNIFICANT - potential residual spatial confounding.")
} else {
    log_msg("[OK] Placebo (donor) effect is NULL - consistent with a local, causal interpretation.")
}

writeLines(log_lines, log_path)
log_msg(sprintf("\nAll outputs saved to: %s", run_dirs$run_dir))

cat("\n==============================================================\n")
cat("DISTANT PM2.5 NCE (penalized, placebo) COMPLETE\n")
cat("==============================================================\n\n")
disarm_run_cleanup(.cleanup_state)  # idempotent; already disarmed after the fit
