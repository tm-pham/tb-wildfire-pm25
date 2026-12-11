# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Distant PM2.5 NCE - substitution/placebo PERMUTATION test
# ------------------------------------------------------------------------------
# Description:
# Placebo permutation negative-control test for the collapsed-lag PM2.5 -> TB
# threshold model (fixest::fepois). SUBSTITUTION design: in each of N_DRAWS
# random donor assignments, the real exposure is REPLACED by a distant donor
# municipality's exceedance history (>= MIN_DIST_KM away) and the model is
# refitted on the donor exposure ALONE (no local term). This yields the
# empirical (permutation) distribution of the placebo coefficient, which is
# compared to the real-exposure coefficient from a reference fit.
#
# This is the fast-engine companion to the single-fit penalized placebo
# (11_distant_PM25/penalized/run_distant_penalized_nce.R): the collapsed-lag
# fepois fit costs seconds, so 1,000 refits are feasible here (each penalized
# fit is ~6-7 h, so only one is run there).
#
# Backend: fixest::fepois() with Conley spatial SEs, FE = code_municip +
# state_year + state_month, climate = 3-month grouped ns splines, log-pop offset.
#
# Outputs:
#   {PANEL_RESULTS}/spline_dlm_distant/{ts}_subst_perm_exceed{T}_lag{L}mo_mind{D}_B{N}/
#       README.txt, results/, plots/, log/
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

THRESHOLD     <- 25       # PM2.5 exceedance threshold (precomputed column)
COLLAPSED_LAG <- 12       # months. Must be in PM25_LAG_MONTHS = c(3,6,9,12,15,18,24)
MIN_DIST_KM   <- 1500     # minimum acceptable donor distance
N_DRAWS       <- 500     # number of placebo permutation draws
CONLEY_CUTOFF <- 300      # Conley spatial SE cutoff in km (matches headline);
                          # used for the REFERENCE real-effect CI.
DRAW_CONLEY   <- FALSE    # compute Conley vcov on each placebo draw? The
                          # permutation null reads point estimates only, so per-
                          # draw Conley is unnecessary (placebo COEFFICIENTS are
                          # identical either way). NB it is NOT the bottleneck:
                          # per draw is dominated by the Poisson fit (~30 s on the
                          # full panel), so ~1,000 draws ~ 8-9 h regardless.
SCALE_PER     <- 14       # report effects per +SCALE_PER high-exposure days
BASE_SEED     <- 1L       # draws use seeds BASE_SEED, BASE_SEED+1, ...
MIN_COVERAGE_FRAC <- 0.9  # min monthly coverage for a muni to be eligible as DONOR

# --- Sample restrictions ---
# "full" : apply all clean_panel_data() filters (matches the penalized placebo
#          run for sample comparability).
# "none" : drop first COLLAPSED_LAG months per muni + NA lat/lon only.
CLEAN_MODE <- "full"

RUN_SUFFIX <- sprintf(
    "exceed%d_lag%dmo_mind%d_B%d",
    THRESHOLD, COLLAPSED_LAG, MIN_DIST_KM, N_DRAWS
)
RUN_DESCRIPTION <- sprintf(
    "Substitution placebo permutation (collapsed %dmo, B=%d): PM2.5 >%d, min_dist=%dkm",
    COLLAPSED_LAG, N_DRAWS, THRESHOLD, MIN_DIST_KM
)

cat("==============================================================\n")
cat("DISTANT PM2.5 NCE - SUBSTITUTION PLACEBO PERMUTATION TEST\n")
cat(sprintf("  PM2.5 > %d  |  collapsed %d-mo lag  |  B = %d  |  min_dist = %d km\n",
    THRESHOLD, COLLAPSED_LAG, N_DRAWS, MIN_DIST_KM))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "spline_dlm_distant")
run_dirs <- create_run_output_dir(
    base_dir    = output_base,
    run_label   = "subst_perm",
    suffix      = RUN_SUFFIX,
    description = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

write_run_readme(
    run_dir     = run_dirs$run_dir,
    script_name = "run_distant_substitution_perm.R",
    description = RUN_DESCRIPTION,
    params = list(
        "PM25_SOURCE"       = PM25_SOURCE,
        "THRESHOLD"         = THRESHOLD,
        "COLLAPSED_LAG"     = COLLAPSED_LAG,
        "MIN_DIST_KM"       = MIN_DIST_KM,
        "N_DRAWS"           = N_DRAWS,
        "CONLEY_CUTOFF"     = CONLEY_CUTOFF,
        "BASE_SEED"         = BASE_SEED,
        "MIN_COVERAGE_FRAC" = MIN_COVERAGE_FRAC,
        "SCALE_PER"         = SCALE_PER,
        "CLEAN_MODE"        = CLEAN_MODE,
        "OUTCOME_VAR"       = OUTCOME_VAR,
        "START_DATE"        = as.character(START_DATE),
        "END_DATE"          = as.character(END_DATE)
    ),
    sections = list(
        "Model structure" = c(
            "Substitution placebo: donor exposure REPLACES the real one (no local term).",
            "Backend: fixest::fepois() with Conley spatial SEs",
            sprintf("Exposure: pm25_exceed%d_lag%dmo (donor's series, borrowed)",
                    THRESHOLD, COLLAPSED_LAG),
            "Climate: 3-month grouped means wrapped in splines::ns(., df=3 or 4)",
            "Fixed effects: code_municip + state_year + state_month",
            "Outcome: total_cases ~ ... + offset(log(population)), Poisson log-link"
        )
    )
)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(run_dirs$log_dir,
    paste0("subst_perm_run_", run_timestamp, ".txt"))
log_lines <- character()


# ==============================================================================
# 2. LOAD AND CLEAN PANEL
# ==============================================================================

log_msg("Loading panel data...")
analysis_data <- readRDS(file.path(DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA)) %>%
    filter(date_month >= START_DATE & date_month <= END_DATE)

if (CLEAN_MODE == "full") {
    log_msg("Applying clean_panel_data() - full sample restrictions.")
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
    log_msg("CLEAN_MODE = 'none': dropping first COLLAPSED_LAG months per muni + NA lat/lon only.")
    analysis_df <- analysis_data %>%
        group_by(code_municip) %>%
        arrange(date_month, .by_group = TRUE) %>%
        slice(-(1:COLLAPSED_LAG)) %>%
        ungroup()
}

n_before_geo <- nrow(analysis_df)
analysis_df <- analysis_df[!is.na(analysis_df$lat) & !is.na(analysis_df$lon), ]
if (nrow(analysis_df) < n_before_geo) {
    log_msg(sprintf("Dropped %d rows with NA lat/lon",
        n_before_geo - nrow(analysis_df)))
}

append_run_readme_section(run_dirs$run_dir, "Data extent (observed)",
    summarize_data_extent(analysis_df))
log_msg(sprintf("Cleaned panel: %d rows, %d municipalities",
    nrow(analysis_df), dplyr::n_distinct(analysis_df$code_municip)))

LOCAL_COL <- sprintf("pm25_exceed%d_lag%dmo", THRESHOLD, COLLAPSED_LAG)
if (!LOCAL_COL %in% names(analysis_df)) {
    stop("Exceedance column not found: ", LOCAL_COL, " (check PM25_LAG_MONTHS).")
}

# --- Column pruning (memory) ---------------------------------------------------
# The collapsed panel carries hundreds of columns (~3.3 GB) and the randomization
# loop copies the whole panel on every draw (attach_distant_exposure), so the
# transient footprint is several GB * B and OOM-kills the process. We keep EVERY
# municipality and row (the "no population filter" rule stands) and instead drop
# the columns the placebo permutation never touches: it needs only the keys, the
# offset, coordinates, the FE factors, the collapsed exposure, and the 3-month
# grouped climate columns referenced by default_collapsed_climate_vars().
CLIMATE_BLOCKS  <- c("1_3", "4_6", "7_9", "10_12", "13_15", "16_18")
KEEP_COLS <- unique(c(
    "code_municip", "date_month", OUTCOME_VAR, "population", "lat", "lon",
    "state_year", "state_month", LOCAL_COL,
    paste0("avg_temp_mean_lag",   CLIMATE_BLOCKS, "mo"),
    paste0("avg_precip_mean_lag", CLIMATE_BLOCKS, "mo")
))
missing_keep <- setdiff(KEEP_COLS, names(analysis_df))
if (length(missing_keep) > 0L) {
    stop("Required columns missing from panel: ", paste(missing_keep, collapse = ", "))
}
n_cols_before <- ncol(analysis_df)
analysis_df <- analysis_df[, KEEP_COLS, drop = FALSE]
invisible(gc())
log_msg(sprintf("Pruned panel columns %d -> %d (kept all %d munis / %d rows)",
    n_cols_before, ncol(analysis_df),
    dplyr::n_distinct(analysis_df$code_municip), nrow(analysis_df)))


# ==============================================================================
# 3. MUNICIPALITY CENTROIDS (EPSG:5880)
# ==============================================================================

log_msg("Building centroid sf object (EPSG:5880)...")
centroids <- analysis_df %>%
    distinct(code_municip, lat, lon) %>%
    filter(!is.na(lat), !is.na(lon)) %>%
    arrange(code_municip)
cent_sf <- sf::st_as_sf(centroids, coords = c("lon", "lat"), crs = 4326) %>%
    sf::st_transform(crs = 5880)
log_msg(sprintf("  %d centroids", nrow(cent_sf)))


# ==============================================================================
# 4. REFERENCE REAL-EXPOSURE FIT (the observed effect)
# ==============================================================================

log_msg("\nFitting REFERENCE model (real exposure alone)...")
ref_fit <- fit_nce_collapsed_fepois(
    panel        = analysis_df,
    local_col    = LOCAL_COL,
    distant_col  = NULL,
    design       = "joint",      # local-only reference (no donor term)
    climate_vars = default_collapsed_climate_vars(),
    conley_cutoff = CONLEY_CUTOFF
)
ref_beta <- ref_fit$local_beta
log_msg(sprintf(
    "Reference real-exposure beta: %.5f  SE = %.5f   95%% CI [%.5f, %.5f]   n = %d",
    ref_beta, ref_fit$local_se, ref_fit$local_lo, ref_fit$local_hi, ref_fit$n_obs
))
saveRDS(ref_fit, file.path(run_dirs$results_dir, "reference_real_fit.rds"))


# ==============================================================================
# 5. PLACEBO PERMUTATION BATCH (donor substituted, B draws)
# ==============================================================================

log_msg(sprintf("\nRunning %d placebo permutation draws (donor substituted)...", N_DRAWS))
results <- run_nce_randomization(
    panel         = analysis_df,
    cent_sf       = cent_sf,
    threshold     = THRESHOLD,
    collapsed_lag = COLLAPSED_LAG,
    min_dist_km   = MIN_DIST_KM,
    n_draws       = N_DRAWS,
    # NA -> skip per-draw Conley (permutation null uses point estimates only).
    conley_cutoff = if (DRAW_CONLEY) CONLEY_CUTOFF else NA,
    base_seed     = BASE_SEED,
    design        = "substitution",   # donor REPLACES real exposure each draw
    min_coverage_frac = MIN_COVERAGE_FRAC
)
# In substitution mode the donor (placebo) coefficient is reported in the
# distant_* columns; local_* are NA (no local term in the fit).
arrow::write_parquet(results,
    file.path(run_dirs$results_dir,
        sprintf("draws_T%d_lag%dmo_mind%d.parquet", THRESHOLD, COLLAPSED_LAG, MIN_DIST_KM)))


# ==============================================================================
# 6. PERMUTATION INFERENCE
# ==============================================================================

diag_summary <- summarize_nce_results(results, reference_local_beta = ref_beta)
saveRDS(diag_summary, file.path(run_dirs$results_dir, "summary.rds"))
arrow::write_parquet(diag_summary, file.path(run_dirs$results_dir, "summary.parquet"))

if (diag_summary$n_converged == 0L) {
    stop(sprintf("All %d placebo draws failed to converge.", N_DRAWS))
}

# Convert log betas to % change per +SCALE_PER high-exposure days.
pct <- function(b) (exp(b * SCALE_PER) - 1) * 100
ref_pct <- pct(ref_beta)

# Permutation p-values (placebo distribution vs the real-exposure coefficient):
#   two-sided : Pr(|placebo| >= |real|);  one-sided : Pr(placebo >= real).
log_msg("\n============================================================")
log_msg("PLACEBO PERMUTATION RESULT")
log_msg("============================================================")
log_msg(sprintf("Converged placebo draws : %d / %d", diag_summary$n_converged, N_DRAWS))
log_msg(sprintf("Real-exposure effect    : %+.3f%% (beta %+.5f)  (per %d days >%d)",
    ref_pct, ref_beta, SCALE_PER, THRESHOLD))
log_msg(sprintf("Placebo mean / median   : %+.3f%% / %+.3f%%",
    pct(diag_summary$distant_beta_mean), pct(diag_summary$distant_beta_median)))
log_msg(sprintf("Placebo 95%% range       : [%+.3f%%, %+.3f%%]",
    pct(diag_summary$distant_beta_q025), pct(diag_summary$distant_beta_q975)))
log_msg(sprintf("Permutation p (two-sided, |placebo| >= |real|) = %.4f", diag_summary$p_two_sided))
log_msg(sprintf("Permutation p (one-sided, placebo >= real)     = %.4f", diag_summary$p_one_sided))
log_msg(sprintf("Mean donor distance     : %.0f km (floor %d km)",
    diag_summary$mean_pair_dist, MIN_DIST_KM))
log_msg(sprintf("Mean real-donor cor     : %+.4f", diag_summary$mean_cor_local_distant))

if (!is.na(diag_summary$p_two_sided) && diag_summary$p_two_sided < 0.05) {
    log_msg("[OK] Real effect is extreme vs the placebo null (two-sided p<0.05).")
} else {
    log_msg("[WARN] Real effect is NOT extreme vs the placebo null - check for residual confounding.")
}

append_run_readme_section(run_dirs$run_dir, "Placebo permutation result", c(
    sprintf("Converged placebo draws : %d / %d", diag_summary$n_converged, N_DRAWS),
    sprintf("Real-exposure effect    : %+.3f%% (per %d days >%d)", ref_pct, SCALE_PER, THRESHOLD),
    sprintf("Placebo mean            : %+.3f%%", pct(diag_summary$distant_beta_mean)),
    sprintf("Placebo 95%% range       : [%+.3f%%, %+.3f%%]",
            pct(diag_summary$distant_beta_q025), pct(diag_summary$distant_beta_q975)),
    sprintf("Permutation p (two-sided): %.4f", diag_summary$p_two_sided),
    sprintf("Permutation p (one-sided): %.4f", diag_summary$p_one_sided),
    sprintf("Mean donor distance (km): %.0f", diag_summary$mean_pair_dist),
    sprintf("Mean real-donor cor     : %+.4f", diag_summary$mean_cor_local_distant)
))


# ==============================================================================
# 7. PLOT - placebo null distribution vs the real effect
# ==============================================================================

ok <- results[converged == TRUE]
ok[, placebo_pct := pct(distant_beta)]

theme_compact <- theme(
    plot.title    = element_text(size = 12, face = "bold"),
    plot.subtitle = element_text(size = 9),
    axis.title    = element_text(size = 10),
    axis.text     = element_text(size = 9)
)

p_null <- ggplot(ok, aes(x = placebo_pct)) +
    geom_histogram(aes(y = after_stat(density)),
        bins = 40, fill = COLOR_NEUTRAL, color = "white", linewidth = 0.2) +
    geom_density(color = COLOR_NEUTRAL, linewidth = 0.6) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = ref_pct, color = COLOR_PRIMARY, linewidth = 1) +
    annotate("text", x = ref_pct, y = Inf,
        label = sprintf("  Real effect = %+.2f%%", ref_pct),
        hjust = 0, vjust = 1.5, color = COLOR_PRIMARY, size = 3.5) +
    labs(
        x = sprintf("Placebo (donor) cumulative effect, %% per %d high-exposure days", SCALE_PER),
        y = "Density",
        title = sprintf("Placebo permutation null: distant-donor PM2.5 (B = %d)", diag_summary$n_converged),
        subtitle = sprintf(
            "Two-sided p = %.4f  |  one-sided p = %.4f  |  min donor dist = %d km",
            diag_summary$p_two_sided, diag_summary$p_one_sided, MIN_DIST_KM)
    ) +
    theme_template() + theme_compact
ggsave(file.path(run_dirs$plots_dir, "placebo_null_distribution.pdf"),
    p_null, width = 10, height = 6, dpi = 300)
ggsave(file.path(run_dirs$plots_dir, "placebo_null_distribution.png"),
    p_null, width = 10, height = 6, dpi = 300)


# ==============================================================================
# 8. FINAL LOG
# ==============================================================================

writeLines(log_lines, log_path)
log_msg(sprintf("\nAll outputs saved to: %s", run_dirs$run_dir))

cat("\n==============================================================\n")
cat("SUBSTITUTION PLACEBO PERMUTATION TEST COMPLETE\n")
cat("==============================================================\n\n")
disarm_run_cleanup(.cleanup_state)
