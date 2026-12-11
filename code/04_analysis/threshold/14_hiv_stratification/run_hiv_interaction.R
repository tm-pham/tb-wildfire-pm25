# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: HIV-Status Interaction — Spline DLM
# ------------------------------------------------------------------------------
# Description:
# Fits a SINGLE model with PM2.5 exceedance lag blocks interacted with HIV
# status (2 groups: HIV+, HIV-). The panel is stacked into long format so
# each (municipality, month) contributes two rows — one per HIV group — with
# the outcome being cases_hiv_positive or cases_hiv_negative.
#
# This tests whether the PM2.5→TB lag-response differs by HIV co-infection
# status. A significant interaction (Wald test) means the exposure effect
# operates differently in HIV+ vs HIV- TB patients.
#
# The lag basis can be penalized P-spline or unpenalized ns (toggle via
# USE_PENALIZED).
#
# Prerequisite:
#   Run 05_prepare_hiv_stratified_panel_data.R first.
#
# Run order:
#   1. code/02_data_processing/create_panel_data/05_prepare_hiv_stratified_panel_data.R
#   2. This script
#
# Outputs:
#   {PANEL_RESULTS}/hiv_stratified/
#   +-- {YYYYMMDD_HHMMSS}_hiv_interaction[_{suffix}]/
#       +-- README.txt, models/, results/, plots/, log/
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
USE_PENALIZED <- T
LAG_DF        <- 4

# --- Exposure definition ---
POLLUTANT_TYPE <- "PM2.5"
THRESHOLD      <- 25
TYPE_CLEAN     <- tolower(gsub("[^A-Za-z0-9]", "", POLLUTANT_TYPE))

# --- Model parameters ---
MAX_LAG    <- 24
MIN_LAG    <- 1
LAG_K      <- 8
SCALE_PER  <- 14
NTHREADS   <- 1
TEMP_LAG_DF   <- 3 # df for temperature cross-basis (unpenalized only)
PRECIP_LAG_DF <- 3 # df for precipitation cross-basis (unpenalized only)
# When TRUE, fit climate covariate as a penalized P-spline over the lag
# index (paraPen, smoothness via fREML) using basis dimension *_LAG_K.
# When FALSE, use the fixed-df natural-spline cross-basis (*_LAG_DF).
# Independent of USE_PENALIZED (which controls the pollutant blocks).
TEMP_PENALIZED   <- F
PRECIP_PENALIZED <- F
TEMP_LAG_K       <- 8
PRECIP_LAG_K     <- 8
SCALE_PER_TEMP   <- 5
SCALE_PER_PRECIP <- 10
CONLEY_CUTOFF <- 300
LAG_RANGE     <- c(MIN_LAG, MAX_LAG)

# --- Population weighting ---
USE_POP_WEIGHTS <- FALSE

# --- Sample restrictions ---
CLEAN_MODE <- "full"

# --- Study period ---
STUDY_START <- NULL
STUDY_END   <- NULL

# --- Covariates ---
# INCLUDE_PANDEMIC_PHASE = TRUE adds a 5-level pandemic-phase factor as a covariate.
INCLUDE_PANDEMIC_PHASE <- TRUE
ADDITIONAL_COVARS <- c(
    "prop_geneXpert",
    if (INCLUDE_PANDEMIC_PHASE) "state_pandemic_phase"
)

# --- HIV groups ---
GROUP_LEVELS <- c("hiv_positive", "hiv_negative")
GROUP_LABELS <- c(
    hiv_positive = "HIV+ (positive)",
    hiv_negative = "HIV- (negative)"
)
GROUP_COLORS <- c(
  "HIV+ (positive)" = "#7A0177",
  "HIV- (negative)"  = "#377EB8"
)

# --- Per-run identification ---
basis_label <- if (USE_PENALIZED) sprintf("penalized_k%d", LAG_K) else sprintf("ns_df%d", LAG_DF)
RUN_SUFFIX <- sprintf("hiv_interact_exceed%d_%s_lag%d_%d",
    THRESHOLD, basis_label, MIN_LAG, MAX_LAG)
RUN_DESCRIPTION <- sprintf(
    "HIV interaction: %s > %d x HIV status, %s, lag %d-%d",
    POLLUTANT_TYPE, THRESHOLD, basis_label, MIN_LAG, MAX_LAG
)

cat("==============================================================\n")
cat(sprintf("HIV INTERACTION: %s > %d EXCEEDANCE\n", POLLUTANT_TYPE, THRESHOLD))
cat(sprintf("Basis: %s\n",
    if (USE_PENALIZED) paste0("Penalized P-spline, k=", LAG_K)
    else paste0("Unpenalized ns, df=", LAG_DF)))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY SETUP
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "hiv_stratified")
run_dirs <- create_run_output_dir(
    base_dir    = output_base,
    run_label   = "hiv_interaction",
    suffix      = RUN_SUFFIX,
    pandemic_phase = INCLUDE_PANDEMIC_PHASE
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

write_run_readme(
    run_dir     = run_dirs$run_dir,
    script_name = "run_hiv_interaction.R",
    description = RUN_DESCRIPTION,
    params = list(
        "PM25_SOURCE"       = PM25_SOURCE,
        "THRESHOLD"         = THRESHOLD,
        "USE_PENALIZED"     = USE_PENALIZED,
        "LAG_K"             = LAG_K,
        "LAG_DF"            = LAG_DF,
        "MIN_LAG"           = MIN_LAG,
        "MAX_LAG"           = MAX_LAG,
        "SCALE_PER"         = SCALE_PER,
        "CONLEY_CUTOFF"     = CONLEY_CUTOFF,
        "TEMP_LAG_DF"       = TEMP_LAG_DF,
        "PRECIP_LAG_DF"     = PRECIP_LAG_DF,
        "TEMP_PENALIZED"    = TEMP_PENALIZED,
        "PRECIP_PENALIZED"  = PRECIP_PENALIZED,
        "TEMP_LAG_K"        = TEMP_LAG_K,
        "PRECIP_LAG_K"      = PRECIP_LAG_K,
        "CLEAN_MODE"        = CLEAN_MODE,
        "STUDY_START"       = if (is.null(STUDY_START)) "NULL" else as.character(STUDY_START),
        "STUDY_END"         = if (is.null(STUDY_END))   "NULL" else as.character(STUDY_END),
        "ADDITIONAL_COVARS" = ADDITIONAL_COVARS,
        "OUTCOME_VAR"       = "cases (stacked by HIV group)"
    ),
    sections = list(
        "Model structure" = c(
            "Single bam() model with HIV x lag interaction",
            "2 HIV-specific penalized lag blocks for PM2.5 (4 total with climate)",
            sprintf("Lag basis: %s", basis_label),
            "Stacked panel: each (muni, month) appears twice (HIV+, HIV-)",
            "Outcome: cases ~ offset(log(population)) (total pop for both groups)",
            "Fixed effects: code_municip, state_year, state_month, hiv_group",
            "Fitting engine: bam(fREML) with paraPen"
        )
    )
)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(run_dirs$log_dir,
    paste0("hiv_interaction_run_", run_timestamp, ".txt"))
log_lines <- character()


# ==============================================================================
# 2. LOAD AND STACK PANEL DATA
# ==============================================================================

hiv_data_file <- file.path(
    DATA_PROCESSED, "panel_regression_data",
    sprintf("brazil_tb_pm25_%s_collapsed_hiv_stratified_analysis_data.rds", PM25_SOURCE)
)
if (!file.exists(hiv_data_file)) {
    prep_script <- here::here(
        "02_data_processing", "create_panel_data",
        "05_prepare_hiv_stratified_panel_data.R"
    )
    if (!file.exists(prep_script)) {
        stop("HIV-stratified panel not found and prep script missing: ",
             prep_script)
    }
    cat(sprintf(
        "HIV-stratified panel not found for PM25_SOURCE=%s.\nRunning %s in a subprocess...\n",
        PM25_SOURCE, basename(prep_script)
    ))
    # Subprocess inherits PM25_SOURCE from this session's Sys.setenv() above.
    # Start it from code/ so here::here() inside the prep script finds code.Rproj.
    old_wd <- getwd()
    setwd(here::here())
    rc <- tryCatch(
        system2(
            file.path(R.home("bin"), "Rscript"),
            args = shQuote(prep_script)
        ),
        finally = setwd(old_wd)
    )
    if (!identical(as.integer(rc), 0L) || !file.exists(hiv_data_file)) {
        stop("Failed to generate HIV-stratified panel for PM25_SOURCE=",
             PM25_SOURCE, ". Run prep script manually: ", prep_script)
    }
    cat(sprintf("Created %s\n", basename(hiv_data_file)))
}

log_msg("Loading HIV-stratified panel data...")
panel_wide <- readRDS(hiv_data_file)

# Apply study period
eff_start <- if (!is.null(STUDY_START)) STUDY_START else START_DATE
eff_end   <- if (!is.null(STUDY_END))   STUDY_END   else END_DATE
panel_wide <- panel_wide %>%
    filter(date_month >= eff_start & date_month <= eff_end)
log_msg(sprintf("Study period: %s to %s", as.character(eff_start), as.character(eff_end)))

# Apply sample restrictions
if (CLEAN_MODE == "full") {
    log_msg("Applying clean_panel_data() — full restrictions.")
    cleaned_result <- clean_panel_data(
        data = panel_wide,
        min_population = 1000,
        max_zero_frac = 1.0,
        min_pm25_coverage = 0.5,
        max_lag = 24,
        require_full_panel = TRUE,
        analysis_start_year = 2003
    )
    panel_wide <- cleaned_result$data
} else {
    log_msg("CLEAN_MODE = 'none': dropping first MAX_LAG months per muni + NA lat/lon only.")
    n_before <- nrow(panel_wide)
    panel_wide <- panel_wide %>%
        group_by(code_municip) %>%
        arrange(date_month, .by_group = TRUE) %>%
        slice(-(1:MAX_LAG)) %>%
        ungroup() %>%
        filter(!is.na(lat), !is.na(lon))
    log_msg(sprintf("  %d -> %d rows", n_before, nrow(panel_wide)))
}

append_run_readme_section(run_dirs$run_dir, "Data extent (observed)",
    summarize_data_extent(panel_wide))

# Stack into long format: each (muni, month) → 2 rows (HIV+, HIV-)
log_msg("Stacking panel into long format (2 rows per muni-month)...")
analysis_df <- bind_rows(
    panel_wide %>%
        mutate(hiv_group = "hiv_positive",
               cases     = cases_hiv_positive),
    panel_wide %>%
        mutate(hiv_group = "hiv_negative",
               cases     = cases_hiv_negative)
) %>%
    mutate(hiv_group = factor(hiv_group, levels = GROUP_LEVELS))

log_msg(sprintf("Stacked panel: %s rows (%d munis x %.0f months x 2 groups)",
    format(nrow(analysis_df), big.mark = ","),
    n_distinct(analysis_df$code_municip),
    nrow(analysis_df) / n_distinct(analysis_df$code_municip) / 2))

# Report per-group case counts
for (grp in GROUP_LEVELS) {
    n_cases <- sum(analysis_df$cases[analysis_df$hiv_group == grp], na.rm = TRUE)
    n_zeros <- sum(analysis_df$cases[analysis_df$hiv_group == grp] == 0, na.rm = TRUE)
    n_total <- sum(analysis_df$hiv_group == grp)
    log_msg(sprintf("  %s: %s cases, %.1f%% zero-months",
        GROUP_LABELS[grp], format(n_cases, big.mark = ","),
        100 * n_zeros / n_total))
}

analysis_df <- prepare_bam_factors(analysis_df)

# Optional pandemic-phase factor covariate (controlled by INCLUDE_PANDEMIC_PHASE)
if (INCLUDE_PANDEMIC_PHASE) {
    analysis_df <- add_pandemic_phase(analysis_df)
}
pop_wts <- if (USE_POP_WEIGHTS) analysis_df$population / mean(analysis_df$population) else NULL

rm(panel_wide)
gc()


# ==============================================================================
# 3. DERIVED CONFIGURATION
# ==============================================================================

EXCEED_LAG_VARS <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo")
TEMP_LAG_VARS   <- paste0("avg_temp_mean_lag", 1:MAX_LAG, "mo")
PRECIP_LAG_VARS <- paste0("avg_precip_mean_lag", 1:MAX_LAG, "mo")

stopifnot(all(EXCEED_LAG_VARS %in% names(analysis_df)))
stopifnot(all(TEMP_LAG_VARS %in% names(analysis_df)))
stopifnot(all(PRECIP_LAG_VARS %in% names(analysis_df)))


# ==============================================================================
# 4. CREATE INTERACTION LAG BLOCKS
# ==============================================================================

log_msg("\n--- Building interaction lag blocks ---")

# ---- Subset lag variables ----
lag_vars_pm <- EXCEED_LAG_VARS
if (!is.null(LAG_RANGE)) {
    idx <- seq_along(lag_vars_pm)
    lag_vars_pm <- lag_vars_pm[idx >= LAG_RANGE[1] & idx <= LAG_RANGE[2]]
}
n_lags <- length(lag_vars_pm)
lags <- if (!is.null(LAG_RANGE)) seq(LAG_RANGE[1], LAG_RANGE[2]) else seq_len(n_lags)

# ---- Build PM2.5 basis ----
if (USE_PENALIZED) {
    log_msg(sprintf("  Basis mode: PENALIZED P-spline (k=%d)", LAG_K))
    sc_pm <- smoothCon(
        s(lags, bs = "ps", k = LAG_K),
        data = data.frame(lags = lags),
        absorb.cons = FALSE
    )
    B_pm <- sc_pm[[1]]$X
    S_pm <- sc_pm[[1]]$S[[1]]
} else {
    log_msg(sprintf("  Basis mode: UNPENALIZED ns (df=%d)", LAG_DF))
    B_pm <- splines::ns(lags, df = LAG_DF, Boundary.knots = range(lags))
    S_pm <- NULL
}

log_msg(sprintf("  PM2.5 basis: %d lags x %d basis functions", nrow(B_pm), ncol(B_pm)))

# ---- Project raw lag matrix ----
lag_mat_pm <- as.matrix(analysis_df[, lag_vars_pm, drop = FALSE])
Z_pm <- lag_mat_pm %*% B_pm

# ---- Create group-specific blocks ----
region_clean <- c("hiv_pos", "hiv_neg")
dl_pm_names  <- character()
paraPen_list <- list()

for (i in seq_along(GROUP_LEVELS)) {
    grp <- GROUP_LEVELS[i]
    grp_clean <- region_clean[i]
    indicator <- as.numeric(analysis_df$hiv_group == grp)

    pm_name <- paste0("dl_pm_", grp_clean)
    analysis_df[[pm_name]] <- I(Z_pm * indicator)
    dl_pm_names <- c(dl_pm_names, pm_name)
    if (USE_PENALIZED) paraPen_list[[pm_name]] <- list(as.matrix(S_pm))

    log_msg(sprintf("  Created %s (n_nonzero = %s)",
        pm_name, format(sum(indicator > 0), big.mark = ",")))
}

if (USE_PENALIZED) {
    log_msg(sprintf("  Total penalized blocks: %d", length(paraPen_list)))
}


# ==============================================================================
# 5. BUILD CLIMATE CROSS-BASES
# ==============================================================================

log_msg("\n--- Building climate cross-bases ---")

if (TEMP_PENALIZED) {
    cb_temp <- create_penalized_lag_block(
        data = analysis_df, lag_varnames = TEMP_LAG_VARS,
        k = TEMP_LAG_K, lag_range = LAG_RANGE,
        prefix = "temp_cb", verbose = TRUE
    )
} else {
    cb_temp <- create_spline_crossbasis(
        data = analysis_df, lag_varnames = TEMP_LAG_VARS,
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
analysis_df <- cb_precip$data

# When climate is penalized, the matrix-term name (e.g. "temp_cb") goes
# into the formula RHS and a penalty matrix joins paraPen_list; when
# unpenalized, the expanded cb_b1...cb_bk scalar columns go in directly.
if (TEMP_PENALIZED)   paraPen_list$temp_cb   <- list(as.matrix(cb_temp$penalty_S))
if (PRECIP_PENALIZED) paraPen_list$precip_cb <- list(as.matrix(cb_precip$penalty_S))


# ==============================================================================
# 6. FIT INTERACTION MODEL
# ==============================================================================

log_msg("\n============================================================")
log_msg(sprintf("FITTING INTERACTION MODEL: PM2.5 x HIV status (%s)",
    if (USE_PENALIZED) "penalized" else "unpenalized"
))
log_msg("============================================================")

fe_terms <- c("code_municip", "state_year", "state_month")
climate_covars <- c(
    if (TEMP_PENALIZED)   "temp_cb"   else cb_temp$cb_names,
    if (PRECIP_PENALIZED) "precip_cb" else cb_precip$cb_names,
    ADDITIONAL_COVARS
)

rhs_parts <- c(
    paste0("0 + ", paste(dl_pm_names, collapse = " + ")),
    "hiv_group",
    climate_covars,
    fe_terms
)
rhs <- paste(rhs_parts, collapse = " + ")
fml <- as.formula(sprintf("cases ~ %s + offset(log(population))", rhs))

log_msg("\nFitting bam() model...")
t0 <- Sys.time()
bam_args <- list(
    formula = fml,
    data = analysis_df,
    family = poisson(link = "log"),
    method = "fREML",
    discrete = TRUE,
    nthreads = NTHREADS,
    drop.unused.levels = TRUE,
    control = gam.control(trace = TRUE)
)
# Attach paraPen whenever there's at least one penalty matrix — supports
# climate-only penalization when USE_PENALIZED=FALSE.
if (length(paraPen_list) > 0) bam_args$paraPen <- paraPen_list
if (!is.null(pop_wts)) bam_args$weights <- pop_wts
model <- do.call(bam, bam_args)
elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
attr(model, "elapsed_min") <- elapsed

log_msg(sprintf("Model fitted in %.1f minutes", elapsed))
log_msg(sprintf("  AIC: %.1f | Deviance explained: %.1f%%",
    AIC(model), summary(model)$dev.expl * 100))


# ==============================================================================
# 7. CONLEY SPATIAL HAC
# ==============================================================================

conley_vcovs   <- list()
V_conley_joint <- NULL
if (!is.null(CONLEY_CUTOFF)) {
    # Single JOINT Conley sandwich over BOTH interaction blocks. The joint
    # (2k x 2k) matrix carries the cross-block (between-HIV-group) covariance
    # that the omnibus interaction test needs (section 10) and that a per-block
    # loop would discard. Per-group lag-response CIs (section 8) are taken from
    # its diagonal sub-blocks, so one kernel build is the single source of truth
    # for every Conley SE in this run.
    log_msg("\n--- Computing joint Conley spatial HAC vcov over interaction blocks ---")
    V_conley_joint <- vcov_conley_bam(
        model = model, data = analysis_df,
        cutoff = CONLEY_CUTOFF, dl_prefix = dl_pm_names,
        lat = "lat", lon = "lon", verbose = TRUE
    )
    for (block_name in dl_pm_names) {
        bn <- grep(paste0("^", block_name), rownames(V_conley_joint), value = TRUE)
        conley_vcovs[[block_name]] <- V_conley_joint[bn, bn, drop = FALSE]
    }
}


# ==============================================================================
# 8. EXTRACT LAG-RESPONSE CURVES PER GROUP
# ==============================================================================

log_msg("\n--- Extracting lag-response curves ---")

all_lag_curves <- list()
cumulative_summary <- data.frame()

for (i in seq_along(GROUP_LEVELS)) {
    grp <- GROUP_LEVELS[i]
    grp_clean <- region_clean[i]
    label <- GROUP_LABELS[grp]
    pm_prefix <- paste0("dl_pm_", grp_clean)

    lag_curve <- extract_lag_response_bam(
        model         = model,
        lag_basis     = B_pm,
        dl_prefix     = pm_prefix,
        lag_positions = lags,
        scale_per     = SCALE_PER,
        vcov_override = conley_vcovs[[pm_prefix]]
    )
    cum <- attr(lag_curve, "cumulative")
    log_msg(sprintf(
        "  %s -- PM2.5 cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
        label, SCALE_PER, THRESHOLD,
        cum$pct_change, cum$pct_change_lower, cum$pct_change_upper
    ))

    all_lag_curves[[grp]] <- lag_curve %>% mutate(group = label)

    n_grp <- sum(analysis_df$hiv_group == grp, na.rm = TRUE)
    edf_pm <- sum(model$edf[grepl(pm_prefix, names(coef(model)))])

    cumulative_summary <- bind_rows(cumulative_summary, data.frame(
        group = label,
        pct_change = cum$pct_change,
        pct_change_lower = cum$pct_change_lower,
        pct_change_upper = cum$pct_change_upper,
        rr = cum$rr, rr_lower = cum$rr_lower, rr_upper = cum$rr_upper,
        beta_cum = cum$beta, se_cum = cum$se,
        n_obs = n_grp, edf = edf_pm, basis_dim = ncol(B_pm),
        stringsAsFactors = FALSE
    ))

    # Save + plot per-group
    saveRDS(lag_curve, file.path(run_dirs$results_dir,
        paste0("lag_response_pm25_", grp_clean, ".rds")))

    p <- plot_lag_response_bam(
        lag_curve,
        y_scale = "pct_change",
        color = GROUP_COLORS[label],
        ylab = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER),
        title = bquote(
            "Lag-Response:" ~ PM[2.5] ~ ">" ~ .(THRESHOLD) ~
                "exceedance" %->% "TB --" ~ .(label)
        )
    )
    ggsave(file.path(run_dirs$plots_dir, paste0("lag_response_pm25_", grp_clean, ".pdf")),
        p, width = 8, height = 5, dpi = 300)
}


# ==============================================================================
# 9. SAVE MODEL AND RESULTS
# ==============================================================================

saveRDS(slim_bam_model(model), file.path(run_dirs$models_dir, "interaction_model.rds"))
saveRDS(cumulative_summary, file.path(run_dirs$results_dir, "cumulative_effects.rds"))
saveRDS(list(
    B_pm = B_pm, lags = lags, region_clean = region_clean,
    GROUP_LEVELS = GROUP_LEVELS, GROUP_LABELS = GROUP_LABELS,
    GROUP_COLORS = GROUP_COLORS,
    SCALE_PER = SCALE_PER, THRESHOLD = THRESHOLD,
    USE_PENALIZED = USE_PENALIZED, LAG_DF = LAG_DF, LAG_K = LAG_K,
    MIN_LAG = MIN_LAG, MAX_LAG = MAX_LAG
), file.path(run_dirs$results_dir, "fit_metadata.rds"))

log_msg("\n--- Cumulative effects summary ---")
print(cumulative_summary)


# ==============================================================================
# 10. OMNIBUS INTERACTION TEST (Wald chi-squared)
# ==============================================================================

log_msg("\n--- Omnibus interaction test: PM2.5 effect heterogeneity by HIV status ---")

w_pm <- colSums(B_pm)
all_coefs <- names(coef(model))

# Get cumulative log-RR per group
region_cum_log <- numeric(length(GROUP_LEVELS))
region_idx <- list()
for (i in seq_along(GROUP_LEVELS)) {
    pm_prefix_i <- paste0("dl_pm_", region_clean[i])
    idx_i <- which(grepl(pm_prefix_i, all_coefs))
    region_idx[[i]] <- idx_i
    gamma_i <- coef(model)[idx_i]
    region_cum_log[i] <- sum(w_pm * gamma_i)
}

# Wald test: H0 = cumulative effect is equal across groups (1 contrast for 2 groups)
ref <- 1
n_contrasts <- length(GROUP_LEVELS) - 1
# Use the joint Conley HAC vcov on the dl_pm blocks when available, so the
# heterogeneity test rests on the same spatial-HAC SEs as the per-group
# lag-response CIs; fall back to the Bayesian posterior otherwise. L_mat is zero
# outside the dl_pm columns, so swapping in only that sub-block is exact.
V_full <- vcov(model)
vcov_label <- "Bayesian posterior"
if (!is.null(V_conley_joint)) {
    jn <- rownames(V_conley_joint)
    V_full[jn, jn] <- V_conley_joint
    vcov_label <- sprintf("Conley HAC (cutoff = %d km)", CONLEY_CUTOFF)
}
L_mat <- matrix(0, nrow = n_contrasts, ncol = length(coef(model)))
contrast_diffs <- numeric(n_contrasts)

for (j in seq_len(n_contrasts)) {
    comp <- j + 1
    L_mat[j, region_idx[[comp]]] <- w_pm
    L_mat[j, region_idx[[ref]]]  <- -w_pm
    contrast_diffs[j] <- region_cum_log[comp] - region_cum_log[ref]
}

V_contrast <- L_mat %*% V_full %*% t(L_mat)
chi2_stat <- as.numeric(t(contrast_diffs) %*% solve(V_contrast) %*% contrast_diffs)
p_val_omnibus <- pchisq(chi2_stat, df = n_contrasts, lower.tail = FALSE)

log_msg(sprintf("  Omnibus Wald chi2(%d) = %.3f | p = %.4f | vcov: %s",
    n_contrasts, chi2_stat, p_val_omnibus, vcov_label))
if (p_val_omnibus < 0.05) {
    log_msg("  => Significant heterogeneity in PM2.5 effect by HIV status")
} else {
    log_msg("  => No significant heterogeneity at alpha = 0.05")
}

interaction_test <- data.frame(
    test = "omnibus_chi2",
    reference_group = GROUP_LABELS[GROUP_LEVELS[ref]],
    df = n_contrasts,
    chi2_stat = chi2_stat,
    p_value = p_val_omnibus,
    vcov = vcov_label,
    stringsAsFactors = FALSE
)
saveRDS(interaction_test, file.path(run_dirs$results_dir, "interaction_test_pm25.rds"))


# ==============================================================================
# 11. COMPARISON PLOTS
# ==============================================================================

log_msg("\nGenerating comparison plots...")

overlay_df <- bind_rows(all_lag_curves) %>%
    mutate(group = factor(group, levels = unname(GROUP_LABELS)))

# --- Faceted ---
p_facet <- ggplot(overlay_df, aes(x = lag)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper, fill = group),
        alpha = 0.15) +
    geom_line(aes(y = pct_change, color = group), linewidth = 0.8) +
    geom_point(aes(y = pct_change, color = group), size = 1.2) +
    scale_color_manual(values = GROUP_COLORS) +
    scale_fill_manual(values = GROUP_COLORS) +
    scale_x_continuous(breaks = seq(MIN_LAG, MAX_LAG, by = 3)) +
    facet_wrap(~group, ncol = 1, scales = "free_y") +
    labs(
        x = "Lag (months)",
        y = sprintf("%% change in TB notification rates\nper %d additional high-exposure days", SCALE_PER),
        title = sprintf("PM2.5 > %d: By HIV Status", THRESHOLD),
        subtitle = sprintf("%s | p(heterogeneity)=%.3f", basis_label, p_val_omnibus)
    ) +
    theme_project(base_size = 10) +
    theme(
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 11),
        legend.position = "none",
        strip.text = element_text(face = "bold", size = 9)
    )
ggsave(file.path(run_dirs$plots_dir, "comparison_faceted_pm25.pdf"),
    p_facet, width = 7, height = 5, dpi = 300)

# --- Forest plot (geometric-mean average effect) ---
# The per-month average is the geometric mean of the cumulative effect, so on the
# log scale it is beta_cum / n_lags with SE se_cum / n_lags. Both CI levels are
# built from that single log-scale estimate so the 80% band nests inside the 95%.
n_lags_model <- length(lags)
z95 <- qnorm(0.975)
z80 <- qnorm(0.90)
forest_df <- cumulative_summary %>%
    mutate(
        avg_log = beta_cum / n_lags_model,
        avg_se  = se_cum / n_lags_model,
        avg_pct      = (exp(avg_log) - 1) * 100,
        avg_pct_lo95 = (exp(avg_log - z95 * avg_se) - 1) * 100,
        avg_pct_hi95 = (exp(avg_log + z95 * avg_se) - 1) * 100,
        avg_pct_lo80 = (exp(avg_log - z80 * avg_se) - 1) * 100,
        avg_pct_hi80 = (exp(avg_log + z80 * avg_se) - 1) * 100,
        group = factor(group, levels = rev(unname(GROUP_LABELS)))
    )

p_forest <- ggplot(forest_df, aes(y = group, color = group)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    geom_linerange(aes(xmin = avg_pct_lo95, xmax = avg_pct_hi95), linewidth = 0.7) +
    geom_linerange(aes(xmin = avg_pct_lo80, xmax = avg_pct_hi80), linewidth = 1.8) +
    geom_point(aes(x = avg_pct), size = 2.6, shape = 21, fill = "white") +
    scale_color_manual(values = GROUP_COLORS, guide = "none") +
    labs(
        x = sprintf("Avg monthly %% change in TB notification rates\n(geometric mean, per %d additional high-exposure days)", SCALE_PER),
        y = NULL,
        title = sprintf("Average Monthly PM2.5 Effect by HIV Status: >%d", THRESHOLD),
        subtitle = sprintf("%s | 80%% (thick) & 95%% (thin) CI | p(heterogeneity)=%.3f",
            basis_label, p_val_omnibus)
    ) +
    theme_project(base_size = 12) +
    theme(
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold")
    )
ggsave(file.path(run_dirs$plots_dir, "avg_effect_forest.pdf"),
    p_forest, width = 8, height = 4, dpi = 300)

log_msg("All comparison plots saved")


# ==============================================================================
# 12. WRITE LOG
# ==============================================================================

log_msg(sprintf("\nRun completed: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
writeLines(log_lines, log_path)

cat("\n==============================================================\n")
cat("DONE. Run ID:", run_dirs$run_id, "\n")
cat("Outputs:", run_dirs$run_dir, "\n")
cat("==============================================================\n")
disarm_run_cleanup(.cleanup_state)
