# ==============================================================================
# Project: TB air pollution
# Title: Penalized DLNM — PM2.5 + NO2 Linear DLM
# Description:
#   Fits a Distributed Lag Nonlinear Model with penalized spline smoothing.
#   Uses cbPen() from dlnm to construct penalty matrices, supplied to gam()
#   via paraPen. Smoothness is selected data-adaptively by REML.
#
#   NOTE: We use gam() instead of bam() because mgcv's bam() (including
#   bam(discrete=TRUE)) fails with multi-penalty paraPen entries — the
#   internal Sl.setup() function cannot handle the multiple penalty matrices
#   that cbPen() returns when both argvar and arglag are penalized.
#   gam(REML) handles this correctly.
#
#   Each dimension of the PM2.5 crossbasis can independently be:
#     - Penalized P-spline (fun="ps"): data-adaptive smoothing via cbPen
#     - Fixed natural spline (fun="ns"): fixed degrees of freedom
#   Controlled by PM25_VAR_PENALIZED and PM25_LAG_PENALIZED.
#
#   When BOTH dimensions are penalized, cbPen() returns 2 penalty matrices,
#   which requires gam() (slower). When only one or neither is penalized,
#   bam() can be used (faster).
#
#   Stage A: PM2.5 DLNM + climate
#   Stage B: PM2.5 DLNM + NO2 penalized linear DLM + climate
#     (Stage B is fit only when INCLUDE_NO2 = TRUE; otherwise Stage A is the
#      primary model.)
#
# Author: Thi Mui Pham
# Created: 2026-04-02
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

# --- Model parameters ---
MAX_LAG <- 24
MIN_LAG <- 1

# PM2.5 monthly summary metric ------------------------------------------------
PM25_METRIC  <- "q90_pm25"   # <<< CHANGE HERE to switch metric

PM25_METRIC_LABELS <- c(
    avg_pm25 = "monthly mean",
    q90_pm25 = "monthly 90th percentile",
    q95_pm25 = "monthly 95th percentile",
    sd_pm25  = "monthly SD"
)
PM25_METRIC_LABEL <- PM25_METRIC_LABELS[PM25_METRIC]
if (is.na(PM25_METRIC_LABEL)) PM25_METRIC_LABEL <- PM25_METRIC   # fallback

# PM2.5 crossbasis configuration -----------------------------------------------
# Each dimension can independently be penalized (ps) or fixed (ns):
#   TRUE  -> P-spline (fun="ps"), penalty via cbPen, df = max basis dimension
#   FALSE -> natural spline (fun="ns"), fixed degrees of freedom
# When BOTH are penalized, cbPen returns 2 penalties -> requires gam() [slower].
# Otherwise bam() can be used [faster].
PM25_VAR_PENALIZED <- T
PM25_LAG_PENALIZED <- F
PM25_VAR_DF     <- 8   # exposure-response df (fixed ns) or max basis dim (penalized ps)
PM25_LAG_DF     <- 4   # lag-response df (fixed ns) or max basis dim (penalized ps)
SCALE_PER_PM25  <- 10

# NO2 penalized linear DLM configuration
# INCLUDE_NO2 = TRUE  -> fit Stage A (PM2.5) and Stage B (PM2.5 + NO2)
# INCLUDE_NO2 = FALSE -> fit Stage A only; Stage A becomes primary_model.rds
INCLUDE_NO2    <- F
NO2_LAG_MAXDF  <- 6   # max df for lag-response (arglag ps)
SCALE_PER_NO2  <- 6

# Prediction range for PM2.5 exposure-response plots
PM25_PRED_MAX <- 50   # Upper limit for PM2.5 prediction grid (µg/m³)

# Climate formulation (unpenalized cross-basis, unchanged)
TEMP_LAG_DF   <- 3
PRECIP_LAG_DF <- 3
SCALE_PER_TEMP   <- 5   # Display scale for temperature lag-response (per +5 C)
SCALE_PER_PRECIP <- 10  # Display scale for precipitation lag-response (per +10 mm)

# Standard Errors
CONLEY_CUTOFF <- 300  # Conley spatial SE cutoff in km (NULL = bam default)
# Posterior covariance for the cb block:
#   FALSE = mgcv default Vp (conditional on smoothing parameters)
#   TRUE  = Vc (Marra & Wood 2012 correction; adds smoothing-parameter
#           uncertainty). Used as Conley sandwich bread AND for the non-cb
#           block of the hybrid vcov passed to crosspred().
VCOV_UNCONDITIONAL <- FALSE  # FALSE since 2026-11-23: Vc is not a valid Conley bread (paneldlm 4ea78af)
LAG_RANGE <- c(MIN_LAG, MAX_LAG)

# --- Computation ---
NTHREADS <- 1

# --- Sample restrictions ---
# "full" : apply all clean_panel_data() filters.
# "none" : drop first MAX_LAG months per muni + NA lat/lon only.
CLEAN_MODE <- "full"

# --- Covariates ---
# INCLUDE_PANDEMIC_PHASE = TRUE adds a state x pandemic-phase interaction
# factor as a covariate (state-specific mean shifts for each of the 5 phases).
# This is the primary spec: state_year FEs cannot fully absorb pandemic-era
# shocks because pandemic phases cross calendar years.
INCLUDE_PANDEMIC_PHASE <- TRUE
ADDITIONAL_COVARS <- c(
    "prop_geneXpert",
    if (INCLUDE_PANDEMIC_PHASE) "state_pandemic_phase"
)

# --- Per-run identification ---
pm25_metric_short <- sub("_pm25$", "", PM25_METRIC)
.pen_label <- function(penalized, df) {
  if (penalized) sprintf("ps_K%d", df) else sprintf("ns_df%d", df)
}
pm25_var_label <- .pen_label(PM25_VAR_PENALIZED, PM25_VAR_DF)
pm25_lag_label <- .pen_label(PM25_LAG_PENALIZED, PM25_LAG_DF)
no2_suffix <- if (INCLUDE_NO2) sprintf("_no2_lagK%d", NO2_LAG_MAXDF) else "_no_no2"
RUN_SUFFIX <- sprintf("pm25_%s_var%s_lag%s%s_lag%d_%d",
                       pm25_metric_short, pm25_var_label, pm25_lag_label,
                       no2_suffix, MIN_LAG, MAX_LAG)
RUN_DESCRIPTION <- if (INCLUDE_NO2) {
  sprintf(
    "DLNM: PM2.5 %s (%s, argvar %s, arglag %s, cbPen), NO2 linear (arglag ps K=%d), lag months %d-%d",
    PM25_METRIC_LABEL, PM25_METRIC, pm25_var_label, pm25_lag_label,
    NO2_LAG_MAXDF, MIN_LAG, MAX_LAG
  )
} else {
  sprintf(
    "DLNM: PM2.5 %s (%s, argvar %s, arglag %s, cbPen), no NO2, lag months %d-%d",
    PM25_METRIC_LABEL, PM25_METRIC, pm25_var_label, pm25_lag_label,
    MIN_LAG, MAX_LAG
  )
}

# Determine fitting engine based on penalty structure
# Multi-penalty paraPen (both argvar + arglag penalized) requires gam();
# 0 or 1 penalty can use faster bam()
USE_GAM <- PM25_VAR_PENALIZED && PM25_LAG_PENALIZED
n_pm25_penalties <- PM25_VAR_PENALIZED + PM25_LAG_PENALIZED

cat("==============================================================\n")
cat(sprintf("PENALIZED DLNM: PM2.5%s\n",
            if (INCLUDE_NO2) " + NO2 Linear DLM" else " (no NO2)"))
cat("PM2.5 metric:", PM25_METRIC, "(", PM25_METRIC_LABEL, ")\n")
cat("PM2.5 argvar:", pm25_var_label,
    if (PM25_VAR_PENALIZED) "(penalized)" else "(fixed)", "\n")
cat("PM2.5 arglag:", pm25_lag_label,
    if (PM25_LAG_PENALIZED) "(penalized)" else "(fixed)", "\n")
cat("Include NO2:", INCLUDE_NO2, "\n")
cat("Fitting engine:", if (USE_GAM) "gam(REML)" else "bam(fREML)", "\n")
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY SETUP
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "spline_dlnm_pm25")
run_dirs <- create_run_output_dir(
  base_dir    = output_base,
  run_label   = "penalized_dlnm",
  suffix      = RUN_SUFFIX,
  pandemic_phase = INCLUDE_PANDEMIC_PHASE,
  description = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

write_run_readme(
  run_dir     = run_dirs$run_dir,
  script_name = "run_penalized_DLNM_pm25.R",
  description = RUN_DESCRIPTION,
  params = list(
    "PM25_SOURCE"        = PM25_SOURCE,
    "PM25_METRIC"        = PM25_METRIC,
    "PM25_METRIC_LABEL"  = PM25_METRIC_LABEL,
    "MIN_LAG"            = MIN_LAG,
    "MAX_LAG"            = MAX_LAG,
    "PM25_VAR_PENALIZED" = PM25_VAR_PENALIZED,
    "PM25_LAG_PENALIZED" = PM25_LAG_PENALIZED,
    "PM25_VAR_DF"        = PM25_VAR_DF,
    "PM25_LAG_DF"        = PM25_LAG_DF,
    "SCALE_PER_PM25"     = SCALE_PER_PM25,
    "INCLUDE_NO2"        = INCLUDE_NO2,
    "NO2_LAG_MAXDF"      = NO2_LAG_MAXDF,
    "SCALE_PER_NO2"      = SCALE_PER_NO2,
    "PM25_PRED_MAX"      = PM25_PRED_MAX,
    "TEMP_LAG_DF"        = TEMP_LAG_DF,
    "PRECIP_LAG_DF"      = PRECIP_LAG_DF,
    "CONLEY_CUTOFF"      = CONLEY_CUTOFF,
    "NTHREADS"           = NTHREADS,
    "USE_GAM"            = USE_GAM,
    "CLEAN_MODE"         = CLEAN_MODE,
    "ADDITIONAL_COVARS"  = ADDITIONAL_COVARS,
    "OUTCOME_VAR"        = OUTCOME_VAR,
    "START_DATE"         = as.character(START_DATE),
    "END_DATE"           = as.character(END_DATE)
  ),
  sections = list(
    "Model structure" = c(
      "Stage A: PM2.5 DLNM (penalized/fixed crossbasis) + climate",
      if (INCLUDE_NO2) "Stage B: PM2.5 DLNM + NO2 penalized linear DLM + climate"
                  else "NO2 disabled (INCLUDE_NO2 = FALSE) - Stage A is the primary model",
      sprintf("PM2.5 argvar: %s", pm25_var_label),
      sprintf("PM2.5 arglag: %s", pm25_lag_label),
      sprintf("Fitting engine: %s", if (USE_GAM) "gam(REML)" else "bam(fREML)"),
      "Fixed effects: code_municip, state_year, state_month",
      "Outcome: total_cases ~ offset(log(population)), Poisson log-link"
    )
  )
)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(
  run_dirs$log_dir,
  paste0("penalized_dlnm_run_", run_timestamp, ".txt")
)
log_lines <- character()



# ==============================================================================
# 2. LOAD AND PREPARE DATA
# ==============================================================================

log_msg("Loading analysis data...")

analysis_data <- readRDS(file.path(
  DATA_PROCESSED, "panel_regression_data",
  REGRESSION_DATA
)) %>%
  filter(date_month >= START_DATE & date_month <= END_DATE)

if (CLEAN_MODE == "full") {
    log_msg("Applying clean_panel_data() - full sample restrictions.")
    cleaned_result <- clean_panel_data(
        data = analysis_data,
        min_population = 1000,
        max_zero_frac = 1.0,
        min_pm25_coverage = 0.5,
        max_lag = MAX_LAG,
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

log_msg(sprintf("Data: %d rows x %d cols", nrow(analysis_df), ncol(analysis_df)))
log_msg(sprintf("Municipalities: %d", n_distinct(analysis_df$code_municip)))

# Ensure factor columns for fixed effects
analysis_df <- prepare_bam_factors(analysis_df)

# Optional pandemic-phase factor covariate (controlled by INCLUDE_PANDEMIC_PHASE)
if (INCLUDE_PANDEMIC_PHASE) {
    analysis_df <- add_pandemic_phase(analysis_df)
}

log_msg(sprintf(
  "FE levels — municipality: %d | state-year: %d | state-month: %d",
  nlevels(analysis_df$code_municip),
  nlevels(analysis_df$state_year),
  nlevels(analysis_df$state_month)
))


# ==============================================================================
# 3. DERIVED CONFIGURATION
# ==============================================================================

# PM2.5 and NO2: MIN_LAG:MAX_LAG because crossbasis() uses lag = c(MIN_LAG, MAX_LAG)
PM25_LAG_VARS   <- paste0(PM25_METRIC, "_mean_lag", MIN_LAG:MAX_LAG, "mo")
# Climate: full 1:MAX_LAG range — create_spline_crossbasis() subsets via lag_range internally
TEMP_LAG_VARS   <- paste0("avg_temp_mean_lag", 1:MAX_LAG, "mo")
PRECIP_LAG_VARS <- paste0("avg_precip_mean_lag", 1:MAX_LAG, "mo")

stopifnot(all(PM25_LAG_VARS %in% names(analysis_df)))
stopifnot(all(TEMP_LAG_VARS %in% names(analysis_df)))
stopifnot(all(PRECIP_LAG_VARS %in% names(analysis_df)))

if (INCLUDE_NO2) {
  NO2_LAG_VARS <- paste0("avg_no2_mean_lag", MIN_LAG:MAX_LAG, "mo")
  stopifnot(all(NO2_LAG_VARS %in% names(analysis_df)))
}

log_msg(sprintf(
  "Config: lag %d-%d, PM2.5 metric=%s (%s), argvar=%s, arglag=%s, NO2=%s%s",
  MIN_LAG, MAX_LAG, PM25_METRIC, PM25_METRIC_LABEL, pm25_var_label, pm25_lag_label,
  if (INCLUDE_NO2) "included" else "excluded",
  if (INCLUDE_NO2) sprintf(" (linear DLM, lag_K=%d)", NO2_LAG_MAXDF) else ""
))


# ==============================================================================
# 4. CONSTRUCT PENALIZED CROSS-BASES
# ==============================================================================

log_msg("\n============================================================")
log_msg("CONSTRUCTING PENALIZED CROSS-BASES")
log_msg("============================================================")

# --- PM2.5: DLNM crossbasis (each dimension independently penalized or fixed) ---
pm25_lag_mat <- as.matrix(analysis_df[, PM25_LAG_VARS])

# Exposure-response basis
if (PM25_VAR_PENALIZED) {
  pm25_argvar <- list(fun = "ps", df = PM25_VAR_DF)
  log_msg(sprintf("  PM2.5 argvar: P-spline (penalized, K=%d)", PM25_VAR_DF))
} else {
  pm25_argvar <- list(fun = "ns", df = PM25_VAR_DF)
  log_msg(sprintf("  PM2.5 argvar: natural spline (fixed, df=%d)", PM25_VAR_DF))
}

# Lag-response basis
if (PM25_LAG_PENALIZED) {
  pm25_arglag <- list(fun = "ps", df = PM25_LAG_DF)
  log_msg(sprintf("  PM2.5 arglag: P-spline (penalized, K=%d)", PM25_LAG_DF))
} else {
  pm25_arglag <- list(fun = "ns", df = PM25_LAG_DF)
  log_msg(sprintf("  PM2.5 arglag: natural spline (fixed, df=%d)", PM25_LAG_DF))
}

cb_pm25 <- crossbasis(
  pm25_lag_mat,
  lag    = c(MIN_LAG, MAX_LAG),
  argvar = pm25_argvar,
  arglag = pm25_arglag
)

# Construct penalty matrices via cbPen() (only if at least one dimension is penalized)
if (n_pm25_penalties > 0) {
  pen_pm25 <- cbPen(cb_pm25)
  log_msg(sprintf(
    "PM2.5 crossbasis: %d columns (var=%s x lag=%s), %d penalty matrices",
    ncol(cb_pm25), pm25_var_label, pm25_lag_label, length(pen_pm25)
  ))
} else {
  pen_pm25 <- NULL
  log_msg(sprintf(
    "PM2.5 crossbasis: %d columns (var=%s x lag=%s), no penalties (fully fixed)",
    ncol(cb_pm25), pm25_var_label, pm25_lag_label
  ))
}

# Centering value for PM2.5 predictions (median exposure)
PM25_CENVALUE <- median(pm25_lag_mat[, 1], na.rm = TRUE)
log_msg(sprintf("PM2.5 centering value (median): %.2f µg/m³", PM25_CENVALUE))

# --- NO2: penalized linear DLM crossbasis (linear exposure + penalized lag) ---
if (INCLUDE_NO2) {
  no2_lag_mat <- as.matrix(analysis_df[, NO2_LAG_VARS])

  cb_no2 <- crossbasis(
    no2_lag_mat,
    lag    = c(MIN_LAG, MAX_LAG),
    argvar = list(fun = "lin"),
    arglag = list(fun = "ps", df = NO2_LAG_MAXDF)
  )

  pen_no2 <- cbPen(cb_no2)

  log_msg(sprintf(
    "NO2 penalized linear DLM crossbasis: %d columns (lin x lag_K=%d), %d penalty matrices",
    ncol(cb_no2), NO2_LAG_MAXDF, length(pen_no2)
  ))
} else {
  log_msg("NO2 disabled (INCLUDE_NO2 = FALSE) — skipping NO2 crossbasis construction")
}

# --- Temperature: unpenalized cross-basis (unchanged) ---
cb_temp <- create_spline_crossbasis(
  data         = analysis_df,
  lag_varnames = TEMP_LAG_VARS,
  lag_df       = TEMP_LAG_DF,
  lag_range    = LAG_RANGE,
  prefix       = "temp_cb",
  verbose      = TRUE
)
analysis_df <- cb_temp$data

# --- Precipitation: unpenalized cross-basis (unchanged) ---
cb_precip <- create_spline_crossbasis(
  data         = analysis_df,
  lag_varnames = PRECIP_LAG_VARS,
  lag_df       = PRECIP_LAG_DF,
  lag_range    = LAG_RANGE,
  prefix       = "precip_cb",
  verbose      = TRUE
)
analysis_df <- cb_precip$data

# --- Add DLNM crossbasis matrices to data frame ---
analysis_df$cb_pm25 <- I(cb_pm25)
if (INCLUDE_NO2) {
  analysis_df$cb_no2 <- I(cb_no2)
}


# build_hybrid_vcov() lives in 01_functions/run_helpers.R


# ==============================================================================
# Helper: fit model via gam() or bam()
# ==============================================================================
# When cbPen() returns multiple penalty matrices (both argvar + arglag penalized),
# mgcv's bam() fails in Sl.setup(). gam(REML) handles this correctly.
# When 0 or 1 dimension is penalized, bam(fREML) can be used (faster).

fit_penalized_model <- function(formula, data, paraPen, use_gam = USE_GAM,
                                nthreads = NTHREADS) {
  # Drop NULL entries from paraPen list (unpenalized crossbases)
  paraPen <- Filter(Negate(is.null), paraPen)
  if (length(paraPen) == 0) paraPen <- NULL

  if (use_gam) {
    log_msg("  Fitting with gam(REML) [multi-penalty paraPen]...")
    model <- gam(
      formula = formula, data = data, family = poisson(link = "log"),
      method = "REML", paraPen = paraPen, drop.unused.levels = TRUE,
      control = gam.control(trace = FALSE, nthreads = nthreads)
    )
    attr(model, "fitting_method") <- "gam(REML)"
  } else {
    log_msg(sprintf("  Fitting with bam(fREML)%s...",
                    if (!is.null(paraPen)) " [single-penalty paraPen]" else " [no penalties]"))
    model <- bam(
      formula = formula, data = data, family = poisson(link = "log"),
      method = "fREML", paraPen = paraPen, nthreads = nthreads,
      drop.unused.levels = TRUE, control = gam.control(trace = FALSE)
    )
    attr(model, "fitting_method") <- "bam(fREML)"
  }

  log_msg(sprintf("  Fitted via: %s", attr(model, "fitting_method")))
  model
}


# ==============================================================================
# 5. STAGE A: PM2.5 PENALIZED DLNM ONLY (no NO2)
# ==============================================================================

log_msg("\n============================================================")
log_msg("STAGE A: PM2.5 Penalized DLNM + Climate (no NO2)")
log_msg("============================================================")

# Build formula
climate_terms <- c(cb_temp$cb_names, cb_precip$cb_names)
cov_terms_A <- c(climate_terms, ADDITIONAL_COVARS)
fe_terms <- c("code_municip", "state_year", "state_month")

rhs_A <- paste(c("0 + cb_pm25", cov_terms_A, fe_terms), collapse = " + ")
fml_A <- as.formula(sprintf("%s ~ %s + offset(log(population))", OUTCOME_VAR, rhs_A))

log_msg("Fitting Stage A model (penalized)...")
log_msg(sprintf("  Formula RHS terms: cb_pm25 (%d cols, penalized) + %d climate + %d other + 3 FE",
                ncol(cb_pm25), length(climate_terms), length(ADDITIONAL_COVARS)))

t0_A <- Sys.time()
modelA <- fit_penalized_model(
  formula  = fml_A,
  data     = analysis_df,
  paraPen  = list(cb_pm25 = pen_pm25)
)
elapsed_A <- as.numeric(difftime(Sys.time(), t0_A, units = "mins"))
log_msg(sprintf("Stage A fitted in %.1f minutes", elapsed_A))

# Log effective degrees of freedom for penalized terms
edf_pm25_A <- sum(modelA$edf[grep("^cb_pm25", names(coef(modelA)))])
log_msg(sprintf("  PM2.5 effective df (sum of edf): %.1f / %d basis dim", edf_pm25_A, ncol(cb_pm25)))

# --- Conley SEs ---
if (!is.null(CONLEY_CUTOFF)) {
  log_msg(sprintf(
    "Computing Conley spatial HAC vcov for Stage A (bread = %s)...",
    if (VCOV_UNCONDITIONAL) "Vc, unconditional" else "Vp, conditional"
  ))
  conley_A <- vcov_conley_bam(
    model         = modelA,
    data          = analysis_df,
    cutoff        = CONLEY_CUTOFF,
    dl_prefix     = "cb_pm25",
    lat           = "lat",
    lon           = "lon",
    unconditional = VCOV_UNCONDITIONAL,
    verbose       = TRUE
  )
  attr(modelA, "conley_vcov") <- conley_A
  attr(modelA, "vcov_type") <- sprintf(
    "Conley spatial HAC (cutoff = %g km, bread = %s)",
    CONLEY_CUTOFF,
    if (VCOV_UNCONDITIONAL) "Vc" else "Vp"
  )

  # Build hybrid vcov for crosspred
  vcov_A <- build_hybrid_vcov(modelA, conley_A, "cb_pm25",
                              unconditional = VCOV_UNCONDITIONAL)
} else {
  attr(modelA, "vcov_type") <- sprintf(
    "%s (Bayesian posterior, %s)",
    attr(modelA, "fitting_method"),
    if (VCOV_UNCONDITIONAL) "Vc unconditional" else "Vp conditional"
  )
  vcov_A <- vcov(modelA, unconditional = VCOV_UNCONDITIONAL)
}

# --- Extract PM2.5 predictions ---
log_msg("Extracting PM2.5 penalized DLNM predictions (Stage A)...")

target_exposure <- PM25_CENVALUE + SCALE_PER_PM25
pm25_lower <- quantile(pm25_lag_mat[, 1], 0.01, na.rm = TRUE)
pm25_upper <- max(PM25_PRED_MAX, quantile(pm25_lag_mat[, 1], 0.99, na.rm = TRUE))
pm25_at <- sort(unique(c(
  seq(pm25_lower, pm25_upper, length.out = 100),
  target_exposure
)))
log_msg(sprintf("PM2.5 prediction range: %.1f to %.1f µg/m³", min(pm25_at), max(pm25_at)))

cp_pm25_A <- crosspred_vcov(
  cb_pm25, modelA, cb_prefix = "cb_pm25",
  at    = pm25_at,
  cen   = PM25_CENVALUE,
  bylag = 1,
  cumul = TRUE,
  vcov  = vcov_A
)

# Cumulative effect at cenvalue + SCALE_PER
pred_values <- as.numeric(names(cp_pm25_A$allRRfit))
nearest_idx_A <- which.min(abs(pred_values - target_exposure))

cum_rr_A    <- unname(cp_pm25_A$allRRfit[nearest_idx_A])
cum_rr_lo_A <- unname(cp_pm25_A$allRRlow[nearest_idx_A])
cum_rr_hi_A <- unname(cp_pm25_A$allRRhigh[nearest_idx_A])
cum_pct_A    <- (cum_rr_A - 1) * 100
cum_pct_lo_A <- (cum_rr_lo_A - 1) * 100
cum_pct_hi_A <- (cum_rr_hi_A - 1) * 100

log_msg(sprintf(
  "Stage A cumulative RR (per %d µg/m³): %.4f [%.4f, %.4f]",
  SCALE_PER_PM25, cum_rr_A, cum_rr_lo_A, cum_rr_hi_A
))
log_msg(sprintf(
  "Stage A cumulative %% change: %.3f%% [%.3f%%, %.3f%%]",
  cum_pct_A, cum_pct_lo_A, cum_pct_hi_A
))

# Build lag-response data frame
lag_curve_A <- data.frame(
  lag              = MIN_LAG:MAX_LAG,
  rr               = unname(cp_pm25_A$matRRfit[nearest_idx_A, ]),
  rr_lower         = unname(cp_pm25_A$matRRlow[nearest_idx_A, ]),
  rr_upper         = unname(cp_pm25_A$matRRhigh[nearest_idx_A, ]),
  pct_change       = (unname(cp_pm25_A$matRRfit[nearest_idx_A, ]) - 1) * 100,
  pct_change_lower = (unname(cp_pm25_A$matRRlow[nearest_idx_A, ]) - 1) * 100,
  pct_change_upper = (unname(cp_pm25_A$matRRhigh[nearest_idx_A, ]) - 1) * 100
)

# Save Stage A
modelA_slim <- slim_bam_model(modelA)
saveRDS(modelA_slim, file.path(run_dirs$models_dir, "stageA_pm25_penalized_dlnm.rds"))
if (!INCLUDE_NO2) {
  # No Stage B will run — Stage A is the primary model.
  saveRDS(modelA_slim, file.path(run_dirs$models_dir, "primary_model.rds"))
}
rm(modelA_slim)
saveRDS(cp_pm25_A, file.path(run_dirs$results_dir, "crosspred_pm25_stageA.rds"))
saveRDS(lag_curve_A, file.path(run_dirs$results_dir, "lag_response_stageA.rds"))
attr(modelA, "elapsed_min") <- elapsed_A

# --- Climate (temperature + precipitation) lag-response ---
extract_and_plot_climate_lag_response(
  model            = modelA,
  cb_temp          = cb_temp,
  cb_precip        = cb_precip,
  scale_per_temp   = SCALE_PER_TEMP,
  scale_per_precip = SCALE_PER_PRECIP,
  stage_label      = "A",
  title_suffix     = " - DLNM",
  results_dir      = run_dirs$results_dir,
  plots_dir        = run_dirs$plots_dir,
  file_suffix      = "stageA"
)


# ==============================================================================
# 6. STAGE B: PM2.5 PENALIZED DLNM + NO2 PENALIZED LINEAR DLM
# (only fit when INCLUDE_NO2 = TRUE)
# ==============================================================================

if (INCLUDE_NO2) {

log_msg("\n============================================================")
log_msg("STAGE B: PM2.5 Penalized DLNM + NO2 Penalized Linear DLM + Climate")
log_msg("============================================================")

# Build formula (add cb_no2)
rhs_B <- paste(c("0 + cb_pm25 + cb_no2", cov_terms_A, fe_terms), collapse = " + ")
fml_B <- as.formula(sprintf("%s ~ %s + offset(log(population))", OUTCOME_VAR, rhs_B))

log_msg("Fitting Stage B model (penalized)...")
log_msg(sprintf("  Formula RHS terms: cb_pm25 (%d cols) + cb_no2 (%d cols) + %d climate + %d other + 3 FE",
                ncol(cb_pm25), ncol(cb_no2), length(climate_terms), length(ADDITIONAL_COVARS)))

t0_B <- Sys.time()
modelB <- fit_penalized_model(
  formula  = fml_B,
  data     = analysis_df,
  paraPen  = list(cb_pm25 = pen_pm25, cb_no2 = pen_no2)
)
elapsed_B <- as.numeric(difftime(Sys.time(), t0_B, units = "mins"))
log_msg(sprintf("Stage B fitted in %.1f minutes", elapsed_B))

# Log effective degrees of freedom
edf_pm25_B <- sum(modelB$edf[grep("^cb_pm25", names(coef(modelB)))])
edf_no2_B  <- sum(modelB$edf[grep("^cb_no2",  names(coef(modelB)))])
log_msg(sprintf("  PM2.5 effective df: %.1f / %d basis dim", edf_pm25_B, ncol(cb_pm25)))
log_msg(sprintf("  NO2 effective df: %.1f / %d basis dim", edf_no2_B, ncol(cb_no2)))

# --- Conley SEs ---
if (!is.null(CONLEY_CUTOFF)) {
  log_msg(sprintf(
    "Computing Conley spatial HAC vcov for Stage B (bread = %s)...",
    if (VCOV_UNCONDITIONAL) "Vc, unconditional" else "Vp, conditional"
  ))
  conley_B <- vcov_conley_bam(
    model         = modelB,
    data          = analysis_df,
    cutoff        = CONLEY_CUTOFF,
    dl_prefix     = c("cb_pm25", "cb_no2"),
    lat           = "lat",
    lon           = "lon",
    unconditional = VCOV_UNCONDITIONAL,
    verbose       = TRUE
  )
  attr(modelB, "conley_vcov") <- conley_B
  attr(modelB, "vcov_type") <- sprintf(
    "Conley spatial HAC (cutoff = %g km, bread = %s)",
    CONLEY_CUTOFF,
    if (VCOV_UNCONDITIONAL) "Vc" else "Vp"
  )

  vcov_B <- build_hybrid_vcov(modelB, conley_B, "cb_pm25",
                              unconditional = VCOV_UNCONDITIONAL)
  vcov_B_no2 <- build_hybrid_vcov(modelB, conley_B, "cb_no2",
                                  unconditional = VCOV_UNCONDITIONAL)
} else {
  attr(modelB, "vcov_type") <- sprintf(
    "%s (Bayesian posterior, %s)",
    attr(modelB, "fitting_method"),
    if (VCOV_UNCONDITIONAL) "Vc unconditional" else "Vp conditional"
  )
  vcov_B <- vcov(modelB, unconditional = VCOV_UNCONDITIONAL)
  vcov_B_no2 <- vcov(modelB, unconditional = VCOV_UNCONDITIONAL)
}

# --- Extract PM2.5 predictions (Stage B) ---
log_msg("Extracting PM2.5 penalized DLNM predictions (Stage B)...")

cp_pm25_B <- crosspred_vcov(
  cb_pm25, modelB, cb_prefix = "cb_pm25",
  at    = pm25_at,
  cen   = PM25_CENVALUE,
  bylag = 1,
  cumul = TRUE,
  vcov  = vcov_B
)

pred_values_B <- as.numeric(names(cp_pm25_B$allRRfit))
nearest_idx_B <- which.min(abs(pred_values_B - target_exposure))

cum_rr_B    <- unname(cp_pm25_B$allRRfit[nearest_idx_B])
cum_rr_lo_B <- unname(cp_pm25_B$allRRlow[nearest_idx_B])
cum_rr_hi_B <- unname(cp_pm25_B$allRRhigh[nearest_idx_B])
cum_pct_B    <- (cum_rr_B - 1) * 100
cum_pct_lo_B <- (cum_rr_lo_B - 1) * 100
cum_pct_hi_B <- (cum_rr_hi_B - 1) * 100

log_msg(sprintf(
  "Stage B PM2.5 cumulative RR (per %d µg/m³): %.4f [%.4f, %.4f]",
  SCALE_PER_PM25, cum_rr_B, cum_rr_lo_B, cum_rr_hi_B
))
log_msg(sprintf(
  "Stage B PM2.5 cumulative %% change: %.3f%% [%.3f%%, %.3f%%]",
  cum_pct_B, cum_pct_lo_B, cum_pct_hi_B
))

lag_curve_B <- data.frame(
  lag              = MIN_LAG:MAX_LAG,
  rr               = unname(cp_pm25_B$matRRfit[nearest_idx_B, ]),
  rr_lower         = unname(cp_pm25_B$matRRlow[nearest_idx_B, ]),
  rr_upper         = unname(cp_pm25_B$matRRhigh[nearest_idx_B, ]),
  pct_change       = (unname(cp_pm25_B$matRRfit[nearest_idx_B, ]) - 1) * 100,
  pct_change_lower = (unname(cp_pm25_B$matRRlow[nearest_idx_B, ]) - 1) * 100,
  pct_change_upper = (unname(cp_pm25_B$matRRhigh[nearest_idx_B, ]) - 1) * 100
)

# --- Extract NO2 predictions (Stage B) ---
log_msg("Extracting NO2 penalized linear DLM predictions (Stage B)...")

cp_no2_B <- crosspred_vcov(
  cb_no2, modelB, cb_prefix = "cb_no2",
  at    = SCALE_PER_NO2,
  cen   = 0,
  bylag = 1,
  cumul = TRUE,
  vcov  = vcov_B_no2
)

cum_rr_no2    <- unname(cp_no2_B$allRRfit[1])
cum_rr_lo_no2 <- unname(cp_no2_B$allRRlow[1])
cum_rr_hi_no2 <- unname(cp_no2_B$allRRhigh[1])
cum_pct_no2    <- (cum_rr_no2 - 1) * 100
cum_pct_lo_no2 <- (cum_rr_lo_no2 - 1) * 100
cum_pct_hi_no2 <- (cum_rr_hi_no2 - 1) * 100

log_msg(sprintf(
  "Stage B NO2 cumulative RR (per %d ppb): %.4f [%.4f, %.4f]",
  SCALE_PER_NO2, cum_rr_no2, cum_rr_lo_no2, cum_rr_hi_no2
))
log_msg(sprintf(
  "Stage B NO2 cumulative %% change: %.3f%% [%.3f%%, %.3f%%]",
  cum_pct_no2, cum_pct_lo_no2, cum_pct_hi_no2
))

lag_curve_no2 <- data.frame(
  lag              = MIN_LAG:MAX_LAG,
  rr               = unname(cp_no2_B$matRRfit[1, ]),
  rr_lower         = unname(cp_no2_B$matRRlow[1, ]),
  rr_upper         = unname(cp_no2_B$matRRhigh[1, ]),
  pct_change       = (unname(cp_no2_B$matRRfit[1, ]) - 1) * 100,
  pct_change_lower = (unname(cp_no2_B$matRRlow[1, ]) - 1) * 100,
  pct_change_upper = (unname(cp_no2_B$matRRhigh[1, ]) - 1) * 100
)

# Save Stage B
modelB_slim <- slim_bam_model(modelB)
saveRDS(modelB_slim, file.path(run_dirs$models_dir, "stageB_pm25_penalized_dlnm_no2.rds"))
saveRDS(modelB_slim, file.path(run_dirs$models_dir, "primary_model.rds"))
rm(modelB_slim)
saveRDS(cp_pm25_B, file.path(run_dirs$results_dir, "crosspred_pm25_stageB.rds"))
saveRDS(cp_no2_B, file.path(run_dirs$results_dir, "crosspred_no2_stageB.rds"))
saveRDS(lag_curve_B, file.path(run_dirs$results_dir, "lag_response_stageB.rds"))
attr(modelB, "elapsed_min") <- elapsed_B

# --- Climate (temperature + precipitation) lag-response ---
extract_and_plot_climate_lag_response(
  model            = modelB,
  cb_temp          = cb_temp,
  cb_precip        = cb_precip,
  scale_per_temp   = SCALE_PER_TEMP,
  scale_per_precip = SCALE_PER_PRECIP,
  stage_label      = "B",
  title_suffix     = " - DLNM, adjusted for NO2",
  results_dir      = run_dirs$results_dir,
  plots_dir        = run_dirs$plots_dir,
  file_suffix      = "stageB"
)

}  # end if (INCLUDE_NO2) — Stage B


# ==============================================================================
# 7. SAVE CUMULATIVE EFFECTS SUMMARY
# ==============================================================================

cumulative_rows <- list(
  data.frame(
    stage = "A", pollutant = "PM2.5",
    pct_change = cum_pct_A, pct_change_lower = cum_pct_lo_A, pct_change_upper = cum_pct_hi_A,
    rr = cum_rr_A, rr_lower = cum_rr_lo_A, rr_upper = cum_rr_hi_A,
    edf = edf_pm25_A, basis_dim = ncol(cb_pm25)
  )
)
if (INCLUDE_NO2) {
  cumulative_rows <- c(cumulative_rows, list(
    data.frame(
      stage = "B", pollutant = "PM2.5",
      pct_change = cum_pct_B, pct_change_lower = cum_pct_lo_B, pct_change_upper = cum_pct_hi_B,
      rr = cum_rr_B, rr_lower = cum_rr_lo_B, rr_upper = cum_rr_hi_B,
      edf = edf_pm25_B, basis_dim = ncol(cb_pm25)
    ),
    data.frame(
      stage = "B", pollutant = "NO2",
      pct_change = cum_pct_no2, pct_change_lower = cum_pct_lo_no2, pct_change_upper = cum_pct_hi_no2,
      rr = cum_rr_no2, rr_lower = cum_rr_lo_no2, rr_upper = cum_rr_hi_no2,
      edf = edf_no2_B, basis_dim = ncol(cb_no2)
    )
  ))
}
cumulative_summary <- bind_rows(cumulative_rows)

saveRDS(cumulative_summary, file.path(run_dirs$results_dir, "cumulative_effects.rds"))


# ==============================================================================
# 8. MODEL DIAGNOSTICS
# ==============================================================================

log_msg("\n--- Model diagnostics ---")

log_msg("Stage A summary:")
print(summary(modelA))

log_msg(sprintf(
  "\nStage A — AIC: %.1f | Deviance explained: %.1f%%",
  AIC(modelA), summary(modelA)$dev.expl * 100
))

log_msg("\nLag-specific effects — Stage A (PM2.5):")
lag_curve_A %>%
  mutate(sig = ifelse(pct_change_lower > 0 | pct_change_upper < 0, "*", " ")) %>%
  select(lag, pct_change, pct_change_lower, pct_change_upper, rr, sig) %>%
  print(digits = 4)

if (INCLUDE_NO2) {
  log_msg("\nStage B summary:")
  print(summary(modelB))

  log_msg(sprintf(
    "\nStage B — AIC: %.1f | Deviance explained: %.1f%%",
    AIC(modelB), summary(modelB)$dev.expl * 100
  ))

  log_msg("\nLag-specific effects — Stage B (PM2.5):")
  lag_curve_B %>%
    mutate(sig = ifelse(pct_change_lower > 0 | pct_change_upper < 0, "*", " ")) %>%
    select(lag, pct_change, pct_change_lower, pct_change_upper, rr, sig) %>%
    print(digits = 4)

  log_msg("\nLag-specific effects — Stage B (NO2):")
  lag_curve_no2 %>%
    mutate(sig = ifelse(pct_change_lower > 0 | pct_change_upper < 0, "*", " ")) %>%
    select(lag, pct_change, pct_change_lower, pct_change_upper, rr, sig) %>%
    print(digits = 4)
}


# ==============================================================================
# 9. PLOTS
# ==============================================================================

log_msg("\n--- Generating plots ---")

exposure_increments <- c(10, 20, 30)
exposure_levels <- PM25_CENVALUE + exposure_increments
selected_lags <- c(3, 6, 9, 12, 15, 18)

# --- Reuse helper functions from fixed-df script ---

# extract_lag_rr() lives in 01_functions/DLNM_postfit_helpers.R

plot_lag_response_multi <- function(lag_data_multi, cenvalue, stage_label,
                                    title_suffix = "", y_scale = "pct_change",
                                    edf = NULL, basis_dim = NULL) {
  y_col <- if (y_scale == "rr") "rr" else "pct_change"
  y_lo  <- if (y_scale == "rr") "rr_lower" else "pct_change_lower"
  y_hi  <- if (y_scale == "rr") "rr_upper" else "pct_change_upper"
  null_val <- if (y_scale == "rr") 1 else 0
  y_label <- if (y_scale == "rr") "RR" else bquote("% change in TB incidence")

  ggplot(lag_data_multi, aes(x = lag)) +
    geom_hline(yintercept = null_val, linetype = "dashed", color = "gray50") +
    geom_ribbon(aes(ymin = .data[[y_lo]], ymax = .data[[y_hi]]),
      fill = COLOR_PRIMARY, alpha = 0.15
    ) +
    geom_line(aes(y = .data[[y_col]]), color = COLOR_PRIMARY, linewidth = 1) +
    geom_point(aes(y = .data[[y_col]]), color = COLOR_PRIMARY, size = 1.8) +
    facet_grid(increment ~ .) +
    scale_x_continuous(breaks = seq(0, max(lag_data_multi$lag), by = 2)) +
    labs(
      x        = "Lag (months)",
      y        = y_label,
      title    = bquote("PM"[2.5] ~ "Penalized DLNM Lag-Response (Stage " * .(stage_label) * ")" * .(title_suffix)),
      subtitle = sprintf("Centering: %.1f µg/m³%s | Smoothing: REML | 95%% CI",
                        cenvalue,
                        if (!is.null(edf)) sprintf(" | edf: %.1f / %d", edf, basis_dim) else "")
    ) +
    theme_project(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title       = element_text(face = "bold"),
      plot.subtitle    = element_text(color = "gray40", size = 10),
      strip.text       = element_text(face = "bold", size = 11)
    )
}

# extract_er_slice() lives in 01_functions/DLNM_postfit_helpers.R

# -------------------------------------------------------------------------
# 9a. Stage A: PM2.5 penalized DLNM plots
# -------------------------------------------------------------------------

# 3D surface
pdf(file.path(run_dirs$plots_dir, "pm25_3d_surface_stageA.pdf"), width = 8, height = 6)
plot(cp_pm25_A, ptype = "3d",
  xlab = bquote(PM[2.5] ~ "(µg/" * m^3 * ")"), ylab = "Lag (months)", zlab = "RR",
  main = "PM2.5 Penalized DLNM: 3D Surface (Stage A)", theta = 220, phi = 30, ltheta = -120)
dev.off()

# Contour
pdf(file.path(run_dirs$plots_dir, "pm25_contour_stageA.pdf"), width = 8, height = 6)
plot(cp_pm25_A, ptype = "contour",
  xlab = bquote(PM[2.5] ~ "(µg/" * m^3 * ")"), ylab = "Lag (months)",
  main = "PM2.5 Penalized DLNM: Contour (Stage A)", key.title = title("RR"))
dev.off()

# Lag-response at multiple exposure increments
lag_multi_A <- bind_rows(lapply(seq_along(exposure_increments), function(i) {
  extract_lag_rr(cp_pm25_A, exposure_levels[i], PM25_CENVALUE,
                 sprintf("+%d µg/m³", exposure_increments[i]))
}))
lag_multi_A$increment <- factor(lag_multi_A$increment,
  levels = sprintf("+%d µg/m³", exposure_increments))

p_lag_A <- plot_lag_response_multi(lag_multi_A, PM25_CENVALUE, "A",
  edf = edf_pm25_A, basis_dim = ncol(cb_pm25))
ggsave(file.path(run_dirs$plots_dir, "pm25_lag_response_stageA.pdf"),
  p_lag_A, width = 9, height = 12, dpi = 300)

# Exposure-response at selected lags
set.seed(42)
pm25_rug_vals <- sample(pm25_lag_mat[, 1], size = min(20000, nrow(pm25_lag_mat)))

for (lag_i in selected_lags) {
  er_df <- extract_er_slice(cp_pm25_A, lag_i)

  p_er <- ggplot(er_df, aes(x = pm25)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "gray50") +
    geom_ribbon(aes(ymin = rr_lower, ymax = rr_upper),
      fill = COLOR_PRIMARY, alpha = 0.20) +
    geom_line(aes(y = rr), color = COLOR_PRIMARY, linewidth = 1) +
    geom_rug(data = data.frame(x = pm25_rug_vals), aes(x = x),
      inherit.aes = FALSE, color = adjustcolor("gray30", alpha.f = 0.15),
      length = unit(0.02, "npc")) +
    labs(
      x = bquote(PM[2.5] ~ "(µg/" * m^3 * ")"), y = "RR",
      title = bquote("PM"[2.5] ~ "Exposure-Response at Lag" ~ .(lag_i) ~ "months (Stage A, penalized)"),
      subtitle = sprintf("Centering: %.1f µg/m³ | edf: %.1f / %d | REML | 95%% CI",
                         PM25_CENVALUE, edf_pm25_A, ncol(cb_pm25))
    ) +
    theme_project(base_size = 12) +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(color = "gray40", size = 10))

  ggsave(file.path(run_dirs$plots_dir, sprintf("pm25_exposure_response_lag%d_stageA.pdf", lag_i)),
    p_er, width = 8, height = 5, dpi = 300)
}

# Cumulative exposure-response
pdf(file.path(run_dirs$plots_dir, "pm25_cumulative_stageA.pdf"), width = 8, height = 5)
plot(cp_pm25_A, "overall", ci = "area", col = COLOR_PRIMARY,
  ci.arg = list(col = adjustcolor(COLOR_PRIMARY, alpha.f = 0.15)),
  xlab = bquote(PM[2.5] ~ "(µg/" * m^3 * ")"), ylab = "Cumulative RR",
  main = "PM2.5 Overall Cumulative Exposure-Response (Stage A, penalized)")
rug(pm25_rug_vals, col = adjustcolor("gray30", alpha.f = 0.15), quiet = TRUE)
dev.off()

# -------------------------------------------------------------------------
# 9b. Stage B: PM2.5 penalized DLNM plots (only when INCLUDE_NO2 = TRUE)
# -------------------------------------------------------------------------

if (INCLUDE_NO2) {

# 3D surface
pdf(file.path(run_dirs$plots_dir, "pm25_3d_surface_stageB.pdf"), width = 8, height = 6)
plot(cp_pm25_B, ptype = "3d",
  xlab = bquote(PM[2.5] ~ "(µg/" * m^3 * ")"), ylab = "Lag (months)", zlab = "RR",
  main = "PM2.5 Penalized DLNM: 3D Surface (Stage B)", theta = 220, phi = 30, ltheta = -120)
dev.off()

# Contour
pdf(file.path(run_dirs$plots_dir, "pm25_contour_stageB.pdf"), width = 8, height = 6)
plot(cp_pm25_B, ptype = "contour",
  xlab = bquote(PM[2.5] ~ "(µg/" * m^3 * ")"), ylab = "Lag (months)",
  main = "PM2.5 Penalized DLNM: Contour (Stage B)", key.title = title("RR"))
dev.off()

# Lag-response
lag_multi_B <- bind_rows(lapply(seq_along(exposure_increments), function(i) {
  extract_lag_rr(cp_pm25_B, exposure_levels[i], PM25_CENVALUE,
                 sprintf("+%d µg/m³", exposure_increments[i]))
}))
lag_multi_B$increment <- factor(lag_multi_B$increment,
  levels = sprintf("+%d µg/m³", exposure_increments))

p_lag_B <- plot_lag_response_multi(lag_multi_B, PM25_CENVALUE, "B",
  title_suffix = " - adjusted for NO2",
  edf = edf_pm25_B, basis_dim = ncol(cb_pm25))
ggsave(file.path(run_dirs$plots_dir, "pm25_lag_response_stageB.pdf"),
  p_lag_B, width = 9, height = 12, dpi = 300)

# Exposure-response at selected lags
for (lag_i in selected_lags) {
  er_df <- extract_er_slice(cp_pm25_B, lag_i)

  p_er <- ggplot(er_df, aes(x = pm25)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "gray50") +
    geom_ribbon(aes(ymin = rr_lower, ymax = rr_upper),
      fill = COLOR_PRIMARY, alpha = 0.20) +
    geom_line(aes(y = rr), color = COLOR_PRIMARY, linewidth = 1) +
    geom_rug(data = data.frame(x = pm25_rug_vals), aes(x = x),
      inherit.aes = FALSE, color = adjustcolor("gray30", alpha.f = 0.15),
      length = unit(0.02, "npc")) +
    labs(
      x = bquote(PM[2.5] ~ "(µg/" * m^3 * ")"), y = "RR",
      title = bquote("PM"[2.5] ~ "Exposure-Response at Lag" ~ .(lag_i) ~ "months (Stage B, penalized)"),
      subtitle = sprintf("Centering: %.1f µg/m³ | Adjusted for NO2 | edf: %.1f / %d | REML | 95%% CI",
                         PM25_CENVALUE, edf_pm25_B, ncol(cb_pm25))
    ) +
    theme_project(base_size = 12) +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(color = "gray40", size = 10))

  ggsave(file.path(run_dirs$plots_dir, sprintf("pm25_exposure_response_lag%d_stageB.pdf", lag_i)),
    p_er, width = 8, height = 5, dpi = 300)
}

# Cumulative exposure-response
pdf(file.path(run_dirs$plots_dir, "pm25_cumulative_stageB.pdf"), width = 8, height = 5)
plot(cp_pm25_B, "overall", ci = "area", col = COLOR_PRIMARY,
  ci.arg = list(col = adjustcolor(COLOR_PRIMARY, alpha.f = 0.15)),
  xlab = bquote(PM[2.5] ~ "(µg/" * m^3 * ")"), ylab = "Cumulative RR",
  main = "PM2.5 Overall Cumulative Exposure-Response (Stage B, penalized)")
rug(pm25_rug_vals, col = adjustcolor("gray30", alpha.f = 0.15), quiet = TRUE)
dev.off()

# -------------------------------------------------------------------------
# 9c. NO2 lag-response (Stage B)
# -------------------------------------------------------------------------

pdf(file.path(run_dirs$plots_dir, "no2_lag_response_stageB.pdf"), width = 8, height = 5)
plot(cp_no2_B, "slices",
  var   = SCALE_PER_NO2, ci = "area", col = "#2166AC",
  ci.arg = list(col = adjustcolor("#2166AC", alpha.f = 0.15)),
  xlab = "Lag (months)", ylab = "RR",
  main = sprintf("NO2 Lag-Response per %d ppb (Stage B, penalized)", SCALE_PER_NO2),
  sub  = sprintf("Cumulative RR: %.3f [%.3f, %.3f]",
                  cum_rr_no2, cum_rr_lo_no2, cum_rr_hi_no2))
dev.off()

# -------------------------------------------------------------------------
# 9d. Stage A vs B overlay (PM2.5 lag-response)
# -------------------------------------------------------------------------

overlay <- bind_rows(
  lag_curve_A %>% mutate(stage = "A: PM2.5 penalized DLNM only"),
  lag_curve_B %>% mutate(stage = "B: PM2.5 penalized DLNM + NO2")
)

p_AvsB <- ggplot(overlay, aes(x = lag, color = stage, fill = stage)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
    alpha = 0.12, color = NA) +
  geom_line(aes(y = pct_change), linewidth = 1) +
  geom_point(aes(y = pct_change), size = 2) +
  scale_color_manual(values = c(
    "A: PM2.5 penalized DLNM only" = COLOR_PRIMARY,
    "B: PM2.5 penalized DLNM + NO2" = COLOR_SECONDARY
  )) +
  scale_fill_manual(values = c(
    "A: PM2.5 penalized DLNM only" = COLOR_PRIMARY,
    "B: PM2.5 penalized DLNM + NO2" = COLOR_SECONDARY
  )) +
  scale_x_continuous(breaks = seq(0, MAX_LAG - 1, by = 2)) +
  labs(
    x = "Lag (months)",
    y = sprintf("%% change in TB incidence per %d µg/m³", SCALE_PER_PM25),
    title = "Effect of NO2 Adjustment on PM2.5 Penalized DLNM Lag-Response",
    subtitle = sprintf("At %.1f µg/m³ (centering + %d) | edf: A=%.1f, B=%.1f / %d | REML | 95%% CI",
                       PM25_CENVALUE + SCALE_PER_PM25, SCALE_PER_PM25,
                       edf_pm25_A, edf_pm25_B, ncol(cb_pm25)),
    color = NULL, fill = NULL
  ) +
  theme_project(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
    legend.position = c(0.75, 0.88),
    legend.background = element_rect(fill = "white", color = "gray80")
  )

ggsave(file.path(run_dirs$plots_dir, "lag_response_stageA_vs_B.pdf"),
  p_AvsB, width = 9, height = 5.5, dpi = 300)

}  # end if (INCLUDE_NO2) — Stage B plots, NO2 lag-response, A-vs-B overlay


# ==============================================================================
# 10. WRITE LOG
# ==============================================================================

log_msg(sprintf("\nRun completed: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

summary_lines <- c(
  strrep("=", 60), "SUMMARY", strrep("=", 60),
  sprintf("PM2.5 metric: %s (%s)", PM25_METRIC, PM25_METRIC_LABEL),
  sprintf("PM2.5 DLNM: argvar %s, arglag %s, penalty via cbPen()",
          pm25_var_label, pm25_lag_label),
  sprintf("Fitting engine: %s", if (USE_GAM) "gam(REML)" else "bam(fREML)"),
  sprintf("INCLUDE_NO2: %s", INCLUDE_NO2),
  sprintf("  Stage A effective df: %.1f", edf_pm25_A),
  if (INCLUDE_NO2) sprintf("  Stage B PM2.5 effective df: %.1f", edf_pm25_B),
  if (INCLUDE_NO2) sprintf("NO2 penalized linear DLM: argvar lin, arglag bs (K=%d)", NO2_LAG_MAXDF),
  if (INCLUDE_NO2) sprintf("  Stage B NO2 effective df: %.1f", edf_no2_B),
  sprintf("PM2.5 centering value: %.2f µg/m³", PM25_CENVALUE),
  sprintf("SEs: %s", attr(modelA, "vcov_type")),
  sprintf(
    "Stage A — AIC: %.1f | elapsed: %.1f min",
    AIC(modelA), elapsed_A
  ),
  sprintf(
    "Stage A PM2.5 cumulative (per %d µg/m³): RR=%.4f [%.4f, %.4f] | %%.change=%.3f%% [%.3f%%, %.3f%%]",
    SCALE_PER_PM25, cum_rr_A, cum_rr_lo_A, cum_rr_hi_A,
    cum_pct_A, cum_pct_lo_A, cum_pct_hi_A
  )
)

if (INCLUDE_NO2) {
  summary_lines <- c(summary_lines,
    sprintf(
      "Stage B — AIC: %.1f | elapsed: %.1f min",
      AIC(modelB), elapsed_B
    ),
    sprintf(
      "Stage B PM2.5 cumulative (per %d µg/m³): RR=%.4f [%.4f, %.4f] | %%.change=%.3f%% [%.3f%%, %.3f%%]",
      SCALE_PER_PM25, cum_rr_B, cum_rr_lo_B, cum_rr_hi_B,
      cum_pct_B, cum_pct_lo_B, cum_pct_hi_B
    ),
    sprintf(
      "Stage B NO2 cumulative (per %d ppb): RR=%.4f [%.4f, %.4f] | %%.change=%.3f%% [%.3f%%, %.3f%%]",
      SCALE_PER_NO2, cum_rr_no2, cum_rr_lo_no2, cum_rr_hi_no2,
      cum_pct_no2, cum_pct_lo_no2, cum_pct_hi_no2
    )
  )
}

log_lines <- c(
  log_lines, "",
  summary_lines,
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
