# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Compute PAF from penalized spline DLM (bam)
# ------------------------------------------------------------------------------
# Description:
# Loads a saved bam model from a previous run of
# run_spline_threshold_penalized.R and computes the population attributable
# fraction (PAF) of TB incidence due to PM2.5 exceedance days, using the
# G-computation framework of Gasparrini & Leone (2014, BMC Med Res Methodol
# 14:55, doi:10.1186/1471-2288-14-55), adapted to a panel Poisson model
# with penalized P-spline distributed lag estimated via mgcv::bam().
#
# Run order:
#   1. run_spline_threshold_penalized.R  (produces the saved bam model)
#   2. This script (loads the model, computes PAF)
#
# Outputs (saved alongside the model run):
#   {RUN_DIR}/results/
#     paf_global.rds / .csv
#     paf_by_year.rds / .csv  (if BY_YEAR = TRUE)
#   {RUN_DIR}/plots/   (PNG only to save disk)
#     paf_global.png
#     paf_by_year.png           (if BY_YEAR = TRUE)
#     paf_by_year_exposed.png   (if BY_YEAR = TRUE) -- PAF among exposed
#     paf_convergence.png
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

# --- Point to a previous run_spline_threshold_penalized.R output ---
# Set RUN_DIR to the full path. Leave "" to auto-detect the most recent run.
FOLDER <- paste0(PANEL_RESULTS, "/spline_dlm_threshold_penalized/")
RUN_DIR <- paste0(FOLDER, "20261122_210802_GFED_fire_penalized_poisson_exceed25_k8_lag1_24_feSY_SM_phaseFE")

# Which model stage to use (the primary model is typically Stage B)
MODEL_FILE <- "stageB_exceedance_climate.rds"

# --- PAF parameters ---
COUNTERFACTUAL <- 0       # cap/set exceedance to this value (0 = eliminate all)
CF_TYPE        <- "cap"   # "cap" = pmin(observed, cf); "set" = set all to cf
N_DRAWS        <- 10000    # Monte Carlo draws for empirical CIs
SEED           <- 123
CI_LEVEL       <- 0.95

# --- Temporal heterogeneity ---
BY_YEAR <- TRUE           # compute PAFs separately per calendar year

# --- Spatial heterogeneity ---
BY_MUNICIPALITY <- F   # compute PAFs per municipality (choropleth maps)
BY_BIOME        <- F   # compute PAFs per biome (requires biome lookup)
BY_MICROREGION  <- TRUE   # compute PAFs per IBGE microregion  (~558 regions)
BY_MESOREGION   <- TRUE   # compute PAFs per IBGE mesoregion   (~137 regions)
TOPN_REGION     <- 30     # top-N regions to show in forest plots

# --- Data loading ---
# "full" : apply clean_panel_data() with standard restrictions
# "none" : drop first MAX_LAG months per muni + NA lat/lon only
CLEAN_MODE <- "none"

cat("==============================================================\n")
cat("PAF COMPUTATION — PENALIZED SPLINE DLM\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. LOCATE RUN DIRECTORY
# ==============================================================================

if (RUN_DIR == "") {
    output_base <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized")
    all_runs <- list.dirs(output_base, full.names = TRUE, recursive = FALSE)
    if (length(all_runs) == 0) stop("No runs found in ", output_base)
    RUN_DIR <- sort(all_runs, decreasing = TRUE)[1]
    cat("Auto-detected most recent run:", basename(RUN_DIR), "\n")
}

results_dir <- file.path(RUN_DIR, "results")
models_dir  <- file.path(RUN_DIR, "models")
plots_dir   <- file.path(RUN_DIR, "plots")
stopifnot(dir.exists(results_dir), dir.exists(models_dir))

cat("Run directory:", RUN_DIR, "\n")
cat("Model file:   ", MODEL_FILE, "\n\n")


# ==============================================================================
# 2. LOAD MODEL
# ==============================================================================

model_path <- file.path(models_dir, MODEL_FILE)
if (!file.exists(model_path)) {
    stop("Model file not found: ", model_path)
}

cat("Loading model...\n")
model <- readRDS(model_path)
cat(sprintf("  Model type: %s\n", class(model)[1]))
cat(sprintf("  Coefficients: %d\n", length(coef(model))))

# Extract lag basis metadata (stored by fit_dlm since the latest update)
lag_basis     <- attr(model, "lag_basis")
lag_positions <- attr(model, "lag_positions")
lag_varnames  <- attr(model, "lag_varnames")
dl_prefix     <- attr(model, "dl_prefix") %||% "dl_mat"

if (is.null(lag_basis) || is.null(lag_varnames)) {
    # Fallback 1: try fit_metadata.rds if available
    meta_path <- file.path(results_dir, "fit_metadata.rds")
    if (file.exists(meta_path)) {
        meta <- readRDS(meta_path)
        lag_basis     <- meta$B_pm %||% lag_basis
        lag_positions <- meta$lags %||% lag_positions
        cat("  Loaded lag basis from fit_metadata.rds\n")
    }
}

if (is.null(lag_basis)) {
    # Fallback 2: reconstruct the P-spline basis from the model's coefficient
    # structure. The number of basis functions K = number of coefs matching
    # dl_prefix. The lag range is inferred from the run directory name or
    # defaults to 1:24.
    cat("  Reconstructing lag basis from model coefficients...\n")
    gamma_names <- grep(paste0("^", dl_prefix), names(coef(model)), value = TRUE)
    K <- length(gamma_names)
    if (K == 0) stop("No coefficients matching prefix '", dl_prefix, "' in model.")

    # Parse lag range from run dir name (e.g. "lag1_24") or default
    lag_match <- regmatches(basename(RUN_DIR),
        regexpr("lag(\\d+)_(\\d+)", basename(RUN_DIR)))
    if (length(lag_match) == 1 && nzchar(lag_match)) {
        lag_bounds <- as.integer(strsplit(sub("lag", "", lag_match), "_")[[1]])
        MIN_LAG_R <- lag_bounds[1]
        MAX_LAG_R <- lag_bounds[2]
    } else {
        MIN_LAG_R <- 1
        MAX_LAG_R <- 24
    }
    lags_r <- seq(MIN_LAG_R, MAX_LAG_R)

    # Rebuild the P-spline basis (same call as create_penalized_lag_block)
    sc <- mgcv::smoothCon(
        mgcv::s(lags_r, bs = "ps", k = K),
        data = data.frame(lags_r = lags_r),
        absorb.cons = FALSE
    )
    lag_basis     <- sc[[1]]$X
    lag_positions <- lags_r
    cat(sprintf("  Reconstructed P-spline basis: %d lags x %d basis functions (lag %d-%d)\n",
        nrow(lag_basis), ncol(lag_basis), MIN_LAG_R, MAX_LAG_R))
}

# Parse THRESHOLD from run-dir name (e.g. "exceed35") -- always done so
# downstream label sprintf()s (BY_BIOME, BY_MICROREGION, BY_MESOREGION)
# work even when lag_varnames was loaded from model attrs.
# MUST run BEFORE the lag_varnames reconstruction block below, which uses
# THRESHOLD in its sprintf(...).
if (!exists("THRESHOLD") || is.null(THRESHOLD)) {
    thr_match <- regmatches(basename(RUN_DIR),
        regexpr("exceed(\\d+)", basename(RUN_DIR)))
    if (length(thr_match) == 1 && nzchar(thr_match)) {
        THRESHOLD <- as.integer(sub("exceed", "", thr_match))
    } else {
        THRESHOLD <- 35
        warning("Could not parse threshold from run dir -- defaulting to 35")
    }
}

if (is.null(lag_varnames)) {
    # Reconstruct variable names from convention
    lag_varnames <- sprintf("pm25_exceed%d_dist_lag%dmo", THRESHOLD, lag_positions)
    cat(sprintf("  Reconstructed lag_varnames: %s ... %s\n",
        lag_varnames[1], lag_varnames[length(lag_varnames)]))
}

cat(sprintf("  Lag basis: %d lags x %d basis functions\n", nrow(lag_basis), ncol(lag_basis)))
cat(sprintf("  DL prefix: %s\n", dl_prefix))
cat(sprintf("  THRESHOLD: %d\n", THRESHOLD))

# Conley vcov (if stored on model)
conley_vcov <- attr(model, "conley_vcov")
if (!is.null(conley_vcov)) {
    cat("  Conley spatial HAC vcov available\n")
}


# ==============================================================================
# 3. LOAD ANALYSIS DATA
# ==============================================================================

cat("\nLoading analysis data...\n")

# The model was fit on a specific date window. Re-using the global
# START_DATE/END_DATE here would evaluate the fit on years the model never
# saw (e.g. END_DATE = 2019-12-31 at fit time vs. global 2024-12-31),
# producing fictitious post-training-window PAFs.
# Resolution order:
#   1. attributes on the model (newer runs)
#   2. README.txt in RUN_DIR (older runs)
#   3. global START_DATE / END_DATE (last resort, prints warning)
fit_start_date <- attr(model, "train_start_date")
fit_end_date   <- attr(model, "train_end_date")
# Track whether `fit_start_date` already reflects the post-warm-up-slice
# fit window. Both model attributes and README's "Actual date range" are
# recorded after the per-muni slice was applied; the configured START_DATE
# in the README header and the global START_DATE fallback are pre-slice.
# Determines whether to repeat the slice below (avoids double-slicing,
# which silently shifts the PAF window forward by MAX_LAG months).
fit_start_is_post_slice <- !is.null(fit_start_date)

if (is.null(fit_start_date) || is.null(fit_end_date)) {
    readme_path <- file.path(RUN_DIR, "README.txt")
    if (file.exists(readme_path)) {
        readme_lines <- readLines(readme_path)
        parse_readme_date <- function(key) {
            line <- grep(paste0("^\\s*", key, "\\s*="), readme_lines, value = TRUE)
            if (length(line) == 0) return(NULL)
            val <- sub(paste0(".*", key, "\\s*=\\s*"), "", line[1])
            val <- trimws(val)
            d <- suppressWarnings(as.Date(val))
            if (is.na(d)) NULL else d
        }
        # Older READMEs put the *configured* (pre-warm-up-slice) value in
        # START_DATE, which expands the PAF beyond the model's training
        # window. Prefer "Actual date range" from the DATA EXTENT (OBSERVED)
        # section, which records the actual fit window.
        parse_readme_actual_range <- function() {
            line <- grep("^\\s*Actual date range\\s*:", readme_lines, value = TRUE)
            if (length(line) == 0) return(list(start = NULL, end = NULL))
            m <- regmatches(
                line[1],
                regexec(
                    "(\\d{4}-\\d{2}-\\d{2})\\s+to\\s+(\\d{4}-\\d{2}-\\d{2})",
                    line[1]
                )
            )[[1]]
            if (length(m) < 3) return(list(start = NULL, end = NULL))
            list(
                start = suppressWarnings(as.Date(m[2])),
                end   = suppressWarnings(as.Date(m[3]))
            )
        }
        actual_range <- parse_readme_actual_range()
        if (is.null(fit_start_date)) {
            fit_start_date <- actual_range$start
            if (!is.null(fit_start_date)) {
                fit_start_is_post_slice <- TRUE
            } else {
                fit_start_date <- parse_readme_date("START_DATE")
                # README header START_DATE is the configured (pre-slice) value
                fit_start_is_post_slice <- FALSE
            }
        }
        if (is.null(fit_end_date)) {
            fit_end_date <- actual_range$end
            if (is.null(fit_end_date)) fit_end_date <- parse_readme_date("END_DATE")
        }
        if (!is.null(actual_range$start)) {
            cat("  Fit window from README (DATA EXTENT actual range)\n")
        } else {
            cat("  Fit window from README (START_DATE/END_DATE — may be configured value)\n")
        }
    }
}

if (is.null(fit_start_date)) {
    fit_start_date <- START_DATE
    fit_start_is_post_slice <- FALSE
    warning("Could not determine training START_DATE for run; falling back to global ",
        as.character(START_DATE))
}
if (is.null(fit_end_date)) {
    fit_end_date <- END_DATE
    warning("Could not determine training END_DATE for run; falling back to global ",
        as.character(END_DATE))
}
cat(sprintf("  Fit window: %s to %s\n", fit_start_date, fit_end_date))

analysis_data <- readRDS(file.path(
    DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA
)) %>%
    filter(date_month >= fit_start_date & date_month <= fit_end_date)

if (CLEAN_MODE == "full") {
    cat("Applying clean_panel_data() — full sample restrictions.\n")
    cleaned_result <- clean_panel_data(
        data = analysis_data,
        min_population = 500,
        max_zero_frac = 0.3,
        min_pm25_coverage = 0.5,
        max_lag = 18,
        require_full_panel = TRUE,
        analysis_start_year = 2003
    )
    analysis_df <- cleaned_result$data
} else {
    # Defense in depth: replicate the per-muni warm-up slice that the fit
    # script applies in its "none" branch — but ONLY when fit_start_date is
    # the configured pre-slice value. If fit_start_date already reflects the
    # post-slice fit window (model attribute or README "Actual date range"),
    # `analysis_data` is already trimmed and slicing again would shift the
    # PAF window forward by MAX_LAG months, silently dropping the first two
    # years of valid PAF estimates.
    MAX_LAG_MODEL_SLICE <- max(lag_positions)
    n_before <- nrow(analysis_data)
    if (fit_start_is_post_slice) {
        cat("CLEAN_MODE = 'none': fit window already post-slice -- ",
            "skipping per-muni warm-up slice; dropping NA lat/lon only.\n", sep = "")
        analysis_df <- analysis_data %>%
            filter(!is.na(lat), !is.na(lon))
    } else {
        cat("CLEAN_MODE = 'none': dropping first MAX_LAG months per muni + NA lat/lon only.\n")
        analysis_df <- analysis_data %>%
            dplyr::group_by(code_municip) %>%
            dplyr::arrange(date_month, .by_group = TRUE) %>%
            dplyr::slice(-(1:MAX_LAG_MODEL_SLICE)) %>%
            dplyr::ungroup() %>%
            filter(!is.na(lat), !is.na(lon))
        cat(sprintf("  Per-muni warm-up slice (MAX_LAG=%d): %s -> %s rows\n",
            MAX_LAG_MODEL_SLICE,
            format(n_before, big.mark = ","),
            format(nrow(analysis_df), big.mark = ",")))
    }
}

# Prepare factors (needed for predict() on bam models with factor FE)
analysis_df <- prepare_bam_factors(analysis_df)

cat(sprintf("  %s rows, %d municipalities\n",
    format(nrow(analysis_df), big.mark = ","),
    dplyr::n_distinct(analysis_df$code_municip)))

# Verify lag columns exist
missing <- setdiff(lag_varnames, names(analysis_df))
if (length(missing) > 0) {
    stop("Missing lag columns in data: ", paste(head(missing, 5), collapse = ", "))
}

# Restrict to the fitted sample. bam() silently drops rows with NA in any model
# input (NA population of newly created municipalities, NA prop_geneXpert), but
# the PAF uses only the exposure terms, so those rows would otherwise enter the
# denominators.
.fit_inputs <- intersect(
    c("population", lag_varnames,
      if ("prop_geneXpert" %in% names(coef(model))) "prop_geneXpert",
      paste0("avg_temp_mean_lag",   seq_len(max(lag_positions)), "mo"),
      paste0("avg_precip_mean_lag", seq_len(max(lag_positions)), "mo")),
    names(analysis_df))
.n_cc <- nrow(analysis_df)
analysis_df <- analysis_df[stats::complete.cases(as.data.frame(analysis_df)[, .fit_inputs, drop = FALSE]), ]
cat(sprintf("  Fitted-sample filter (complete model inputs): %s -> %s rows\n",
    format(.n_cc, big.mark = ","), format(nrow(analysis_df), big.mark = ",")))

# Restrict to the municipalities the model was fitted on. The fit applied
# clean_panel_data() (CLEAN_MODE = "full"), which drops municipalities with
# fewer than 1,000 inhabitants or < 50% PM2.5 coverage; this script loads the
# panel without those restrictions (22 Nov run: 5,547 vs 5,544 municipalities,
# 1,504,361 vs 1,504,346 cases).
.fit_munis <- model$xlevels$code_municip
if (!is.null(.fit_munis)) {
    .n_m <- dplyr::n_distinct(analysis_df$code_municip)
    analysis_df <- analysis_df[as.character(analysis_df$code_municip) %in% .fit_munis, ]
    cat(sprintf("  Fitted-municipality filter: %d -> %d municipalities\n",
        .n_m, dplyr::n_distinct(analysis_df$code_municip)))
}

# ==============================================================================
# 3b. BUILD ALL CROSS-BASIS COLUMNS NEEDED BY THE MODEL
# ==============================================================================
# predict(bam_model, newdata) requires ALL variables in the model formula to
# be present in newdata — not just dl_mat, but also the climate cross-bases
# (temp_cb_b*, precip_cb_b*), NO2 penalized block (dl_no2), and any
# additional covariates (prop_geneXpert). Rebuild them here using the same
# helper functions used during fitting.

cat("\nBuilding cross-basis columns for predict()...\n")

# --- PM2.5 lag block ---
lag_mat <- as.matrix(analysis_df[, lag_varnames, drop = FALSE])
analysis_df[[dl_prefix]] <- I(lag_mat %*% lag_basis)

# --- Determine what other terms the model needs ---
model_terms <- names(coef(model))

# --- Climate cross-bases (temp_cb_b*, precip_cb_b*) ---
# create_spline_crossbasis() / create_penalized_lag_block() treat `lag_range`
# as 1-based POSITIONS into `lag_varnames`, assuming lag_varnames[k] corresponds
# to lag k. So we MUST pass the full lag_varnames (1..MAX) and let the helper
# subset internally; passing a pre-trimmed vector causes a non-conformable
# multiply when lag_range[1] != 1.
MAX_LAG_MODEL   <- max(lag_positions)
LAG_RANGE_MODEL <- range(lag_positions)
TEMP_LAG_VARS   <- paste0("avg_temp_mean_lag",   seq_len(MAX_LAG_MODEL), "mo")
PRECIP_LAG_VARS <- paste0("avg_precip_mean_lag", seq_len(MAX_LAG_MODEL), "mo")

# Climate blocks may be unpenalized (cb_b1...cb_bk scalar columns →
# coefficient names "temp_cb_b1", "temp_cb_b2", ...) or penalized P-splines
# (single matrix column → coefficient names "temp_cb1", "temp_cb2", ...).
# Detect which kind is in the model and rebuild the matching basis.
.has_unpenalized <- function(prefix, terms) {
    any(grepl(paste0("^", prefix, "_b\\d+$"), terms))
}
.has_penalized <- function(prefix, terms) {
    any(grepl(paste0("^", prefix, "\\d+$"), terms))
}

has_temp_unp <- .has_unpenalized("temp_cb", model_terms)
has_temp_pen <- .has_penalized("temp_cb", model_terms)
has_precip_unp <- .has_unpenalized("precip_cb", model_terms)
has_precip_pen <- .has_penalized("precip_cb", model_terms)

if ((has_temp_unp || has_temp_pen) && all(TEMP_LAG_VARS %in% names(analysis_df))) {
    temp_cb_k <- if (has_temp_pen) {
        sum(grepl("^temp_cb\\d+$", model_terms))
    } else {
        sum(grepl("^temp_cb_b\\d+$", model_terms))
    }
    if (has_temp_pen) {
        cb_temp <- create_penalized_lag_block(
            data = analysis_df, lag_varnames = TEMP_LAG_VARS,
            k = temp_cb_k, lag_range = LAG_RANGE_MODEL,
            prefix = "temp_cb", verbose = FALSE
        )
        cat(sprintf("  Built temp penalized block: k=%d\n", temp_cb_k))
    } else {
        cb_temp <- create_spline_crossbasis(
            data = analysis_df, lag_varnames = TEMP_LAG_VARS,
            lag_df = temp_cb_k, lag_range = LAG_RANGE_MODEL,
            prefix = "temp_cb", verbose = FALSE
        )
        cat(sprintf("  Built temp cross-basis: %d terms\n", temp_cb_k))
    }
    analysis_df <- cb_temp$data
}

if ((has_precip_unp || has_precip_pen) && all(PRECIP_LAG_VARS %in% names(analysis_df))) {
    precip_cb_k <- if (has_precip_pen) {
        sum(grepl("^precip_cb\\d+$", model_terms))
    } else {
        sum(grepl("^precip_cb_b\\d+$", model_terms))
    }
    if (has_precip_pen) {
        cb_precip <- create_penalized_lag_block(
            data = analysis_df, lag_varnames = PRECIP_LAG_VARS,
            k = precip_cb_k, lag_range = LAG_RANGE_MODEL,
            prefix = "precip_cb", verbose = FALSE
        )
        cat(sprintf("  Built precip penalized block: k=%d\n", precip_cb_k))
    } else {
        cb_precip <- create_spline_crossbasis(
            data = analysis_df, lag_varnames = PRECIP_LAG_VARS,
            lag_df = precip_cb_k, lag_range = LAG_RANGE_MODEL,
            prefix = "precip_cb", verbose = FALSE
        )
        cat(sprintf("  Built precip cross-basis: %d terms\n", precip_cb_k))
    }
    analysis_df <- cb_precip$data
}

# --- NO2 penalized block (dl_no2) ---
has_no2 <- any(grepl("^dl_no2", model_terms))
if (has_no2) {
    # Parse NO2 threshold from coefficient names or use default
    no2_k <- sum(grepl("^dl_no2", model_terms))
    # Try common NO2 thresholds. As with the climate cross-bases, lag_varnames
    # must span lag 1..MAX so create_penalized_lag_block can subset by 1-based
    # position via lag_range.
    for (no2_thr in c(25, 40)) {
        no2_lag_vars <- paste0("no2_exceed", no2_thr, "_dist_lag",
                               seq_len(MAX_LAG_MODEL), "mo")
        if (all(no2_lag_vars %in% names(analysis_df))) {
            pl_no2 <- create_penalized_lag_block(
                data = analysis_df, lag_varnames = no2_lag_vars,
                k = no2_k, lag_range = LAG_RANGE_MODEL,
                prefix = "dl_no2", verbose = FALSE
            )
            analysis_df <- pl_no2$data
            cat(sprintf("  Built NO2>%d penalized block: k=%d\n", no2_thr, no2_k))
            break
        }
    }
}

# Verify all model terms are now present
needed_in_data <- setdiff(model_terms,
    c("(Intercept)", grep("^(code_municip|state_year|state_month)", model_terms, value = TRUE)))
# For matrix columns (dl_mat, dl_no2), check the prefix exists as a column
for (term in needed_in_data) {
    prefix_match <- sub("\\.[0-9]+$", "", term)
    if (!term %in% names(analysis_df) && !prefix_match %in% names(analysis_df)) {
        warning("Model term not in data: ", term)
    }
}


# ==============================================================================
# 4. COMPUTE GLOBAL PAF
# ==============================================================================

cat("\n--- Computing global PAF ---\n")
cat(sprintf("  Counterfactual: %s at %g\n", CF_TYPE, COUNTERFACTUAL))
cat(sprintf("  MC draws: %d | CI level: %.0f%%\n", N_DRAWS, 100 * CI_LEVEL))

paf_global <- attributable_paf_bam(
    model          = model,
    data           = analysis_df,
    lag_varnames   = lag_varnames,
    lag_basis      = lag_basis,
    dl_prefix      = dl_prefix,
    counterfactual = COUNTERFACTUAL,
    cf_type        = CF_TYPE,
    n_draws        = N_DRAWS,
    seed           = SEED,
    by_year        = FALSE,
    vcov_override  = conley_vcov,
    ci_level       = CI_LEVEL
)

cat(sprintf("\n  PAF (national, all cases)              = %.2f%% [%.2f%%, %.2f%%]",
    paf_global$paf, paf_global$paf_lo, paf_global$paf_hi))
cat(sprintf("\n  AFe (cases in exposed muni-months)    = %.2f%% [%.2f%%, %.2f%%]",
    paf_global$paf_exposed, paf_global$paf_exposed_lo, paf_global$paf_exposed_hi))
cat(sprintf("\n  AFe (cases in ever-exposed munis)     = %.2f%% [%.2f%%, %.2f%%]",
    paf_global$paf_exposed_muni_ever,
    paf_global$paf_exposed_muni_ever_lo,
    paf_global$paf_exposed_muni_ever_hi))
cat(sprintf("\n  Attributable cases (numerator, shared): %.0f [%.0f, %.0f]",
    paf_global$attributable_cases,
    paf_global$attributable_cases_lo,
    paf_global$attributable_cases_hi))
cat(sprintf("\n  Denominators -- total observed cases: %.0f (cases in exposed muni-months: %.0f, cases in ever-exposed munis: %.0f) | n_obs (rows): %d\n",
    paf_global$total_cases_observed,
    paf_global$total_cases_exposed,
    paf_global$total_cases_exposed_muni_ever,
    paf_global$n_obs))

saveRDS(paf_global, file.path(results_dir, "paf_global.rds"))
write.csv(paf_global, file.path(results_dir, "paf_global.csv"), row.names = FALSE)


# ==============================================================================
# 5. MC CONVERGENCE DIAGNOSTIC
# ==============================================================================

cat("\nPlotting MC convergence...\n")
plot_paf_convergence(
    paf_global,
    path = file.path(plots_dir, "paf_convergence.png"),
    title = "PAF Monte Carlo convergence"
)


# ==============================================================================
# 6. PAF BY YEAR (optional)
# ==============================================================================

if (BY_YEAR) {
    cat("\n--- Computing PAF by year ---\n")

    paf_yearly <- attributable_paf_bam(
        model          = model,
        data           = analysis_df,
        lag_varnames   = lag_varnames,
        lag_basis      = lag_basis,
        dl_prefix      = dl_prefix,
        counterfactual = COUNTERFACTUAL,
        cf_type        = CF_TYPE,
        n_draws        = N_DRAWS,
        seed           = SEED,
        by_year        = TRUE,
        vcov_override  = conley_vcov,
        ci_level       = CI_LEVEL
    )

    cat("\n  Per-year PAFs:\n")
    print(paf_yearly %>% select(year, n_obs, paf, paf_lo, paf_hi,
                                 paf_exposed, paf_exposed_lo, paf_exposed_hi,
                                 significant, attributable_cases))

    saveRDS(paf_yearly, file.path(results_dir, "paf_by_year.rds"))
    write.csv(paf_yearly, file.path(results_dir, "paf_by_year.csv"), row.names = FALSE)

    # Temporal PAF line plot
    p_yearly <- ggplot(paf_yearly, aes(x = year, y = paf)) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
        geom_ribbon(aes(ymin = paf_lo, ymax = paf_hi), fill = COLOR_PRIMARY, alpha = 0.2) +
        geom_line(color = COLOR_PRIMARY, linewidth = 0.8) +
        geom_point(color = COLOR_PRIMARY, size = 2.5) +
        labs(
            x = "Year",
            y = "PAF (%)",
            title = "Population Attributable Fraction by Year",
            subtitle = sprintf(
                "Counterfactual: %s at %g | %d MC draws | %.0f%% CI",
                CF_TYPE, COUNTERFACTUAL, N_DRAWS, 100 * CI_LEVEL
            )
        ) +
        theme_project(base_size = 11) +
        theme(
            plot.title = element_text(face = "bold"),
            plot.subtitle = element_text(color = "grey40", size = 9)
        )

    ggsave(file.path(plots_dir, "paf_by_year.png"),
        p_yearly, width = 10, height = 5.5, dpi = 300, bg = "white")
    cat("  Temporal PAF plot saved\n")

    # Same plot but using PAF among exposed muni-months (denominator =
    # cases in rows whose 24-month lag window has any nonzero exceedance).
    # More interpretable in years where the exposed-row fraction is small.
    p_yearly_exp <- ggplot(paf_yearly, aes(x = year, y = paf_exposed)) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
        geom_ribbon(aes(ymin = paf_exposed_lo, ymax = paf_exposed_hi),
                    fill = COLOR_PRIMARY, alpha = 0.2) +
        geom_line(color = COLOR_PRIMARY, linewidth = 0.8) +
        geom_point(color = COLOR_PRIMARY, size = 2.5) +
        labs(
            x = "Year",
            y = "AFe: PAF among cases in exposed muni-months (%)",
            title = "Attributable Fraction in the Exposed by Year (cases in exposed muni-months)",
            subtitle = sprintf(
                "Denom: cases in rows w/ any nonzero lag exceedance | cf=%s at %g | %d MC draws | %.0f%% CI",
                CF_TYPE, COUNTERFACTUAL, N_DRAWS, 100 * CI_LEVEL
            )
        ) +
        theme_project(base_size = 11) +
        theme(
            plot.title = element_text(face = "bold"),
            plot.subtitle = element_text(color = "grey40", size = 9)
        )

    ggsave(file.path(plots_dir, "paf_by_year_exposed.png"),
        p_yearly_exp, width = 10, height = 5.5, dpi = 300, bg = "white")
    cat("  Temporal PAF (exposed muni-months) plot saved\n")

    # Same plot but using PAF among ever-exposed municipalities (broader
    # denominator: cases from any muni with >=1 exposed row anywhere in
    # the panel).
    if ("paf_exposed_muni_ever" %in% names(paf_yearly)) {
        p_yearly_exp_muni <- ggplot(paf_yearly,
                aes(x = year, y = paf_exposed_muni_ever)) +
            geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
            geom_ribbon(aes(ymin = paf_exposed_muni_ever_lo,
                             ymax = paf_exposed_muni_ever_hi),
                        fill = COLOR_PRIMARY, alpha = 0.2) +
            geom_line(color = COLOR_PRIMARY, linewidth = 0.8) +
            geom_point(color = COLOR_PRIMARY, size = 2.5) +
            labs(
                x = "Year",
                y = "AFe: PAF among cases in ever-exposed munis (%)",
                title = "Attributable Fraction in the Exposed by Year (cases in ever-exposed munis)",
                subtitle = sprintf(
                    "Denom: cases in all rows from munis ever exposed | cf=%s at %g | %d MC draws | %.0f%% CI",
                    CF_TYPE, COUNTERFACTUAL, N_DRAWS, 100 * CI_LEVEL
                )
            ) +
            theme_project(base_size = 11) +
            theme(
                plot.title = element_text(face = "bold"),
                plot.subtitle = element_text(color = "grey40", size = 9)
            )

        ggsave(file.path(plots_dir, "paf_by_year_exposed_muni_ever.png"),
            p_yearly_exp_muni, width = 10, height = 5.5, dpi = 300,
            bg = "white")
        cat("  Temporal PAF (ever-exposed munis) plot saved\n")
    }
}


# ==============================================================================
# 7. PAF BY MUNICIPALITY (optional)
# ==============================================================================

if (BY_MUNICIPALITY) {
    cat("\n--- Computing PAF by municipality ---\n")

    paf_muni <- attributable_paf_bam(
        model           = model,
        data            = analysis_df,
        lag_varnames    = lag_varnames,
        lag_basis       = lag_basis,
        dl_prefix       = dl_prefix,
        counterfactual  = COUNTERFACTUAL,
        cf_type         = CF_TYPE,
        n_draws         = N_DRAWS,
        seed            = SEED,
        by_municipality = TRUE,
        vcov_override   = conley_vcov,
        ci_level        = CI_LEVEL
    )

    exposed_munis <- paf_muni$paf > 0 & !is.na(paf_muni$paf)
    cat(sprintf("  %d municipalities with PAF results (%d exposed)\n",
        nrow(paf_muni), sum(exposed_munis)))
    cat(sprintf("  PAF range: [%.2f%%, %.2f%%]\n",
        min(paf_muni$paf, na.rm = TRUE),
        max(paf_muni$paf, na.rm = TRUE)))
    cat(sprintf("  AN range:  [%.1f, %.1f]\n",
        min(paf_muni$attributable_cases, na.rm = TRUE),
        max(paf_muni$attributable_cases, na.rm = TRUE)))
    cat(sprintf("  Significant (PAF CI > 0): %d / %d (%.1f%%)\n",
        sum(paf_muni$significant, na.rm = TRUE), nrow(paf_muni),
        100 * mean(paf_muni$significant, na.rm = TRUE)))
    # Unweighted mean PAF across municipalities (each muni counts equally)
    cat(sprintf("  Unweighted mean PAF (all munis):     %.2f%%\n",
        mean(paf_muni$paf, na.rm = TRUE)))
    cat(sprintf("  Unweighted mean PAF (exposed only):  %.2f%%\n",
        mean(paf_muni$paf[exposed_munis], na.rm = TRUE)))

    saveRDS(paf_muni, file.path(results_dir, "paf_by_municipality.rds"))
    write.csv(paf_muni, file.path(results_dir, "paf_by_municipality.csv"),
        row.names = FALSE)

    # Choropleth maps: PAF + attributable number side by side
    cat("  Creating choropleth maps...\n")
    plot_paf_map(
        paf_muni     = paf_muni,
        path_prefix  = file.path(plots_dir, "paf_municipality"),
        title_suffix = sprintf(" (PM2.5 exceedance, cf=%g)", COUNTERFACTUAL)
    )
}


# ==============================================================================
# 8. PAF BY BIOME (optional)
# ==============================================================================

if (BY_BIOME) {
    cat("\n--- Computing PAF by biome ---\n")

    biome_lookup_path <- file.path(DATA_PROCESSED, "biomes",
        "municipality_biome_lookup.rds")
    if (!file.exists(biome_lookup_path)) {
        warning("Biome lookup not found: ", biome_lookup_path,
                "\nRun 04_assign_municipality_biomes.R first. Skipping by-biome PAF.")
    } else {
        biome_lookup <- readRDS(biome_lookup_path)

        # Merge biome onto analysis_df
        analysis_df_biome <- merge(
            as.data.frame(analysis_df),
            biome_lookup,
            by = "code_municip", all.x = TRUE
        )
        n_no_biome <- sum(is.na(analysis_df_biome$biome))
        if (n_no_biome > 0) {
            cat(sprintf("  %d rows without biome assignment (%.1f%%) — excluded\n",
                n_no_biome, 100 * n_no_biome / nrow(analysis_df_biome)))
            analysis_df_biome <- analysis_df_biome[!is.na(analysis_df_biome$biome), ]
        }

        # Rebuild the cross-basis matrix column (lost during merge)
        lag_mat_biome <- as.matrix(analysis_df_biome[, lag_varnames, drop = FALSE])
        analysis_df_biome[[dl_prefix]] <- I(lag_mat_biome %*% lag_basis)

        paf_biome <- attributable_paf_bam(
            model          = model,
            data           = analysis_df_biome,
            lag_varnames   = lag_varnames,
            lag_basis      = lag_basis,
            dl_prefix      = dl_prefix,
            counterfactual = COUNTERFACTUAL,
            cf_type        = CF_TYPE,
            n_draws        = N_DRAWS,
            seed           = SEED,
            by_group       = "biome",
            vcov_override  = conley_vcov,
            ci_level       = CI_LEVEL
        )

        cat("\n  Per-biome PAFs:\n")
        print(paf_biome %>% select(group, n_obs, paf, paf_lo, paf_hi,
                                    paf_exposed, attributable_cases, significant))

        saveRDS(paf_biome, file.path(results_dir, "paf_by_biome.rds"))
        write.csv(paf_biome, file.path(results_dir, "paf_by_biome.csv"),
            row.names = FALSE)

        # Forest plot of PAF by biome — BIOME_COLORS already loaded from
        # 00_config/biome_palette.R via init.R.

        paf_biome_plot <- paf_biome %>%
            mutate(group = factor(group, levels = rev(names(BIOME_COLORS))))
        HAS_INNER_CI_BIOME <- "paf_lo_inner" %in% names(paf_biome_plot)

        # Forest plot — PAF (95% thin outer + 80% thick inner)
        p_biome <- ggplot(paf_biome_plot, aes(x = paf, y = group, color = group)) +
            geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
            geom_errorbar(aes(xmin = paf_lo, xmax = paf_hi),
                width = 0.18, linewidth = 0.4, orientation = "y")
        if (HAS_INNER_CI_BIOME) {
            p_biome <- p_biome +
                geom_linerange(aes(xmin = paf_lo_inner, xmax = paf_hi_inner),
                    linewidth = 1.8)
        }
        p_biome <- p_biome +
            geom_point(size = 2.8) +
            scale_color_manual(values = BIOME_COLORS, guide = "none") +
            labs(
                x = "PAF (%)",
                y = NULL,
                title = "Population Attributable Fraction by Biome",
                subtitle = sprintf(
                    "National PAF: %.2f%% [%.2f%%, %.2f%%] | 80%% (thick) and 95%% (thin) CI | cf=%g | %d MC draws",
                    paf_global$paf, paf_global$paf_lo, paf_global$paf_hi,
                    COUNTERFACTUAL, N_DRAWS
                )
            ) +
            theme_project(base_size = 11) +
            theme(
                plot.title = element_text(face = "bold"),
                plot.subtitle = element_text(color = "grey40", size = 9)
            )

        ggsave(file.path(plots_dir, "paf_by_biome.png"),
            p_biome, width = 8, height = 5, dpi = 300, bg = "white")

        # Exposed muni-months version (row-level / lag-window)
        p_biome_exp <- ggplot(paf_biome_plot,
                aes(x = paf_exposed, y = group, color = group)) +
            geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
            geom_errorbar(aes(xmin = paf_exposed_lo, xmax = paf_exposed_hi),
                width = 0.18, linewidth = 0.4, orientation = "y")
        if (HAS_INNER_CI_BIOME) {
            p_biome_exp <- p_biome_exp +
                geom_linerange(aes(xmin = paf_exposed_lo_inner,
                                    xmax = paf_exposed_hi_inner),
                    linewidth = 1.8)
        }
        p_biome_exp <- p_biome_exp +
            geom_point(size = 2.8) +
            scale_color_manual(values = BIOME_COLORS, guide = "none") +
            labs(
                x = "PAF among exposed muni-months (%)",
                y = NULL,
                title = "PAF Among Exposed Muni-Months by Biome",
                subtitle = sprintf(
                    "Denom: rows w/ any nonzero lag exceedance | National: %.2f%% [%.2f, %.2f] | 80%%/95%% CI | cf=%g",
                    paf_global$paf_exposed, paf_global$paf_exposed_lo,
                    paf_global$paf_exposed_hi, COUNTERFACTUAL
                )
            ) +
            theme_project(base_size = 11) +
            theme(
                plot.title = element_text(face = "bold"),
                plot.subtitle = element_text(color = "grey40", size = 9)
            )

        ggsave(file.path(plots_dir, "paf_by_biome_exposed.png"),
            p_biome_exp, width = 8, height = 5, dpi = 300, bg = "white")

        # Among ever-exposed municipalities version
        if (all(c("paf_exposed_muni_ever",
                  "paf_exposed_muni_ever_lo",
                  "paf_exposed_muni_ever_hi") %in% names(paf_biome_plot))) {
            p_biome_exp_muni <- ggplot(paf_biome_plot,
                    aes(x = paf_exposed_muni_ever, y = group, color = group)) +
                geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
                geom_errorbar(aes(xmin = paf_exposed_muni_ever_lo,
                                   xmax = paf_exposed_muni_ever_hi),
                    width = 0.18, linewidth = 0.4, orientation = "y")
            if (HAS_INNER_CI_BIOME &&
                all(c("paf_exposed_muni_ever_lo_inner",
                      "paf_exposed_muni_ever_hi_inner") %in%
                    names(paf_biome_plot))) {
                p_biome_exp_muni <- p_biome_exp_muni +
                    geom_linerange(aes(xmin = paf_exposed_muni_ever_lo_inner,
                                        xmax = paf_exposed_muni_ever_hi_inner),
                        linewidth = 1.8)
            }
            p_biome_exp_muni <- p_biome_exp_muni +
                geom_point(size = 2.8) +
                scale_color_manual(values = BIOME_COLORS, guide = "none") +
                labs(
                    x = "PAF among ever-exposed munis (%)",
                    y = NULL,
                    title = "PAF Among Ever-Exposed Municipalities by Biome",
                    subtitle = sprintf(
                        "Denom: all rows from munis ever exposed | National: %.2f%% [%.2f, %.2f] | 80%%/95%% CI | cf=%g",
                        paf_global$paf_exposed_muni_ever,
                        paf_global$paf_exposed_muni_ever_lo,
                        paf_global$paf_exposed_muni_ever_hi, COUNTERFACTUAL
                    )
                ) +
                theme_project(base_size = 11) +
                theme(
                    plot.title = element_text(face = "bold"),
                    plot.subtitle = element_text(color = "grey40", size = 9)
                )

            ggsave(file.path(plots_dir, "paf_by_biome_exposed_muni_ever.png"),
                p_biome_exp_muni, width = 8, height = 5, dpi = 300, bg = "white")
        }

        # Attributable number bar chart with dual-CI overlay
        p_biome_an <- ggplot(paf_biome_plot,
                aes(x = attributable_cases, y = group, fill = group)) +
            geom_col(alpha = 0.85, width = 0.6) +
            geom_errorbar(aes(xmin = attributable_cases_lo, xmax = attributable_cases_hi),
                width = 0.18, linewidth = 0.4)
        if (HAS_INNER_CI_BIOME) {
            p_biome_an <- p_biome_an +
                geom_linerange(aes(xmin = attributable_cases_lo_inner,
                                    xmax = attributable_cases_hi_inner),
                    linewidth = 1.8, color = "grey20")
        }
        p_biome_an <- p_biome_an +
            scale_fill_manual(values = BIOME_COLORS, guide = "none") +
            labs(
                x = "Attributable TB cases",
                y = NULL,
                title = "Attributable TB Cases by Biome",
                subtitle = sprintf("Total AN: %.0f [%.0f, %.0f] | 80%% (thick) and 95%% (thin) CI",
                    paf_global$attributable_cases,
                    paf_global$attributable_cases_lo,
                    paf_global$attributable_cases_hi)
            ) +
            theme_project(base_size = 11) +
            theme(
                plot.title = element_text(face = "bold"),
                plot.subtitle = element_text(color = "grey40", size = 9)
            )

        ggsave(file.path(plots_dir, "paf_by_biome_an.png"),
            p_biome_an, width = 8, height = 5, dpi = 300, bg = "white")

        cat("  Biome PAF forest plots saved\n")

        # Choropleth maps: PAF + AN on biome polygons
        cat("  Creating biome choropleth maps...\n")
        plot_paf_biome_map(
            paf_biome    = paf_biome,
            path_prefix  = file.path(plots_dir, "paf_biome_map"),
            title_suffix = sprintf(" (PM2.5 >%s, cf=%g)", THRESHOLD, COUNTERFACTUAL),
            formats      = "png"
        )
        cat("  Biome maps saved\n")
    }
}


# ==============================================================================
# 9. PAF BY IBGE MICROREGION / MESOREGION (optional)
# ==============================================================================
# Aggregating muni-level PAFs to coarser IBGE units (microregion ~558,
# mesoregion ~137 nationwide):
#
#   PAF_region = sum_{i in region} AN_i / sum_{i in region} Y_i
#              = sum_i (PAF_i * Y_i) / sum_i Y_i
#
# i.e. a CASE-weighted (Y-weighted) average of muni PAFs. It coincides with a
# population-weighted average only when TB rates are homogeneous across munis;
# in practice, case-weighting up-weights high-incidence munis (which is the
# right weighting for "attributable cases at stake"). The CI is the empirical
# 95% interval of the sum-of-AN MC distribution under the joint posterior of
# gamma -- so cross-muni covariance through shared coefficients is captured
# correctly. Implemented by passing `by_group` to attributable_paf_bam(),
# which aggregates AN draws within group via rowsum() before computing PAF.

if (BY_MICROREGION || BY_MESOREGION) {
    cat("\n--- Computing PAF by IBGE region ---\n")

    # IBGE muni-to-region lookup (geobr::lookup_muni returns the full
    # hierarchy: code_muni, code_micro/name_micro, code_meso/name_meso).
    .lookup_full <- geobr::lookup_muni(name_muni = "all") %>%
        as.data.frame() %>%
        dplyr::mutate(
            code_municip = as.numeric(floor(as.numeric(code_muni) / 10))
        )

    # Merge ONLY the region codes onto analysis_df (state cols already exist
    # in the panel and would collide as .x/.y).
    muni_lookup <- .lookup_full %>%
        dplyr::select(code_municip, code_micro, name_micro,
                      code_meso, name_meso)

    # Region-level display lookup (one row per region with display name +
    # state). Microregions and mesoregions never cross state boundaries in
    # IBGE's classification, so distinct() collapses cleanly.
    region_meta_micro <- .lookup_full %>%
        dplyr::distinct(code_micro, name_micro, abbrev_state, name_state)
    region_meta_meso  <- .lookup_full %>%
        dplyr::distinct(code_meso,  name_meso,  abbrev_state, name_state)

    # Merge codes onto the analysis panel and rebuild the cross-basis matrix
    # column (matrix-cols don't survive base::merge).
    analysis_df_geo <- merge(
        as.data.frame(analysis_df), muni_lookup,
        by = "code_municip", all.x = TRUE
    )
    n_no_region <- sum(is.na(analysis_df_geo$code_micro))
    if (n_no_region > 0) {
        cat(sprintf("  %d rows without IBGE region match (%.2f%%) -- excluded\n",
            n_no_region, 100 * n_no_region / nrow(analysis_df_geo)))
        analysis_df_geo <- analysis_df_geo[!is.na(analysis_df_geo$code_micro), ]
    }
    lag_mat_geo <- as.matrix(analysis_df_geo[, lag_varnames, drop = FALSE])
    analysis_df_geo[[dl_prefix]] <- I(lag_mat_geo %*% lag_basis)

    # Cache state polygons for overlay
    states_sf <- geobr::read_state(year = 2020, showProgress = FALSE)

    # ---- Inline helper: compute + plot for one region level ----
    .compute_region_paf <- function(level_label,
                                     code_col, name_col,
                                     read_sf_fn, plot_label,
                                     region_meta) {
        cat(sprintf("\n  --- %s level ---\n", plot_label))

        paf_r <- attributable_paf_bam(
            model          = model,
            data           = analysis_df_geo,
            lag_varnames   = lag_varnames,
            lag_basis      = lag_basis,
            dl_prefix      = dl_prefix,
            counterfactual = COUNTERFACTUAL,
            cf_type        = CF_TYPE,
            n_draws        = N_DRAWS,
            seed           = SEED,
            by_group       = code_col,
            vcov_override  = conley_vcov,
            ci_level       = CI_LEVEL
        )
        # paf_r$group is the region code (as character). Attach display
        # name + state from the precomputed region_meta lookup.
        disp <- region_meta %>%
            dplyr::mutate(group_chr = as.character(.data[[code_col]]))
        paf_r <- paf_r %>%
            dplyr::left_join(disp, by = c("group" = "group_chr")) %>%
            dplyr::mutate(!!code_col := as.numeric(group))

        cat(sprintf("    %d %ss with PAF results | %d significant (lo > 0)\n",
            nrow(paf_r), plot_label,
            sum(paf_r$significant, na.rm = TRUE)))
        cat(sprintf("    PAF range: [%.2f%%, %.2f%%]\n",
            min(paf_r$paf, na.rm = TRUE), max(paf_r$paf, na.rm = TRUE)))
        cat(sprintf("    AN  range: [%.1f, %.1f]\n",
            min(paf_r$attributable_cases, na.rm = TRUE),
            max(paf_r$attributable_cases, na.rm = TRUE)))

        saveRDS(paf_r,
            file.path(results_dir, sprintf("paf_by_%s.rds", level_label)))
        write.csv(paf_r,
            file.path(results_dir, sprintf("paf_by_%s.csv", level_label)),
            row.names = FALSE)

        # Choropleth maps (PAF + AN, side-by-side) ------------------------
        # geobr writes its gpkg cache to tempdir() with resume=TRUE; a
        # corrupted partial download makes read_*_region() emit
        # "File cached locally seems to be corrupted" and return NULL.
        # Detect that and skip maps with a clear pointer rather than letting
        # `NULL[[col]] <- ...` silently coerce to a list and blow up in
        # left_join downstream.
        region_sf <- read_sf_fn(year = 2010, simplified = TRUE,
                                showProgress = FALSE)
        if (is.null(region_sf) || !inherits(region_sf, "sf")) {
            warning(sprintf(
                "geobr::%s returned NULL (corrupted cache). Skipping %s maps. ",
                deparse(substitute(read_sf_fn)), plot_label),
                "Fix: in R, run  unlink(list.files(tempdir(), ",
                "pattern='\\\\.gpkg$', full.names=TRUE, recursive=TRUE))  ",
                "or restart your R session, then re-run this script.")
            return(invisible(paf_r))
        }
        # geobr returns code as character; coerce for join
        region_sf[[code_col]] <- as.numeric(region_sf[[code_col]])
        map_df <- region_sf %>%
            dplyr::left_join(paf_r, by = code_col)
        has_data <- !is.na(map_df$paf) & map_df$paf != 0

        p_paf <- ggplot(map_df) +
            geom_sf(aes(fill = ifelse(has_data, paf, NA)),
                color = "white", linewidth = 0.05) +
            geom_sf(data = states_sf, fill = NA, color = "grey30",
                linewidth = 0.3) +
            scale_fill_viridis_c(name = "PAF (%)", option = "inferno",
                direction = -1, na.value = "grey90") +
            labs(
                title = sprintf("PAF by %s (PM2.5 > %d, cf = %g)",
                    plot_label, THRESHOLD, COUNTERFACTUAL),
                subtitle = sprintf(
                    "Case-weighted aggregate of muni AN over Y; %d %ss; grey = no exceedance / no data",
                    nrow(paf_r), plot_label)
            ) +
            theme_void(base_size = 10) +
            theme(
                plot.title    = element_text(face = "bold", hjust = 0.5,
                                              size = 11),
                plot.subtitle = element_text(hjust = 0.5, color = "grey40",
                                              size = 8),
                legend.position    = "right",
                legend.key.height  = unit(1.2, "cm"),
                plot.background    = element_rect(fill = "white",
                                                   color = NA)
            )
        ggsave(file.path(plots_dir,
                sprintf("paf_%s_map_paf.png", level_label)),
            p_paf, width = 9, height = 8, dpi = 200, bg = "white")

        p_an <- ggplot(map_df) +
            geom_sf(aes(fill = ifelse(has_data, attributable_cases, NA)),
                color = "white", linewidth = 0.05) +
            geom_sf(data = states_sf, fill = NA, color = "grey30",
                linewidth = 0.3) +
            scale_fill_viridis_c(name = "Attributable\ncases",
                option = "magma", direction = -1, na.value = "grey90") +
            labs(
                title = sprintf("Attributable TB Cases by %s (PM2.5 > %d, cf = %g)",
                    plot_label, THRESHOLD, COUNTERFACTUAL),
                subtitle = sprintf(
                    "Sum of AN over munis within each %s; grey = no exceedance / no data",
                    plot_label)
            ) +
            theme_void(base_size = 10) +
            theme(
                plot.title    = element_text(face = "bold", hjust = 0.5,
                                              size = 11),
                plot.subtitle = element_text(hjust = 0.5, color = "grey40",
                                              size = 8),
                legend.position    = "right",
                legend.key.height  = unit(1.2, "cm"),
                plot.background    = element_rect(fill = "white",
                                                   color = NA)
            )
        ggsave(file.path(plots_dir,
                sprintf("paf_%s_map_an.png", level_label)),
            p_an, width = 9, height = 8, dpi = 200, bg = "white")

        # Top-N forest plot by attributable cases -------------------------
        n_show <- min(TOPN_REGION, nrow(paf_r))
        top_df <- paf_r %>%
            dplyr::filter(!is.na(attributable_cases)) %>%
            dplyr::arrange(dplyr::desc(attributable_cases)) %>%
            dplyr::slice_head(n = n_show) %>%
            dplyr::mutate(
                disp_label = sprintf("%s (%s)",
                    .data[[name_col]], abbrev_state),
                disp_label = factor(disp_label, levels = rev(disp_label))
            )

        has_inner_top <- "paf_lo_inner" %in% names(top_df)

        p_top <- ggplot(top_df, aes(x = paf, y = disp_label)) +
            geom_vline(xintercept = 0, linetype = "dashed",
                color = "grey50") +
            geom_errorbar(aes(xmin = paf_lo, xmax = paf_hi),
                color = COLOR_PRIMARY, width = 0.18, linewidth = 0.3,
                orientation = "y")
        if (has_inner_top) {
            p_top <- p_top +
                geom_linerange(aes(xmin = paf_lo_inner, xmax = paf_hi_inner),
                    color = COLOR_PRIMARY, linewidth = 1.4)
        }
        p_top <- p_top +
            geom_point(color = COLOR_PRIMARY, size = 2.0) +
            geom_text(aes(label = sprintf("AN = %.0f", attributable_cases)),
                hjust = -0.15, size = 2.8, color = "grey25") +
            scale_x_continuous(expand = expansion(mult = c(0.05, 0.25))) +
            labs(
                x = "PAF (%)", y = NULL,
                title = sprintf("Top %d %ss by attributable TB cases",
                    n_show, plot_label),
                subtitle = sprintf(
                    "PM2.5 > %d | cf = %g | %d MC draws | 80%% (thick) and 95%% (thin) CI",
                    THRESHOLD, COUNTERFACTUAL, N_DRAWS)
            ) +
            theme_project(base_size = 10) +
            theme(
                plot.title       = element_text(face = "bold"),
                plot.subtitle    = element_text(color = "grey40",
                                                  size = 9),
                panel.grid.major.y = element_blank(),
                panel.grid.minor   = element_blank(),
                plot.background    = element_rect(fill = "white",
                                                   color = NA)
            )
        ggsave(file.path(plots_dir,
                sprintf("paf_%s_top%d_forest.png", level_label, n_show)),
            p_top, width = 9, height = max(5, n_show * 0.22),
            dpi = 200, bg = "white")

        cat(sprintf("    Maps + top-%d forest plot saved\n", n_show))
        invisible(paf_r)
    }

    if (BY_MICROREGION) {
        paf_micro <- .compute_region_paf(
            level_label = "microregion",
            code_col    = "code_micro",
            name_col    = "name_micro",
            read_sf_fn  = geobr::read_micro_region,
            plot_label  = "microregion",
            region_meta = region_meta_micro
        )
    }

    if (BY_MESOREGION) {
        paf_meso <- .compute_region_paf(
            level_label = "mesoregion",
            code_col    = "code_meso",
            name_col    = "name_meso",
            read_sf_fn  = geobr::read_meso_region,
            plot_label  = "mesoregion",
            region_meta = region_meta_meso
        )
    }
}


# ==============================================================================
# DONE
# ==============================================================================

cat("\n==============================================================\n")
cat("PAF COMPUTATION COMPLETE\n")
cat(sprintf("  National PAF (case-weighted):     %.2f%% [%.2f%%, %.2f%%]\n",
    paf_global$paf, paf_global$paf_lo, paf_global$paf_hi))
cat(sprintf("  AFe (cases in exposed muni-months): %.2f%% [%.2f%%, %.2f%%]\n",
    paf_global$paf_exposed, paf_global$paf_exposed_lo, paf_global$paf_exposed_hi))
cat(sprintf("  AFe (cases in ever-exposed munis):  %.2f%% [%.2f%%, %.2f%%]\n",
    paf_global$paf_exposed_muni_ever,
    paf_global$paf_exposed_muni_ever_lo,
    paf_global$paf_exposed_muni_ever_hi))
if (exists("paf_muni")) {
    exposed_m <- paf_muni$paf > 0 & !is.na(paf_muni$paf)
    cat(sprintf("  Unweighted mean PAF (all):        %.2f%%\n",
        mean(paf_muni$paf, na.rm = TRUE)))
    cat(sprintf("  Unweighted mean PAF (exposed):    %.2f%%\n",
        mean(paf_muni$paf[exposed_m], na.rm = TRUE)))
}
cat(sprintf("  Results: %s\n", results_dir))
cat(sprintf("  Plots:   %s\n", plots_dir))
cat("==============================================================\n")
