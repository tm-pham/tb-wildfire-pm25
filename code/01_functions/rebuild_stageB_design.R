# ==============================================================================
# Rebuild the Stage B design of a finished penalized-DLM run (no refit)
# ==============================================================================
#
# Rebuilds the analysis data exactly as run_spline_threshold_penalized.R does
# (same cleaning, same exceedance P-spline block, same climate ns cross-bases),
# joins mu from the run's diagnostics_stageB.rds, and returns a bam-like object
# (m2) carrying the pieces vcov_conley_bam() and its partial-out helpers read
# (model frame, y, fitted, working / prior weights, family, terms). Aborts if
# the rebuilt design x saved coefficients does not reproduce log(fitted).
#
# Used by the post-hoc inference scripts in 03_diagnostics/ (SCPC). The older
# recompute_conley_partial_out.R and conley_cutoff_diagnostic.R carry inline
# copies of the same code.
# ==============================================================================

#' @param run_dir Run folder (contains models/ and results/).
#' @param ns_intercept Climate ns basis intercept the run was fitted with
#'   (FALSE before 2026-11-22, TRUE after).
#' @param threshold,min_lag,max_lag,lag_k,temp_lag_df,precip_lag_df Stage B spec.
#' @param extra_cols Extra panel columns to keep in dat.
#' @return list(dat, m2, model, pl_B, eta_dev)
rebuild_stageB_design <- function(run_dir, ns_intercept, threshold = 25,
                                  min_lag = 1, max_lag = 24, lag_k = 8,
                                  temp_lag_df = 3, precip_lag_df = 3,
                                  extra_cols = c("abbrev_state"), verbose = TRUE) {
    outcome <- "total_cases"
    model <- readRDS(file.path(run_dir, "models", "stageB_exceedance_climate.rds"))
    diag_df <- readRDS(file.path(run_dir, "results", "diagnostics_stageB.rds"))

    analysis_data <- readRDS(file.path(DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA)) %>%
        dplyr::filter(date_month >= START_DATE & date_month <= END_DATE)
    analysis_df <- clean_panel_data(
        data = analysis_data, min_population = 1000, max_zero_frac = 1.0,
        min_pm25_coverage = 0.5, max_lag = 24, require_full_panel = TRUE,
        analysis_start_year = 2003
    )$data
    rm(analysis_data); invisible(gc())
    analysis_df <- prepare_bam_factors(analysis_df)
    analysis_df <- add_pandemic_phase(analysis_df)

    exceed_vars <- paste0("pm25_exceed", threshold, "_dist_lag", 1:max_lag, "mo")
    temp_vars <- paste0("avg_temp_mean_lag", 1:max_lag, "mo")
    precip_vars <- paste0("avg_precip_mean_lag", 1:max_lag, "mo")
    keep <- c(outcome, "population", "code_municip", "state_year", "state_month",
              "state_pandemic_phase", "prop_geneXpert", "date_month", "lat", "lon",
              extra_cols, exceed_vars, temp_vars, precip_vars)
    analysis_df <- as.data.frame(analysis_df[, unique(keep)])
    invisible(gc())

    pl_B <- create_penalized_lag_block(analysis_df, exceed_vars, k = lag_k,
                                       lag_range = c(min_lag, max_lag),
                                       prefix = "dl_mat", verbose = FALSE)
    cb_temp <- create_spline_crossbasis(pl_B$data, temp_vars, lag_df = temp_lag_df,
                                        lag_range = c(min_lag, max_lag), prefix = "temp_cb",
                                        intercept = ns_intercept, verbose = FALSE)
    cb_precip <- create_spline_crossbasis(cb_temp$data, precip_vars, lag_df = precip_lag_df,
                                          lag_range = c(min_lag, max_lag), prefix = "precip_cb",
                                          intercept = ns_intercept, verbose = FALSE)
    dat <- cb_precip$data
    dat[c(exceed_vars, temp_vars, precip_vars)] <- NULL
    rm(analysis_df)
    cb_temp$data <- NULL
    cb_precip$data <- NULL
    pl_B$data <- NULL
    invisible(gc())

    model_vars <- c(outcome, "population", "code_municip", "state_year", "state_month",
                    "state_pandemic_phase", "prop_geneXpert",
                    cb_temp$cb_names, cb_precip$cb_names)
    ok <- stats::complete.cases(dat[, model_vars]) & stats::complete.cases(dat$dl_mat)
    dat <- dat[ok, ]
    rownames(dat) <- NULL

    idx <- match(paste(dat$code_municip, dat$date_month),
                 paste(diag_df$code_municip, diag_df$date_month))
    stopifnot(!anyNA(idx), nrow(dat) == nrow(diag_df), !anyDuplicated(idx))
    mu <- diag_df$fitted[idx]
    y <- dat[[outcome]]
    stopifnot(max(abs((y - mu) - diag_df$resid_response[idx])) < 1e-6)

    b <- coef(model)
    fac_coef <- function(term, v) {
        out <- b[paste0(term, as.character(v))]
        out[is.na(out)] <- 0 # reference / aliased level
        unname(out)
    }
    eta <- drop(dat$dl_mat %*% b[paste0("dl_mat", 1:lag_k)]) +
        drop(as.matrix(dat[, cb_temp$cb_names]) %*% b[cb_temp$cb_names]) +
        drop(as.matrix(dat[, cb_precip$cb_names]) %*% b[cb_precip$cb_names]) +
        dat$prop_geneXpert * b[["prop_geneXpert"]] +
        fac_coef("state_pandemic_phase", dat$state_pandemic_phase) +
        fac_coef("code_municip", dat$code_municip) +
        fac_coef("state_year", dat$state_year) +
        fac_coef("state_month", dat$state_month) +
        log(dat$population)
    eta_dev <- max(abs(eta - log(mu)))
    if (verbose) cat(sprintf("Rebuild check: %d rows, max |eta_rebuilt - log(fitted)| = %.2e\n",
                             nrow(dat), eta_dev))
    if (eta_dev > 1e-4) {
        stop("Rebuilt design does not reproduce the fit (panel or cleaning changed ",
             "since the run, or wrong ns_intercept?).")
    }

    mf <- data.frame(total_cases = y)
    mf$dl_mat <- dat$dl_mat
    for (v in c(cb_temp$cb_names, cb_precip$cb_names, "prop_geneXpert",
                "state_pandemic_phase", "code_municip", "state_year", "state_month")) {
        mf[[v]] <- dat[[v]]
    }
    rownames(mf) <- seq_len(nrow(mf))
    m2 <- model
    m2$model <- mf
    m2$y <- y
    m2$fitted.values <- mu
    m2$linear.predictors <- log(mu)
    m2$weights <- mu # Poisson log-link working weights
    m2$prior.weights <- rep(1, length(y))
    m2$family <- poisson(link = "log") # slimmed family has an emptied environment
    m2$terms <- stats::terms(stats::as.formula(paste(
        "total_cases ~ 0 + dl_mat +", paste(names(mf)[-(1:2)], collapse = " + "))))

    list(dat = dat, m2 = m2, model = model, pl_B = pl_B, eta_dev = eta_dev)
}
