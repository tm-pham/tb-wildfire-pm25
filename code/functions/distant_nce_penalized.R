# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Distant negative-control-exposure (NCE) helpers for the PENALIZED DLM
# ------------------------------------------------------------------------------
# Description:
# Companion to distant_nce_random.R, but for the penalized spline DLM
# (mgcv::bam, paraPen) rather than the collapsed-lag fepois model.
#
# Design: SUBSTITUTION / placebo. The real exposure is REPLACED by a distant
# donor municipality's exposure history (no local term in the model); the donor
# lag-response should be null. This matches the placebo framing of the 1,000-
# draw permutation test in run_distant_random_nce.R (design = "substitution").
#
# Three pieces:
#   1. make_distant_lag_varnames() - derive `rnce_*` donor column names.
#   2. attach_distant_lag_block()  - borrow a donor's FULL lag1..N exceedance
#      columns at the same date (multi-column analogue of
#      attach_distant_exposure()). The random pairing itself is built with
#      generate_random_distant_pairs() / high_coverage_munis() from
#      distant_nce_random.R (geometry-only, exposure-agnostic, reused as-is).
#   3. fit_substitution_nce_penalized() - fit the headline penalized DLM on a
#      SINGLE exposure block (the donor's), with Conley HAC, returning the
#      placebo lag-response + cumulative effect. Pass the real lag vars instead
#      to reproduce the headline fit.
#
# Engine note: bam(method = "fREML"), NO discrete = TRUE (project rule -- the
# DLM fits do not use discrete; reach for more memory instead).
# ==============================================================================


# ==============================================================================
# 1. DISTANT LAG-VARIABLE NAMES
# ==============================================================================

#' Derive distant (NCE) lag-variable names from the local ones.
#'
#' Prefixes each local lag-variable name with `prefix` so the borrowed donor
#' columns never collide with the panel's own lag columns (including any
#' pre-built `*_distant_*` columns from 03_create_distant_pairs.R).
#'
#' @param local_lag_vars Character vector of local lag-variable names.
#' @param prefix Character. Prefix for the distant names (default "rnce_",
#'   for "randomization NCE").
#' @return Character vector, same length as `local_lag_vars`.
#' @export
make_distant_lag_varnames <- function(local_lag_vars, prefix = "rnce_") {
  paste0(prefix, local_lag_vars)
}


# ==============================================================================
# 2. ATTACH THE DONOR'S FULL LAG BLOCK
# ==============================================================================

#' Attach a donor municipality's full exceedance lag block to the panel.
#'
#' Multi-column analogue of `attach_distant_exposure()`. Self-joins on
#' (code_municip_distant, date_month) to pull each municipality's donor's
#' values of EVERY column in `local_lag_vars` at the same date, written into the
#' parallel `distant_lag_vars` columns.
#'
#' @param panel data.frame / data.table with `code_municip`, `date_month`, and
#'   all of `local_lag_vars`.
#' @param pair_table data.table with `code_municip` -> `code_municip_distant`
#'   mapping (from `generate_random_distant_pairs()`).
#' @param local_lag_vars Character vector of local lag-variable column names.
#' @param distant_lag_vars Character vector of names for the new donor columns
#'   (same length / order as `local_lag_vars`). Default: derived via
#'   `make_distant_lag_varnames()`.
#' @return A data.table copy of `panel` with `code_municip_distant` and the
#'   `distant_lag_vars` columns added/overwritten. Rows whose donor has no value
#'   at that date carry NA in the distant columns (dropped by the fit's
#'   na.action downstream).
#' @export
attach_distant_lag_block <- function(panel, pair_table, local_lag_vars,
                                     distant_lag_vars = NULL) {
  if (is.null(distant_lag_vars)) {
    distant_lag_vars <- make_distant_lag_varnames(local_lag_vars)
  }
  stopifnot(
    all(local_lag_vars %in% names(panel)),
    all(c("code_municip", "code_municip_distant") %in% names(pair_table)),
    length(distant_lag_vars) == length(local_lag_vars)
  )

  out <- data.table::as.data.table(panel)

  # Match the pair-table key types to the panel's code_municip type so the
  # joins don't fail with "Incompatible join types" (mirrors
  # attach_distant_exposure()).
  panel_code_class <- class(out$code_municip)[1]
  cast_fun <- switch(panel_code_class,
    "character" = as.character,
    "integer"   = as.integer,
    "numeric"   = as.numeric,
    "double"    = as.numeric,
    as.character
  )
  pt <- data.table::as.data.table(pair_table)[
    , .(code_municip         = cast_fun(code_municip),
        code_municip_distant = cast_fun(code_municip_distant))
  ]

  # Drop any pre-existing version of these columns to keep the join clean.
  drop <- intersect(c("code_municip_distant", distant_lag_vars), names(out))
  if (length(drop) > 0L) out[, (drop) := NULL]

  out <- merge(out, pt, by = "code_municip", all.x = TRUE, sort = FALSE)

  # Donor's lag block, keyed by (donor muni, date_month). Renaming
  # code_municip -> code_municip_distant lets the merge below pull the
  # DONOR's series onto each municipality's rows.
  slice <- data.table::as.data.table(panel)[
    , c("code_municip", "date_month", local_lag_vars), with = FALSE
  ]
  slice[, code_municip := cast_fun(code_municip)]
  data.table::setnames(slice, "code_municip", "code_municip_distant")
  data.table::setnames(slice, local_lag_vars, distant_lag_vars)

  out <- merge(out, slice, by = c("code_municip_distant", "date_month"),
               all.x = TRUE, sort = FALSE)
  out[]
}


# ==============================================================================
# 3. PENALIZED PLACEBO FIT (donor exposure substituted for the real one)
# ==============================================================================

#' Fit the headline penalized DLM with a single exposure block.
#'
#' Substitution / placebo negative-control design: the real exposure is REPLACED
#' by `exposure_lag_vars` (e.g. a random distant donor's exceedance history) and
#' nothing else changes. Builds one penalized P-spline distributed-lag block
#' (`dl_exp`), optional unpenalized climate cross-bases, fits bam(fREML) with
#' municipality / state-year / state-month fixed effects and a log-population
#' offset, computes the bespoke Conley HAC vcov for the exposure block, and
#' returns its lag-response + cumulative effect. Pass the real lag vars to
#' reproduce the headline fit; pass donor lag vars for the placebo.
#'
#' @param data data.frame carrying `exposure_lag_vars`, the fixed-effect factor
#'   columns, `population`, `lat`, `lon`, and (if used) the climate lag columns.
#' @param exposure_lag_vars Character vector of the exposure lag-variable column
#'   names (the donor's columns for the placebo).
#' @param temp_lag_vars,precip_lag_vars Character vectors of climate lag columns,
#'   or NULL to omit climate adjustment.
#' @param additional_covars Character vector of extra parametric covariate terms.
#' @param fe_terms Character vector of fixed-effect factor columns.
#' @param lag_range Length-2 integer c(min_lag, max_lag), or NULL for all lags.
#' @param exposure_k P-spline basis dimension for the exposure lag block.
#' @param temp_lag_df,precip_lag_df Natural-spline df for the climate cross-bases.
#' @param outcome_var Character outcome column (default "total_cases").
#' @param conley_cutoff Conley spatial cutoff in km, or NULL for the bam default.
#' @param scale_per Effects reported per `scale_per` additional high-exposure days.
#' @param lat,lon Coordinate column names.
#' @param family GLM family (default Poisson log-link).
#' @param pop_weights Optional observation weights, or NULL.
#' @param nthreads bam thread count.
#' @param verbose Logical; passes trace through to the basis builders / bam.
#' @return A list with the fitted `model` (NOT slimmed), `working_data`, the
#'   `pl` exposure basis block, `cb_temp` / `cb_precip` climate blocks (NULL if
#'   omitted), `has_climate`, the `curve` lag-response data.frame (with a
#'   "cumulative" attribute), `cum`, the per-month `avg`, `edf`, `n_obs`,
#'   `elapsed_min`, the Conley vcov `conley`, and `conley_applied`.
#' @export
fit_substitution_nce_penalized <- function(data,
                                           exposure_lag_vars,
                                           temp_lag_vars     = NULL,
                                           precip_lag_vars   = NULL,
                                           additional_covars = character(0),
                                           fe_terms          = c("code_municip",
                                                                 "state_year",
                                                                 "state_month"),
                                           lag_range         = NULL,
                                           exposure_k        = 8,
                                           temp_lag_df       = 3,
                                           precip_lag_df     = 3,
                                           outcome_var       = "total_cases",
                                           conley_cutoff     = 300,
                                           scale_per         = 14,
                                           lat = "lat", lon = "lon",
                                           family            = stats::poisson(link = "log"),
                                           pop_weights       = NULL,
                                           nthreads          = 1,
                                           verbose           = TRUE) {

  # data.table matrix-column assignment in create_penalized_lag_block() is
  # finicky; fit on a plain data.frame.
  data <- as.data.frame(data)
  stopifnot(all(exposure_lag_vars %in% names(data)))

  # --- 1. Exposure penalized lag block (donor's series for the placebo) ---
  pl <- create_penalized_lag_block(
    data = data, lag_varnames = exposure_lag_vars, k = exposure_k,
    lag_range = lag_range, prefix = "dl_exp", verbose = verbose
  )
  work <- pl$data

  # --- 2. Climate cross-bases (unpenalized natural spline), optional ---
  cb_temp <- NULL; cb_precip <- NULL; climate_covars <- character(0)
  has_climate <- !is.null(temp_lag_vars) && !is.null(precip_lag_vars) &&
    all(temp_lag_vars   %in% names(work)) &&
    all(precip_lag_vars %in% names(work))
  if (has_climate) {
    cb_temp <- create_spline_crossbasis(
      data = work, lag_varnames = temp_lag_vars, lag_df = temp_lag_df,
      lag_range = lag_range, prefix = "temp_cb", verbose = verbose
    )
    cb_precip <- create_spline_crossbasis(
      data = cb_temp$data, lag_varnames = precip_lag_vars, lag_df = precip_lag_df,
      lag_range = lag_range, prefix = "precip_cb", verbose = verbose
    )
    work <- cb_precip$data
    climate_covars <- c(cb_temp$cb_names, cb_precip$cb_names)
  }

  # --- 3. Formula + paraPen ---
  # Leading "0 + dl_exp" drops the global intercept (the FE factors absorb it),
  # matching the headline penalized DLM.
  rhs <- c("0 + dl_exp", climate_covars, additional_covars, fe_terms)
  fml <- stats::as.formula(sprintf(
    "%s ~ %s + offset(log(population))",
    outcome_var, paste(rhs, collapse = " + ")
  ))
  paraPen <- list(dl_exp = list(as.matrix(pl$penalty_S)))

  # --- 4. Fit (bam fREML, NO discrete -- project rule) ---
  t0 <- Sys.time()
  bam_args <- list(
    formula  = fml,
    data     = work,
    family   = family,
    method   = "fREML",
    nthreads = nthreads,
    drop.unused.levels = TRUE,
    control  = mgcv::gam.control(trace = verbose),
    paraPen  = paraPen
  )
  if (!is.null(pop_weights)) bam_args$weights <- pop_weights
  model <- do.call(mgcv::bam, bam_args)
  elapsed_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  attr(model, "elapsed_min") <- elapsed_min

  # --- 5. Conley HAC vcov for the exposure block ---
  conley <- NULL
  if (!is.null(conley_cutoff)) {
    conley <- vcov_conley_bam(
      model = model, data = work, cutoff = conley_cutoff,
      dl_prefix = "dl_exp", lat = lat, lon = lon, verbose = verbose
    )
    attr(model, "vcov_type") <- sprintf("Conley spatial HAC (cutoff = %g km)", conley_cutoff)
  } else {
    attr(model, "vcov_type") <- "bam default (Bayesian posterior)"
  }

  # --- 6. Lag-response + cumulative effect ---
  curve <- extract_lag_response_bam(
    model = model, lag_basis = pl$lag_basis, dl_prefix = "dl_exp",
    lag_positions = pl$lag_positions, scale_per = scale_per,
    vcov_override = conley
  )
  cum <- attr(curve, "cumulative")
  edf <- sum(model$edf[grepl("^dl_exp(\\.|$)", names(stats::coef(model)))])

  list(
    model          = model,
    working_data   = work,
    pl             = pl,
    cb_temp        = cb_temp,
    cb_precip      = cb_precip,
    has_climate    = has_climate,
    curve          = curve,
    cum            = cum,
    avg            = avg_from_cumulative(cum, nrow(curve)),
    edf            = edf,
    n_obs          = as.integer(stats::nobs(model)),
    elapsed_min    = elapsed_min,
    conley         = conley,
    conley_applied = !is.null(conley_cutoff)
  )
}
