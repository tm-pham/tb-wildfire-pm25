# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Population Attributable Fraction (PAF) for penalized spline DLM (bam)
# ------------------------------------------------------------------------------
# Description:
# Computes the backward population attributable fraction (PAF) via
# G-computation for a Poisson panel model with a penalized distributed-lag
# exposure block, fitted via mgcv::bam().
#
# Conceptual framework:
#   Gasparrini A, Leone M. Attributable risk from distributed lag models.
#   BMC Medical Research Methodology 2014; 14:55.
#   https://doi.org/10.1186/1471-2288-14-55
#
# This implementation adapts their framework — backward attributable fraction
# via a counterfactual formulation with Monte Carlo confidence intervals — to
# a municipality-month panel Poisson model with:
#   - Penalized P-spline distributed lag (mgcv::bam with paraPen)
#   - Fixed effects for municipality, state x year, state x month
#   - Population offset
#
# The algebra is identical to Gasparrini & Leone (2014):
#   PAF = sum(mu_obs - mu_cf) / sum(mu_obs)
# where mu_obs = E[Y | X_observed] and mu_cf = E[Y | X_counterfactual].
# Only the estimation backend (GAM with paraPen vs GLM) and variance
# structure (Bayesian posterior or Conley spatial HAC vs MLE) differ.
#
# Monte Carlo CIs:
#   Draw gamma_k ~ MVN(gamma_hat, V_gamma) for the K basis coefficients,
#   then reweight predictions using the Poisson log-link identity:
#     mu_k = mu_hat * exp(Z %*% (gamma_k - gamma_hat))
#   This avoids re-calling predict() on each draw. Empirical quantiles of
#   the PAF draws give the CI (Gasparrini & Leone 2014, Section 2.3).
# ==============================================================================


#' Compute PAF for a penalized spline DLM fitted via bam().
#'
#' @param model  Fitted bam()/gam() model. May be slimmed via
#'   \code{slim_bam_model()} as long as \code{predict(model, newdata)} works.
#' @param data   Analysis panel data frame. Must contain the raw lag columns
#'   (\code{lag_varnames}), fixed-effect columns, climate covariates, and
#'   \code{population} (for the offset).
#' @param lag_varnames Character vector of raw distributed-lag column names,
#'   ordered and aligned to the rows of \code{lag_basis}. If NULL (default),
#'   pulled from \code{attr(model, "lag_varnames")} (set by the bam fit
#'   helper in \code{spline_DLM_bam.R}).
#' @param lag_basis  L x K basis matrix B from
#'   \code{create_penalized_lag_block()$lag_basis}. If NULL (default),
#'   pulled from \code{attr(model, "lag_basis")}. When supplied explicitly,
#'   it must match the model's stored basis (asserted via \code{all.equal})
#'   — otherwise \code{Z = lag_mat \%*\% B} would be inconsistent with the
#'   coefficients \code{gamma_hat} and silently produce wrong PAFs.
#' @param dl_prefix  Name of the matrix column in the model formula (default
#'   \code{"dl_mat"}).
#' @param counterfactual  Numeric. The counterfactual exposure level. For
#'   \code{cf_type = "cap"}, exposures above this are truncated; for
#'   \code{cf_type = "set"}, all lags are set to this value. Default 0
#'   (eliminate all exceedance).
#' @param cf_type  Either \code{"cap"} (min(observed, counterfactual)) or
#'   \code{"set"} (set all to counterfactual). Default \code{"cap"}.
#' @param n_draws  Number of Monte Carlo draws from the posterior distribution
#'   of the basis coefficients. Default 2000.
#' @param seed  Random seed for reproducibility.
#' @param by_year  Logical. If TRUE, compute PAFs separately for each
#'   calendar year in the data. Default FALSE (global PAF). Note that with
#'   \code{by_year = TRUE}, \code{attributable_cases} is the count
#'   attributable in that calendar year only (not cumulative); with
#'   \code{by_year = FALSE} it is the count over the full panel period.
#' @param year_var  Column name used to extract year (default
#'   \code{"date_month"}; year is extracted via \code{lubridate::year()}).
#' @param vcov_override  Optional K x K variance-covariance matrix for the
#'   basis coefficients (e.g., Conley spatial HAC). If NULL, uses
#'   \code{vcov(model)} (Bayesian posterior).
#' @param ci_level  Confidence level for the empirical CIs. Default 0.95.
#'   The CIs propagate uncertainty in \code{gamma} only; observed cases
#'   \code{Y_i} are treated as fixed (the "plug-in" backward-AF convention).
#'   The reported CI is therefore \code{CI[E[AN | Y_obs, gamma]]}, not a
#'   predictive interval on \code{AN}.
#' @param ci_level_inner  Optional second (inner) confidence level. When
#'   non-NULL, the returned tibble carries additional columns
#'   \code{paf_lo_inner / paf_hi_inner},
#'   \code{paf_exposed_lo_inner / paf_exposed_hi_inner},
#'   \code{paf_exposed_muni_ever_lo_inner / paf_exposed_muni_ever_hi_inner},
#'   and \code{attributable_cases_lo_inner / attributable_cases_hi_inner}
#'   computed at this level. Used by forest plots that draw an inner thick
#'   bar (e.g. 80%) inside thinner outer whiskers (e.g. 95%). Default 0.80.
#'
#'   Two flavours of "exposed" PAF are returned:
#'   \itemize{
#'     \item \code{paf_exposed} — denominator is observed cases summed only
#'       over rows whose 24-month lagged exposure profile differs from the
#'       counterfactual (row-level / lag-window definition; smaller
#'       denominator, larger PAF).
#'     \item \code{paf_exposed_muni_ever} — denominator is observed cases
#'       summed over all rows from any municipality that has at least one
#'       exposed row anywhere in the panel (broader muni-level definition;
#'       larger denominator, smaller PAF).
#'   }
#'   The numerator (\code{attributable_cases}) is identical across all three
#'   PAF flavours; only the denominator changes.
#'   See \code{@section Plain-English interpretation} below for the
#'   natural-language framing of each flavour.
#' @param outcome_var  Name of the outcome column in data (default
#'   \code{"total_cases"}).
#'
#' @return A tibble with one row per year (if \code{by_year = TRUE}) or one
#'   row (global). The \code{significant} column flags PAF reliably greater
#'   than zero (\code{paf_lo > 0}) — a one-sided check appropriate for a
#'   harmful exposure under a cap-at-zero counterfactual. See Details for
#'   column descriptions.
#'
#' @references
#' Gasparrini A, Leone M. Attributable risk from distributed lag models.
#' BMC Medical Research Methodology 2014; 14:55.
#' \doi{10.1186/1471-2288-14-55}
#'
#' @section Plain-English interpretation:
#' Each PAF flavour answers a different question. They share the same
#' numerator (\code{attributable_cases}); only the denominator changes.
#'
#' \describe{
#'   \item{\code{paf}}{Of all TB cases in the group, what fraction is
#'     attributable to wildfire-PM2.5 exceedance exposure?}
#'   \item{\code{paf_exposed_muni_ever}}{Of TB cases occurring in
#'     municipalities that had at least one exceedance day anywhere in the
#'     panel, what fraction is attributable?}
#'   \item{\code{paf_exposed}}{Of TB cases occurring in muni-months whose
#'     preceding 24-month window contained at least one exceedance day,
#'     what fraction is attributable?}
#' }
#'
#' Under the project default \code{counterfactual = 0}, \code{cf_type =
#' "cap"}, and a 25 ug/m3 exceedance threshold (set upstream when building
#' \code{lag_varnames}), the \code{paf_exposed} question reads:
#' \emph{"Among muni-months that had at least one day above the 25 ug/m3
#' wildfire-PM2.5 threshold in any of the previous 1-24 months, what
#' fraction of observed TB cases is attributable to that exceedance
#' exposure?"}
#'
#' Because unexposed rows contribute zero to the numerator
#' (\eqn{af_i = 1 - \exp(-\Delta Z_i \gamma) = 0} when \eqn{Z_{obs,i} =
#' Z_{cf,i}}), the numerator is identical across all three flavours and
#' PAF rises monotonically as the denominator tightens
#' (\code{paf} \eqn{\le} \code{paf_exposed_muni_ever} \eqn{\le}
#' \code{paf_exposed}).
#'
#' @export
attributable_paf_bam <- function(model,
                                  data,
                                  lag_varnames   = NULL,
                                  lag_basis      = NULL,
                                  dl_prefix      = "dl_mat",
                                  counterfactual = 0,
                                  cf_type        = c("cap", "set"),
                                  n_draws        = 2000,
                                  seed           = 123,
                                  by_year        = FALSE,
                                  by_municipality = FALSE,
                                  by_group       = NULL,
                                  muni_var       = "code_municip",
                                  year_var       = "date_month",
                                  vcov_override  = NULL,
                                  ci_level       = 0.95,
                                  ci_level_inner = 0.80,
                                  outcome_var    = "total_cases") {

  cf_type <- match.arg(cf_type)

  # ---------------------------------------------------------------------------
  # Assertions
  # ---------------------------------------------------------------------------
  stopifnot(inherits(model, c("bam", "gam")))

  # Pull stored basis / lag_varnames from the model when not supplied.
  # spline_DLM_bam.R attaches both attributes after fit, and slim_bam_model()
  # preserves them.
  model_basis     <- attr(model, "lag_basis")
  model_varnames  <- attr(model, "lag_varnames")

  if (is.null(lag_basis)) {
    if (is.null(model_basis)) {
      stop("lag_basis not supplied and not stored on the model. ",
           "Either pass lag_basis explicitly, or refit using spline_DLM_bam.R ",
           "(which attaches it as an attribute).")
    }
    lag_basis <- model_basis
  } else if (!is.null(model_basis)) {
    eq <- isTRUE(all.equal(unname(as.matrix(lag_basis)),
                           unname(as.matrix(model_basis)),
                           check.attributes = FALSE))
    if (!eq) {
      stop("Supplied lag_basis does not match attr(model, 'lag_basis'). ",
           "Using a different basis than the one used at fit silently ",
           "produces wrong PAFs.")
    }
  }

  if (is.null(lag_varnames)) {
    if (is.null(model_varnames)) {
      stop("lag_varnames not supplied and not stored on the model.")
    }
    lag_varnames <- model_varnames
  } else if (!is.null(model_varnames) && !identical(lag_varnames, model_varnames)) {
    warning("Supplied lag_varnames differ from attr(model, 'lag_varnames'). ",
            "Using the supplied vector — verify the ordering matches the ",
            "rows of lag_basis.")
  }

  stopifnot(length(lag_varnames) == nrow(lag_basis))
  missing_lags <- setdiff(lag_varnames, names(data))
  if (length(missing_lags) > 0) {
    stop("Lag columns not found in data: ",
         paste(head(missing_lags, 5), collapse = ", "))
  }

  B <- lag_basis
  K <- ncol(B)

  # Identify basis coefficient names in the model
  gamma_names <- grep(paste0("^", dl_prefix), names(coef(model)), value = TRUE)
  if (length(gamma_names) == 0) {
    stop("No coefficients matching prefix '", dl_prefix, "' in model.")
  }
  stopifnot(length(gamma_names) == K)

  gamma_hat <- coef(model)[gamma_names]
  V_gamma   <- if (!is.null(vcov_override)) {
    vcov_override[gamma_names, gamma_names, drop = FALSE]
  } else {
    vcov(model)[gamma_names, gamma_names, drop = FALSE]
  }

  # ---------------------------------------------------------------------------
  # Coerce to data.frame (matrix columns behave unexpectedly in data.table)
  # ---------------------------------------------------------------------------
  data <- as.data.frame(data)

  # ---------------------------------------------------------------------------
  # Build observed cross-basis Z_obs and counterfactual Z_cf
  # ---------------------------------------------------------------------------
  lag_mat_obs <- as.matrix(data[, lag_varnames, drop = FALSE])
  Z_obs <- lag_mat_obs %*% B

  # Counterfactual lag matrix
  lag_mat_cf <- lag_mat_obs
  if (cf_type == "cap") {
    lag_mat_cf <- pmin(lag_mat_cf, counterfactual)
  } else {
    lag_mat_cf[] <- counterfactual
  }
  Z_cf <- lag_mat_cf %*% B

  # Data-based "exposed" indicator: rows whose observed lag profile differs
  # from the counterfactual profile in any lag position. This is a property
  # of the data and the counterfactual definition — not of the fitted gamma —
  # so it is stable across MC draws (unlike af_i > 0, which can flip sign
  # for draws where some basis coefficients are negative).
  exposed_row_obs <- rowSums(lag_mat_obs != lag_mat_cf, na.rm = TRUE) > 0

  # Broader "muni-ever-exposed" indicator: TRUE for ALL rows of any
  # municipality that has at least one exposed row anywhere in the panel.
  # Powers the alternative `paf_exposed_muni_ever` denominator (cases summed
  # over all rows from ever-exposed munis, not just the rows whose own
  # 24-month lag window is non-zero). Like exposed_row_obs, this is data-
  # based and stable across MC draws.
  muni_ids <- as.character(data[[muni_var]])
  muni_ever_exposed <- ave(as.integer(exposed_row_obs), muni_ids,
                           FUN = function(x) as.integer(any(x == 1L))) == 1L

  # Replace the dl_mat matrix column in data for predict()
  # Observed: ensure it's present (should be, but rebuild to be safe)
  data[[dl_prefix]] <- I(Z_obs)
  stopifnot(identical(dim(data[[dl_prefix]]), dim(Z_obs)))

  data_cf <- data
  data_cf[[dl_prefix]] <- I(Z_cf)
  stopifnot(identical(dim(data_cf[[dl_prefix]]), dim(Z_cf)))

  # ---------------------------------------------------------------------------
  # Compute mu_obs and the counterfactual ratio
  # ---------------------------------------------------------------------------
  # We avoid predict(model, newdata) entirely because slimmed bam models with
  # thousands of FE levels produce incorrect predictions (FE coefficients not
  # applied properly when the model frame is gone).
  #
  # Instead, we use the Poisson log-link structure directly:
  #   log(mu_obs) = Z_obs %*% gamma + (other terms including FE + offset)
  #   log(mu_cf)  = Z_cf  %*% gamma + (same other terms)
  # Therefore:
  #   mu_cf = mu_obs * exp((Z_cf - Z_obs) %*% gamma)
  #
  # The FE, climate, NO2, and offset cancel in the ratio — only the PM2.5
  # cross-basis matters. This is algebraically equivalent to the predict()
  # approach but numerically stable and doesn't require a working predict().
  #
  # For mu_obs, we use the OBSERVED case count Y_{it} as the best available
  # estimate of E[Y | X_observed]. This is the standard "plug-in" approach
  # for backward attributable fractions (Gasparrini & Leone 2014, eq. 5):
  #   AN = sum_i (1 - exp(-(Z_obs_i - Z_cf_i) %*% gamma)) * Y_i
  #   PAF = AN / sum(Y_i)

  # Extract observed cases first (needed for the plug-in approach below)
  y_obs <- data[[outcome_var]]

  delta_Z <- Z_obs - Z_cf                          # N x K
  delta_eta <- as.numeric(delta_Z %*% gamma_hat)    # N x 1
  # risk_ratio_i = mu_obs_i / mu_cf_i = exp(delta_eta_i)
  # attributable_fraction_i = 1 - 1/RR_i = 1 - exp(-delta_eta_i)
  af_i <- 1 - exp(-delta_eta)                       # per-row attributable fraction

  # Identify valid rows (non-NA in both exposure and outcome)
  valid <- !is.na(y_obs) & !is.na(delta_eta)
  n_dropped <- sum(!valid)
  if (n_dropped > 0) {
    warning(sprintf(
      "%d / %d rows dropped from PAF due to NA values (%.1f%%)",
      n_dropped, length(valid), 100 * n_dropped / length(valid)
    ))
  }

  # ---------------------------------------------------------------------------
  # Determine grouping: by_group > by_municipality > by_year > global
  # All use the same vectorised rowsum() approach.
  # by_group accepts a character vector of group labels (one per row) or a
  # column name string (looked up in data).
  # ---------------------------------------------------------------------------
  if (!is.null(by_group)) {
    if (length(by_group) == 1 && by_group %in% names(data)) {
      grp_var <- as.character(data[[by_group]])
    } else if (length(by_group) == nrow(data)) {
      grp_var <- as.character(by_group)
    } else {
      stop("by_group must be a column name in data or a vector of length nrow(data)")
    }
  } else if (by_municipality) {
    grp_var <- as.character(data[[muni_var]])
  } else if (by_year) {
    grp_var <- as.character(lubridate::year(data[[year_var]]))
  } else {
    grp_var <- rep("global", nrow(data))
  }

  # ---------------------------------------------------------------------------
  # Monte Carlo draws from the posterior of gamma
  # ---------------------------------------------------------------------------
  set.seed(seed)
  gamma_draws <- MASS::mvrnorm(n_draws, mu = gamma_hat, Sigma = V_gamma)
  # gamma_draws is n_draws x K

  alpha <- 1 - ci_level
  q_lo  <- alpha / 2
  q_hi  <- 1 - alpha / 2

  if (!is.null(ci_level_inner)) {
    stopifnot(ci_level_inner > 0, ci_level_inner < 1)
    .alpha_inner <- 1 - ci_level_inner
    q_lo_inner   <- .alpha_inner / 2
    q_hi_inner   <- 1 - .alpha_inner / 2
  }

  # ---------------------------------------------------------------------------
  # Vectorised MC loop: compute per-group PAF across all draws
  # ---------------------------------------------------------------------------
  # For by_municipality with ~5500 groups × 2000 draws, we use a fully
  # vectorised approach: pre-compute delta_eta for ALL rows per draw, then
  # aggregate by group using rowsum(). This is pure matrix arithmetic.

  groups <- sort(unique(grp_var))
  n_groups <- length(groups)

  # Map each row to a group index (integer, for rowsum)
  grp_idx <- match(grp_var, groups)

  # Restrict to valid rows
  valid_idx <- which(valid)
  y_obs_v        <- y_obs[valid_idx]
  af_v           <- af_i[valid_idx]
  delta_Z_v      <- delta_Z[valid_idx, , drop = FALSE]
  grp_v          <- grp_idx[valid_idx]
  exposed_v      <- exposed_row_obs[valid_idx]
  exposed_muni_v <- muni_ever_exposed[valid_idx]

  # rowsum() returns one row per group present in `g`, in order of first
  # appearance — so groups with zero valid rows silently disappear and the
  # output ends up shorter than `n_groups`. This wrapper pads back to a
  # length-n_groups vector aligned to seq_len(n_groups).
  rowsum_full <- function(x, g, n_groups, default = 0) {
    out <- rep(default, n_groups)
    if (length(x) == 0) return(out)
    res <- rowsum(x, g, reorder = TRUE)
    ids <- as.integer(rownames(res))
    out[ids] <- as.numeric(res)
    out
  }

  # Point estimates per group
  # AN_g = sum_i(af_i * Y_i) for i in group g
  # PAF_g = AN_g / sum_i(Y_i) for i in group g
  an_point_v  <- af_v * y_obs_v
  an_by_grp   <- rowsum_full(an_point_v, grp_v, n_groups)
  yobs_by_grp <- rowsum_full(y_obs_v, grp_v, n_groups)
  nobs_by_grp <- as.integer(tabulate(grp_v, nbins = n_groups))
  paf_by_grp  <- ifelse(yobs_by_grp > 0,
    100 * an_by_grp / yobs_by_grp, NA_real_)

  # Exposed-only PAF: denominator restricted to rows where the observed lag
  # profile differs from the counterfactual (data-based, computed above as
  # exposed_row_obs / exposed_v). Stable across MC draws.
  yobs_exposed_v <- ifelse(exposed_v, y_obs_v, 0)
  yobs_exposed_by_grp <- rowsum_full(yobs_exposed_v, grp_v, n_groups)
  paf_exposed_by_grp  <- ifelse(yobs_exposed_by_grp > 0,
    100 * an_by_grp / yobs_exposed_by_grp, NA_real_)

  # Muni-ever-exposed PAF: denominator restricted to rows from any muni that
  # has >= 1 exposed row anywhere in the panel (broader than the row-level
  # definition above; same numerator AN_g). NA when no muni in the group is
  # ever exposed.
  yobs_exposed_muni_v <- ifelse(exposed_muni_v, y_obs_v, 0)
  yobs_exposed_muni_by_grp <- rowsum_full(yobs_exposed_muni_v, grp_v, n_groups)
  paf_exposed_muni_by_grp  <- ifelse(yobs_exposed_muni_by_grp > 0,
    100 * an_by_grp / yobs_exposed_muni_by_grp, NA_real_)

  # Count dropped rows per group
  grp_all <- grp_idx  # includes invalid rows
  nobs_all_by_grp <- as.integer(tabulate(grp_all, nbins = n_groups))
  ndrop_by_grp <- nobs_all_by_grp - nobs_by_grp

  # MC draws: n_draws x n_groups matrices
  an_draws_mat               <- matrix(NA_real_, nrow = n_draws, ncol = n_groups)
  paf_draws_mat              <- matrix(NA_real_, nrow = n_draws, ncol = n_groups)
  paf_exposed_draws_mat      <- matrix(NA_real_, nrow = n_draws, ncol = n_groups)
  paf_exposed_muni_draws_mat <- matrix(NA_real_, nrow = n_draws, ncol = n_groups)

  for (k in seq_len(n_draws)) {
    # For each MC draw, the per-row attributable fraction changes because
    # gamma changes: af_i(k) = 1 - exp(-delta_Z_i %*% gamma_k)
    delta_eta_k <- as.numeric(delta_Z_v %*% gamma_draws[k, ])
    af_k        <- 1 - exp(-delta_eta_k)
    an_k_v      <- af_k * y_obs_v

    an_k  <- rowsum_full(an_k_v, grp_v, n_groups)

    an_draws_mat[k, ]  <- an_k
    paf_draws_mat[k, ] <- ifelse(yobs_by_grp > 0,
      100 * an_k / yobs_by_grp, NA_real_)
    paf_exposed_draws_mat[k, ] <- ifelse(yobs_exposed_by_grp > 0,
      100 * an_k / yobs_exposed_by_grp, NA_real_)
    paf_exposed_muni_draws_mat[k, ] <- ifelse(yobs_exposed_muni_by_grp > 0,
      100 * an_k / yobs_exposed_muni_by_grp, NA_real_)
  }

  # Assemble results per group
  results_list <- vector("list", n_groups)
  for (g_idx in seq_len(n_groups)) {
    an_draws_g  <- an_draws_mat[, g_idx]
    paf_draws_g <- paf_draws_mat[, g_idx]

    paf_exposed_draws_g      <- paf_exposed_draws_mat[, g_idx]
    paf_exposed_muni_draws_g <- paf_exposed_muni_draws_mat[, g_idx]

    # Empty / yobs == 0 groups produce all-NA paf_draws; use na.rm so the
    # tibble row gets NA quantiles instead of an error. quantile() of an
    # empty / all-NA vector returns NA_real_ with na.rm = TRUE; wrap with
    # `if (all(is.na(...)))` to keep the result tidy.
    safe_quantile <- function(x, q) {
      if (length(x) == 0 || all(is.na(x))) return(NA_real_)
      as.numeric(stats::quantile(x, q, na.rm = TRUE))
    }

    paf_lo_g <- safe_quantile(paf_draws_g, q_lo)

    row_g <- tibble::tibble(
      group = if (!is.null(by_group)) groups[g_idx] else NA_character_,
      code_municip = if (by_municipality) groups[g_idx] else NA_character_,
      year = if (by_year) as.integer(groups[g_idx]) else NA_integer_,
      n_obs = nobs_by_grp[g_idx],
      n_obs_dropped = ndrop_by_grp[g_idx],
      total_cases_observed  = yobs_by_grp[g_idx],
      total_cases_exposed   = yobs_exposed_by_grp[g_idx],
      total_cases_exposed_muni_ever = yobs_exposed_muni_by_grp[g_idx],
      attributable_cases    = an_by_grp[g_idx],
      attributable_cases_lo = safe_quantile(an_draws_g, q_lo),
      attributable_cases_hi = safe_quantile(an_draws_g, q_hi),
      paf    = paf_by_grp[g_idx],
      paf_lo = paf_lo_g,
      paf_hi = safe_quantile(paf_draws_g, q_hi),
      paf_exposed    = paf_exposed_by_grp[g_idx],
      paf_exposed_lo = safe_quantile(paf_exposed_draws_g, q_lo),
      paf_exposed_hi = safe_quantile(paf_exposed_draws_g, q_hi),
      paf_exposed_muni_ever    = paf_exposed_muni_by_grp[g_idx],
      paf_exposed_muni_ever_lo = safe_quantile(paf_exposed_muni_draws_g, q_lo),
      paf_exposed_muni_ever_hi = safe_quantile(paf_exposed_muni_draws_g, q_hi),
      significant = !is.na(paf_lo_g) & paf_lo_g > 0,
      counterfactual = counterfactual,
      cf_type  = cf_type,
      n_draws  = n_draws,
      ci_level = ci_level
    )

    if (!is.null(ci_level_inner)) {
      row_g <- tibble::add_column(row_g,
        attributable_cases_lo_inner = safe_quantile(an_draws_g,  q_lo_inner),
        attributable_cases_hi_inner = safe_quantile(an_draws_g,  q_hi_inner),
        paf_lo_inner            = safe_quantile(paf_draws_g, q_lo_inner),
        paf_hi_inner            = safe_quantile(paf_draws_g, q_hi_inner),
        paf_exposed_lo_inner    = safe_quantile(paf_exposed_draws_g, q_lo_inner),
        paf_exposed_hi_inner    = safe_quantile(paf_exposed_draws_g, q_hi_inner),
        paf_exposed_muni_ever_lo_inner = safe_quantile(paf_exposed_muni_draws_g, q_lo_inner),
        paf_exposed_muni_ever_hi_inner = safe_quantile(paf_exposed_muni_draws_g, q_hi_inner),
        ci_level_inner          = ci_level_inner
      )
    }

    results_list[[g_idx]] <- row_g
  }

  out <- dplyr::bind_rows(results_list)

  # For global (single-group) results, attach the draws for convergence plot
  if (!by_year && !by_municipality && is.null(by_group) && n_groups == 1) {
    attr(out, "paf_draws") <- paf_draws_mat[, 1]
    attr(out, "paf_running_mean") <- cumsum(paf_draws_mat[, 1]) / seq_len(n_draws)
    attr(out, "an_draws") <- an_draws_mat[, 1]
  }

  out
}


#' Plot MC convergence diagnostic for PAF draws.
#'
#' Shows the running mean of PAF across Monte Carlo draws. Useful for
#' assessing whether \code{n_draws} is sufficient.
#'
#' @param paf_result  Return value from \code{attributable_paf_bam()}
#'   (must have \code{paf_running_mean} attribute).
#' @param path  Output file path for the plot.
#' @param title  Plot title.
#' @export
plot_paf_convergence <- function(paf_result, path, title = "PAF MC convergence") {
  rm <- attr(paf_result, "paf_running_mean")
  if (is.null(rm)) {
    warning("No paf_running_mean attribute — cannot plot convergence.")
    return(invisible(NULL))
  }
  draws <- attr(paf_result, "paf_draws")
  n <- length(rm)
  running_sd <- sqrt(cumsum((draws - rm)^2) / seq_len(n))

  df <- data.frame(
    draw = seq_len(n),
    running_mean = rm,
    upper = rm + 1.96 * running_sd,
    lower = rm - 1.96 * running_sd
  )

  p <- ggplot2::ggplot(df, ggplot2::aes(x = draw)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper),
      fill = "grey80", alpha = 0.5) +
    ggplot2::geom_line(ggplot2::aes(y = running_mean), color = "#2166AC", linewidth = 0.6) +
    ggplot2::geom_hline(yintercept = paf_result$paf[1],
      linetype = "dashed", color = "grey40") +
    ggplot2::labs(
      x = "MC draw",
      y = "Running mean PAF (%)",
      title = title,
      subtitle = sprintf("Final PAF = %.2f%% [%.2f%%, %.2f%%] | %d draws",
        paf_result$paf[1], paf_result$paf_lo[1], paf_result$paf_hi[1], n)
    ) +
    theme_project(base_size = 10) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))

  ggplot2::ggsave(path, p, width = 8, height = 4, dpi = 200)
  invisible(p)
}


#' Plot municipality-level PAF and attributable number as side-by-side
#' choropleth maps.
#'
#' Joins per-municipality PAF results from \code{attributable_paf_bam(...,
#' by_municipality = TRUE)} onto \code{geobr::read_municipality()} shapes
#' and produces two maps: (1) PAF (%) and (2) attributable number (AN).
#' Municipalities with zero exceedance (PAF = 0) are shown in grey.
#'
#' @param paf_muni  Tibble from \code{attributable_paf_bam(...,
#'   by_municipality = TRUE)}. Must have \code{code_municip}, \code{paf},
#'   \code{attributable_cases}.
#' @param path_prefix  File path prefix (without extension). Two files are
#'   saved: \code{{prefix}_paf.pdf} and \code{{prefix}_an.pdf}.
#' @param title_suffix  Optional string appended to plot titles.
#' @param munis_sf  Optional pre-loaded \code{geobr::read_municipality()}
#'   sf object. If NULL, loaded fresh (slow first time, ~30s).
#' @param states_sf  Optional pre-loaded \code{geobr::read_state()} for
#'   state borders overlay.
#' @export
plot_paf_map <- function(paf_muni,
                         path_prefix,
                         title_suffix = "",
                         munis_sf  = NULL,
                         states_sf = NULL) {

  if (is.null(munis_sf)) {
    munis_sf <- geobr::read_municipality(year = 2020, showProgress = FALSE)
  }
  if (is.null(states_sf)) {
    states_sf <- geobr::read_state(year = 2020, showProgress = FALSE)
  }

  # Ensure code_municip is numeric 6-digit for join
  paf_muni <- paf_muni %>%
    dplyr::mutate(code_municip = as.numeric(code_municip))

  map_df <- munis_sf %>%
    dplyr::mutate(code_municip = as.numeric(floor(code_muni / 10))) %>%
    dplyr::left_join(paf_muni, by = "code_municip")

  # Municipalities with zero or NA PAF → grey
  has_data <- !is.na(map_df$paf) & map_df$paf != 0

  # --- PAF map ---
  p_paf <- ggplot2::ggplot(map_df) +
    ggplot2::geom_sf(ggplot2::aes(fill = ifelse(has_data, paf, NA)),
      color = NA, linewidth = 0) +
    ggplot2::geom_sf(data = states_sf, fill = NA, color = "grey30",
      linewidth = 0.3) +
    ggplot2::scale_fill_viridis_c(
      name = "PAF (%)", na.value = "grey90", option = "inferno",
      direction = -1
    ) +
    ggplot2::labs(
      title = paste0("Population Attributable Fraction by Municipality",
                     title_suffix),
      subtitle = "Grey = no exceedance or missing data"
    ) +
    ggplot2::theme_void(base_size = 10) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 11),
      plot.subtitle = ggplot2::element_text(hjust = 0.5, color = "grey40",
        size = 8),
      legend.position = "right",
      legend.key.height = ggplot2::unit(1.2, "cm")
    )

  ggplot2::ggsave(paste0(path_prefix, "_paf.png"), p_paf,
    width = 9, height = 8, dpi = 200)

  # --- Attributable number map ---
  p_an <- ggplot2::ggplot(map_df) +
    ggplot2::geom_sf(
      ggplot2::aes(fill = ifelse(has_data, attributable_cases, NA)),
      color = NA, linewidth = 0) +
    ggplot2::geom_sf(data = states_sf, fill = NA, color = "grey30",
      linewidth = 0.3) +
    ggplot2::scale_fill_viridis_c(
      name = "Attributable\ncases", na.value = "grey90", option = "magma",
      direction = -1
    ) +
    ggplot2::labs(
      title = paste0("Attributable TB Cases by Municipality", title_suffix),
      subtitle = "Grey = no exceedance or missing data"
    ) +
    ggplot2::theme_void(base_size = 10) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 11),
      plot.subtitle = ggplot2::element_text(hjust = 0.5, color = "grey40",
        size = 8),
      legend.position = "right",
      legend.key.height = ggplot2::unit(1.2, "cm")
    )

  ggplot2::ggsave(paste0(path_prefix, "_an.png"), p_an,
    width = 9, height = 8, dpi = 200)

  cat(sprintf("  PAF + AN maps saved: %s_paf.png, %s_an.png\n",
    basename(path_prefix), basename(path_prefix)))
  invisible(list(paf = p_paf, an = p_an))
}


#' Plot biome-level PAF and attributable number as choropleth maps.
#'
#' Joins per-biome PAF results from \code{attributable_paf_bam(...,
#' by_group = "biome")} onto \code{geobr::read_biomes()} polygons and
#' produces two maps: (1) PAF (%) and (2) attributable number (AN), plus
#' their exposed-only variants. Each biome polygon is filled by its PAF/AN
#' value with the numeric value labeled on the map.
#'
#' @param paf_biome  Tibble from \code{attributable_paf_bam()} with a
#'   \code{group} column containing biome names (matching geobr's
#'   \code{name_biome}).
#' @param path_prefix  File path prefix (without extension).
#' @param title_suffix  Optional string appended to plot titles.
#' @param biomes_sf  Optional pre-loaded \code{geobr::read_biomes()} sf
#'   object. If NULL, loaded fresh.
#' @param states_sf  Optional pre-loaded \code{geobr::read_state()} for
#'   state borders overlay.
#' @param caption  Optional plot caption (passed to \code{labs(caption = ...)}),
#'   e.g. for noting that biomes within a merged group share the same
#'   coefficient block.
#' @export
plot_paf_biome_map <- function(paf_biome,
                               path_prefix,
                               title_suffix = "",
                               biomes_sf  = NULL,
                               states_sf  = NULL,
                               formats    = c("pdf", "png"),
                               caption    = NULL) {

  formats <- match.arg(formats, choices = c("pdf", "png"), several.ok = TRUE)

  # Local geobr cache (populated by cached_geobr_layer() in
  # 05_visualization/exploratory/27_PM25_exceedance_distribution_by_biome.R and friends).
  # Prefer the cache: geobr's data server is intermittently unreachable, and a
  # silent NULL return there used to crash downstream on dplyr::filter().
  geobr_cache_dir <- if (exists("DATA_PROCESSED", envir = .GlobalEnv)) {
    file.path(get("DATA_PROCESSED", envir = .GlobalEnv),
              "georeference", "geobr_cache")
  } else NULL
  .read_cached <- function(name) {
    if (is.null(geobr_cache_dir)) return(NULL)
    p <- file.path(geobr_cache_dir, paste0(name, ".rds"))
    if (file.exists(p)) readRDS(p) else NULL
  }

  if (is.null(biomes_sf)) {
    biomes_sf <- .read_cached("biomes_2019_simplified")
    if (is.null(biomes_sf)) {
      biomes_sf <- tryCatch(
        geobr::read_biomes(year = 2019, showProgress = FALSE),
        error = function(e) NULL
      )
    }
    if (is.null(biomes_sf)) {
      stop("plot_paf_biome_map(): could not load biome polygons. ",
           "geobr's data server appears unreachable and no local cache was ",
           "found at ", geobr_cache_dir, ". Pass `biomes_sf` explicitly or ",
           "run a script that populates the cache (e.g. ",
           "05_visualization/exploratory/27_PM25_exceedance_distribution_by_biome.R).")
    }
    biomes_sf <- biomes_sf %>%
      dplyr::filter(name_biome != "Sistema Costeiro")
  }
  if (is.null(states_sf)) {
    states_sf <- .read_cached("states_2020")
    if (is.null(states_sf)) {
      states_sf <- tryCatch(
        geobr::read_state(year = 2020, showProgress = FALSE),
        error = function(e) NULL
      )
    }
    if (is.null(states_sf)) {
      warning("plot_paf_biome_map(): could not load state borders; ",
              "drawing biome map without state overlay.")
      states_sf <- biomes_sf[0, ]  # empty sf with same CRS so geom_sf no-ops
    }
  }

  # Join PAF results onto biome polygons
  map_df <- biomes_sf %>%
    dplyr::left_join(paf_biome, by = c("name_biome" = "group"))

  # Centroids for labels
  label_pts <- map_df %>%
    sf::st_centroid() %>%
    dplyr::mutate(
      lon = sf::st_coordinates(.)[, 1],
      lat = sf::st_coordinates(.)[, 2]
    ) %>%
    sf::st_drop_geometry()

  # Helper to build one map
  .make_biome_map <- function(fill_col, label_fmt, fill_label, title, subtitle) {
    label_pts$label_val <- sprintf(label_fmt, label_pts[[fill_col]])

    p <- ggplot2::ggplot(map_df) +
      ggplot2::geom_sf(ggplot2::aes(fill = .data[[fill_col]]),
        color = "white", linewidth = 0.4) +
      ggplot2::geom_sf(data = states_sf, fill = NA, color = "grey50",
        linewidth = 0.15) +
      ggplot2::geom_text(data = label_pts,
        ggplot2::aes(x = lon, y = lat, label = label_val),
        size = 3, fontface = "bold", color = "grey20") +
      ggplot2::scale_fill_viridis_c(
        name = fill_label, na.value = "grey90", option = "inferno",
        direction = -1
      ) +
      ggplot2::labs(title = title, subtitle = subtitle, caption = caption) +
      ggplot2::theme_void(base_size = 10) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 12),
        plot.subtitle = ggplot2::element_text(hjust = 0.5, color = "grey40", size = 9),
        plot.caption = ggplot2::element_text(hjust = 0.5, color = "grey40",
          size = 8, lineheight = 1.1),
        legend.position = "right",
        legend.key.height = ggplot2::unit(1.2, "cm")
      )
    p
  }

  # --- PAF map ---
  p_paf <- .make_biome_map(
    fill_col   = "paf",
    label_fmt  = "%.1f%%",
    fill_label = "PAF (%)",
    title      = paste0("PAF by Biome", title_suffix),
    subtitle   = "National PAF among all municipalities"
  )
  .save_one <- function(plot_obj, suffix) {
    for (fmt in formats) {
      ggplot2::ggsave(paste0(path_prefix, suffix, ".", fmt), plot_obj,
        width = 9, height = 8, dpi = 200)
    }
  }
  .save_one(p_paf, "_paf")

  # --- PAF exposed (row-level / lag-window) map ---
  p_paf_exp <- .make_biome_map(
    fill_col   = "paf_exposed",
    label_fmt  = "%.1f%%",
    fill_label = "PAF exposed (%)",
    title      = paste0("PAF Among Exposed Muni-Months by Biome", title_suffix),
    subtitle   = "Denominator = cases in rows w/ any nonzero lag exceedance"
  )
  .save_one(p_paf_exp, "_paf_exposed")

  # --- PAF among ever-exposed municipalities map ---
  has_muni_ever <- "paf_exposed_muni_ever" %in% names(paf_biome)
  p_paf_exp_muni <- if (has_muni_ever) {
    .make_biome_map(
      fill_col   = "paf_exposed_muni_ever",
      label_fmt  = "%.1f%%",
      fill_label = "PAF exposed\nmuni-ever (%)",
      title      = paste0("PAF Among Ever-Exposed Munis by Biome",
                          title_suffix),
      subtitle   = "Denominator = cases in all rows from munis ever exposed"
    )
  } else NULL
  if (!is.null(p_paf_exp_muni)) .save_one(p_paf_exp_muni, "_paf_exposed_muni_ever")

  # --- AN map ---
  p_an <- .make_biome_map(
    fill_col   = "attributable_cases",
    label_fmt  = "%.0f",
    fill_label = "Attributable\ncases",
    title      = paste0("Attributable TB Cases by Biome", title_suffix),
    subtitle   = "Absolute burden by biome"
  )
  # Use magma for AN (distinct from PAF's inferno)
  p_an <- p_an + ggplot2::scale_fill_viridis_c(
    name = "Attributable\ncases", na.value = "grey90", option = "magma",
    direction = -1
  )
  .save_one(p_an, "_an")

  cat(sprintf("  Biome maps saved: %s_{paf,paf_exposed%s,an}.{%s}\n",
    basename(path_prefix),
    if (has_muni_ever) ",paf_exposed_muni_ever" else "",
    paste(formats, collapse = ",")))
  invisible(list(paf = p_paf, paf_exposed = p_paf_exp,
                 paf_exposed_muni_ever = p_paf_exp_muni, an = p_an))
}
