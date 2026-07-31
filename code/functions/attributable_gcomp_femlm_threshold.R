#' Backward attributable fraction for a fixest Poisson with a single
#' scalar exposure coefficient.
#'
#' Plug-in (Gasparrini & Leone 2014) backward AF: uses the observed outcome
#' Y_i as the estimate of E[Y | X_obs] and computes the per-row attributable
#' fraction af_i = 1 - exp(-(x_obs_i - x_cf_i) * beta). The attributable
#' number is then sum(af_i * Y_i) and PAF = AN / sum(Y_i). All FE / climate /
#' offset terms cancel in the log-link ratio mu_cf / mu_obs = exp((x_cf - x_obs) * beta),
#' so we never call predict() — which is fragile on slimmed/serialized fixest
#' objects where the model frame is gone.
#'
#' Monte Carlo CIs: draw b_k ~ N(b_hat, se_b^2) and recompute af_i_k for
#' each draw; empirical quantiles of the AN / PAF draws give the CI.
#' Uncertainty in beta is propagated; observed Y_i is treated as fixed
#' (the plug-in convention).
#'
#' @param model         Fitted fixest Poisson model (femlm / fepois).
#' @param data          Analysis data frame containing exposure_var and the
#'                      outcome column.
#' @param exposure_var  Name of the (scalar) exposure column.
#' @param outcome_var   Name of the outcome (case-count) column.
#'                      Default "total_cases".
#' @param counterfactual Numeric counterfactual exposure level.
#' @param cf_type       "cap" = pmin(observed, counterfactual);
#'                      "set" = replace with counterfactual.
#' @param n_draws       Monte Carlo draws for the empirical CI.
#' @param seed          Random seed.
#' @param ci_level      Confidence level for the empirical CI (default 0.95).
#'
#' @references
#' Gasparrini A, Leone M. Attributable risk from distributed lag models.
#' BMC Med Res Methodol 2014; 14:55. \doi{10.1186/1471-2288-14-55}
attributable_gcomp_femlm <- function(
    model,
    data,
    exposure_var,
    outcome_var    = "total_cases",
    counterfactual = 0,
    cf_type        = c("cap", "set"),
    n_draws        = 2000,
    seed           = 1,
    ci_level       = 0.95
) {
  cf_type <- match.arg(cf_type)

  # --- sanity checks ---
  stopifnot(inherits(model, "fixest"))
  if (!exposure_var %in% names(data)) {
    stop("exposure_var not found in data: ", exposure_var)
  }
  if (!outcome_var %in% names(data)) {
    stop("outcome_var not found in data: ", outcome_var)
  }
  if (!exposure_var %in% names(coef(model))) {
    stop("exposure_var not found among model coefficients: ", exposure_var)
  }

  # --- counterfactual exposure ---
  x_obs <- data[[exposure_var]]
  x_cf  <- if (cf_type == "cap") pmin(x_obs, counterfactual) else
                                  rep(counterfactual, length(x_obs))

  # --- coefficient + sandwich-aware vcov ---
  b_hat <- as.numeric(coef(model)[exposure_var])
  V     <- vcov(model)
  se_b  <- sqrt(V[exposure_var, exposure_var])

  # --- plug-in backward AF (predict-free) ---
  # delta_x_i = x_obs_i - x_cf_i (>= 0 for "cap" with cf = 0)
  # af_i = 1 - exp(-delta_x_i * b_hat)
  # AN   = sum_i af_i * Y_i ;  PAF = 100 * AN / sum_i Y_i
  y_obs    <- data[[outcome_var]]
  delta_x  <- x_obs - x_cf
  valid    <- !is.na(y_obs) & !is.na(delta_x)
  delta_x_v <- delta_x[valid]
  y_obs_v   <- y_obs[valid]

  af_hat     <- 1 - exp(-delta_x_v * b_hat)
  attrib_hat <- sum(af_hat * y_obs_v)
  total_hat  <- sum(y_obs_v)
  paf_hat    <- 100 * attrib_hat / total_hat

  # --- MC draws ---
  set.seed(seed)
  b_draw <- rnorm(n_draws, mean = b_hat, sd = se_b)

  attrib_draws <- numeric(n_draws)
  paf_draws    <- numeric(n_draws)
  for (k in seq_len(n_draws)) {
    af_k <- 1 - exp(-delta_x_v * b_draw[k])
    an_k <- sum(af_k * y_obs_v)
    attrib_draws[k] <- an_k
    paf_draws[k]    <- 100 * an_k / total_hat
  }

  alpha <- 1 - ci_level
  q_lo  <- alpha / 2
  q_hi  <- 1 - alpha / 2

  tibble::tibble(
    exposure_var          = exposure_var,
    counterfactual        = counterfactual,
    cf_type               = cf_type,
    total_cases_observed  = total_hat,
    attributable_cases    = attrib_hat,
    attributable_cases_lo = as.numeric(stats::quantile(attrib_draws, q_lo, na.rm = TRUE)),
    attributable_cases_hi = as.numeric(stats::quantile(attrib_draws, q_hi, na.rm = TRUE)),
    paf                   = paf_hat,
    paf_lo                = as.numeric(stats::quantile(paf_draws, q_lo, na.rm = TRUE)),
    paf_hi                = as.numeric(stats::quantile(paf_draws, q_hi, na.rm = TRUE)),
    beta_hat              = b_hat,
    beta_se               = se_b,
    n_draws               = n_draws,
    ci_level              = ci_level
  )
}
