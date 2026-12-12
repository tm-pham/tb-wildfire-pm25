# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Population Attributable Fraction (PAF) for penalized spline DLM (bam)
# ------------------------------------------------------------------------------
# Description:
# Backward population attributable fraction (PAF) for a Poisson panel model
# with a penalized distributed-lag exposure block fitted with mgcv::bam()
# (paraPen P-spline lag basis, municipality and state x time fixed effects,
# population offset). Follows Gasparrini A, Leone M. Attributable risk from
# distributed lag models. BMC Med Res Methodol 2014; 14:55
# (https://doi.org/10.1186/1471-2288-14-55):
#   PAF = sum(mu_obs - mu_cf) / sum(mu_obs)
# Monte Carlo CIs draw gamma_k ~ MVN(gamma_hat, V_gamma) for the K basis
# coefficients and take empirical quantiles of the PAF draws. V_gamma is the
# Bayesian posterior or a supplied Conley spatial-HAC matrix.
# ==============================================================================


#' Compute PAF for a penalized spline DLM fitted via bam().
#'
#' @param model  Fitted bam()/gam() model. May be slimmed via
#'   \code{slim_bam_model()} as long as \code{predict(model, newdata)} works.
#' @param data   Analysis panel data frame. Must contain the raw lag columns
#'   (\code{lag_varnames}), fixed-effect columns, climate covariates, and
#'   \code{population} (for the offset).
#' @param lag_varnames Character vector of raw distributed-lag column names,
#'   in the order of the rows of \code{lag_basis}. If NULL, taken from
#'   \code{attr(model, "lag_varnames")} (set in \code{spline_DLM_bam.R}).
#' @param lag_basis  L x K basis matrix B from
#'   \code{create_penalized_lag_block()$lag_basis}. If NULL, taken from
#'   \code{attr(model, "lag_basis")}. A supplied basis must match the stored
#'   one, otherwise \code{Z = lag_mat \%*\% B} would not match the fitted
#'   coefficients.
#' @param dl_prefix  Name of the matrix column in the model formula (default
#'   \code{"dl_mat"}).
#' @param counterfactual  Counterfactual exposure level. Default 0 (no
#'   exceedance).
#' @param cf_type  Either \code{"cap"} (min(observed, counterfactual)) or
#'   \code{"set"} (set all to counterfactual). Default \code{"cap"}.
#' @param n_draws  Number of Monte Carlo draws from the posterior distribution
#'   of the basis coefficients. Default 2000.
#' @param seed  Random seed for reproducibility.
#' @param by_year  Logical. If TRUE, compute PAFs separately for each
#'   calendar year. \code{attributable_cases} is then the count in that
#'   year only. Default FALSE (one PAF over the full period).
#' @param by_municipality  Logical. If TRUE, compute PAFs per municipality.
#' @param by_group  Optional column name in \code{data}, or a vector of group
#'   labels of length \code{nrow(data)}. Takes precedence over
#'   \code{by_municipality} and \code{by_year}.
#' @param muni_var  Municipality ID column (default \code{"code_municip"}).
#' @param year_var  Date column from which the year is taken with
#'   \code{lubridate::year()} (default \code{"date_month"}).
#' @param vcov_override  Optional K x K variance-covariance matrix for the
#'   basis coefficients (e.g., Conley spatial HAC). If NULL, uses
#'   \code{vcov(model)} (Bayesian posterior).
#' @param ci_level  Confidence level for the empirical CIs. Default 0.95.
#'   The CIs propagate uncertainty in \code{gamma} only. Observed cases
#'   \code{Y_i} are treated as fixed (plug-in backward AF), so the interval
#'   is for \code{E[AN | Y_obs, gamma]}, not a predictive interval on AN.
#' @param ci_level_inner  Optional inner confidence level (default 0.80).
#'   When non-NULL, \code{*_lo_inner} and \code{*_hi_inner} columns are
#'   added for each PAF and for \code{attributable_cases}, for forest plots
#'   with an inner thick bar.
#' @param outcome_var  Name of the outcome column in data (default
#'   \code{"total_cases"}).
#'
#' @return A tibble with one row per group (year, municipality or
#'   \code{by_group} level) or a single global row. \code{significant} is
#'   \code{paf_lo > 0}, a one-sided check for a harmful exposure under a
#'   cap-at-zero counterfactual.
#'
#' @references
#' Gasparrini A, Leone M. Attributable risk from distributed lag models.
#' BMC Medical Research Methodology 2014; 14:55.
#' \doi{10.1186/1471-2288-14-55}
#'
#' @section PAF denominators:
#' The three PAFs share the numerator (\code{attributable_cases}) and differ
#' only in the denominator:
#' \describe{
#'   \item{\code{paf}}{all TB cases in the group.}
#'   \item{\code{paf_exposed_muni_ever}}{cases in municipalities with at
#'     least one exposed row anywhere in the panel.}
#'   \item{\code{paf_exposed}}{cases in municipality-months whose lag
#'     window differs from the counterfactual, i.e. had at least one
#'     exceedance day in the lag window when \code{counterfactual = 0} and
#'     \code{cf_type = "cap"}.}
#' }
#' Unexposed rows add nothing to the numerator, so
#' \code{paf} \eqn{\le} \code{paf_exposed_muni_ever} \eqn{\le}
#' \code{paf_exposed}.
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

  # spline_DLM_bam.R stores the basis and lag names as model attributes and
  # slim_bam_model() keeps them.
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

  # Matrix columns behave unexpectedly in data.table.
  data <- as.data.frame(data)

  # ---------------------------------------------------------------------------
  # Build observed cross-basis Z_obs and counterfactual Z_cf
  # ---------------------------------------------------------------------------
  lag_mat_obs <- as.matrix(data[, lag_varnames, drop = FALSE])
  Z_obs <- lag_mat_obs %*% B

  lag_mat_cf <- lag_mat_obs
  if (cf_type == "cap") {
    lag_mat_cf <- pmin(lag_mat_cf, counterfactual)
  } else {
    lag_mat_cf[] <- counterfactual
  }
  Z_cf <- lag_mat_cf %*% B

  # Exposed rows: observed lag profile differs from the counterfactual at any
  # lag. Defined from the data, not from af_i > 0, so it does not change
  # across MC draws.
  exposed_row_obs <- rowSums(lag_mat_obs != lag_mat_cf, na.rm = TRUE) > 0

  # All rows of any municipality with at least one exposed row (denominator
  # of paf_exposed_muni_ever).
  muni_ids <- as.character(data[[muni_var]])
  muni_ever_exposed <- ave(as.integer(exposed_row_obs), muni_ids,
                           FUN = function(x) as.integer(any(x == 1L))) == 1L

  data[[dl_prefix]] <- I(Z_obs)
  stopifnot(identical(dim(data[[dl_prefix]]), dim(Z_obs)))

  data_cf <- data
  data_cf[[dl_prefix]] <- I(Z_cf)
  stopifnot(identical(dim(data_cf[[dl_prefix]]), dim(Z_cf)))

  # ---------------------------------------------------------------------------
  # Compute mu_obs and the counterfactual ratio
  # ---------------------------------------------------------------------------
  # predict() is not used: slimmed bam models with thousands of FE levels
  # give wrong predictions once the model frame is gone. Under the log link,
  #   mu_cf = mu_obs * exp((Z_cf - Z_obs) %*% gamma),
  # so fixed effects, covariates and offset cancel. mu_obs is replaced by the
  # observed count Y_i (plug-in backward AF, Gasparrini & Leone 2014, eq. 5):
  #   AN  = sum_i (1 - exp(-(Z_obs_i - Z_cf_i) %*% gamma)) * Y_i
  #   PAF = AN / sum(Y_i)
  y_obs <- data[[outcome_var]]

  delta_Z <- Z_obs - Z_cf                          # N x K
  delta_eta <- as.numeric(delta_Z %*% gamma_hat)    # N x 1
  # RR_i = mu_obs_i / mu_cf_i = exp(delta_eta_i), af_i = 1 - 1/RR_i
  af_i <- 1 - exp(-delta_eta)                       # per-row attributable fraction

  valid <- !is.na(y_obs) & !is.na(delta_eta)
  n_dropped <- sum(!valid)
  if (n_dropped > 0) {
    warning(sprintf(
      "%d / %d rows dropped from PAF due to NA values (%.1f%%)",
      n_dropped, length(valid), 100 * n_dropped / length(valid)
    ))
  }

  # ---------------------------------------------------------------------------
  # Grouping: by_group > by_municipality > by_year > global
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
  # Monte Carlo draws of gamma
  # ---------------------------------------------------------------------------
  set.seed(seed)
  gamma_draws <- MASS::mvrnorm(n_draws, mu = gamma_hat, Sigma = V_gamma)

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
  # Per-group PAF across draws (rowsum() over groups for each draw)
  # ---------------------------------------------------------------------------

  groups <- sort(unique(grp_var))
  n_groups <- length(groups)

  grp_idx <- match(grp_var, groups)

  valid_idx <- which(valid)
  y_obs_v        <- y_obs[valid_idx]
  af_v           <- af_i[valid_idx]
  delta_Z_v      <- delta_Z[valid_idx, , drop = FALSE]
  grp_v          <- grp_idx[valid_idx]
  exposed_v      <- exposed_row_obs[valid_idx]
  exposed_muni_v <- muni_ever_exposed[valid_idx]

  # rowsum() drops groups with no valid rows. Pad back to length n_groups.
  rowsum_full <- function(x, g, n_groups, default = 0) {
    out <- rep(default, n_groups)
    if (length(x) == 0) return(out)
    res <- rowsum(x, g, reorder = TRUE)
    ids <- as.integer(rownames(res))
    out[ids] <- as.numeric(res)
    out
  }

  # Point estimates: AN_g = sum_{i in g} af_i * Y_i, PAF_g = AN_g / sum Y_i
  an_point_v  <- af_v * y_obs_v
  an_by_grp   <- rowsum_full(an_point_v, grp_v, n_groups)
  yobs_by_grp <- rowsum_full(y_obs_v, grp_v, n_groups)
  nobs_by_grp <- as.integer(tabulate(grp_v, nbins = n_groups))
  paf_by_grp  <- ifelse(yobs_by_grp > 0,
    100 * an_by_grp / yobs_by_grp, NA_real_)

  # Denominator: cases in exposed rows only
  yobs_exposed_v <- ifelse(exposed_v, y_obs_v, 0)
  yobs_exposed_by_grp <- rowsum_full(yobs_exposed_v, grp_v, n_groups)
  paf_exposed_by_grp  <- ifelse(yobs_exposed_by_grp > 0,
    100 * an_by_grp / yobs_exposed_by_grp, NA_real_)

  # Denominator: cases in ever-exposed municipalities. NA when no
  # municipality in the group is ever exposed.
  yobs_exposed_muni_v <- ifelse(exposed_muni_v, y_obs_v, 0)
  yobs_exposed_muni_by_grp <- rowsum_full(yobs_exposed_muni_v, grp_v, n_groups)
  paf_exposed_muni_by_grp  <- ifelse(yobs_exposed_muni_by_grp > 0,
    100 * an_by_grp / yobs_exposed_muni_by_grp, NA_real_)

  grp_all <- grp_idx  # includes invalid rows
  nobs_all_by_grp <- as.integer(tabulate(grp_all, nbins = n_groups))
  ndrop_by_grp <- nobs_all_by_grp - nobs_by_grp

  # n_draws x n_groups
  an_draws_mat               <- matrix(NA_real_, nrow = n_draws, ncol = n_groups)
  paf_draws_mat              <- matrix(NA_real_, nrow = n_draws, ncol = n_groups)
  paf_exposed_draws_mat      <- matrix(NA_real_, nrow = n_draws, ncol = n_groups)
  paf_exposed_muni_draws_mat <- matrix(NA_real_, nrow = n_draws, ncol = n_groups)

  for (k in seq_len(n_draws)) {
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

  results_list <- vector("list", n_groups)
  for (g_idx in seq_len(n_groups)) {
    an_draws_g  <- an_draws_mat[, g_idx]
    paf_draws_g <- paf_draws_mat[, g_idx]

    paf_exposed_draws_g      <- paf_exposed_draws_mat[, g_idx]
    paf_exposed_muni_draws_g <- paf_exposed_muni_draws_mat[, g_idx]

    # Groups with no cases have all-NA draws. Return NA rather than an error.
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

  # Global result: keep draws for the convergence plot
  if (!by_year && !by_municipality && is.null(by_group) && n_groups == 1) {
    attr(out, "paf_draws") <- paf_draws_mat[, 1]
    attr(out, "paf_running_mean") <- cumsum(paf_draws_mat[, 1]) / seq_len(n_draws)
    attr(out, "an_draws") <- an_draws_mat[, 1]
  }

  out
}


#' Plot MC convergence diagnostic for PAF draws.
#'
#' Running mean of the PAF across Monte Carlo draws, to judge whether
#' \code{n_draws} is large enough.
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
#'   saved: \code{{prefix}_paf.png} and \code{{prefix}_an.png}.
#' @param title_suffix  Optional string appended to plot titles.
#' @param munis_sf  Optional pre-loaded \code{geobr::read_municipality()}
#'   sf object. If NULL, downloaded.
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

  # Join on the 6-digit municipality code (geobr uses 7 digits)
  paf_muni <- paf_muni %>%
    dplyr::mutate(code_municip = as.numeric(code_municip))

  map_df <- munis_sf %>%
    dplyr::mutate(code_municip = as.numeric(floor(code_muni / 10))) %>%
    dplyr::left_join(paf_muni, by = "code_municip")

  # Zero or NA PAF is drawn grey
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
#' maps PAF (%), the exposed-only PAFs and the attributable number (AN),
#' with each value printed on its biome.
#'
#' @param paf_biome  Tibble from \code{attributable_paf_bam()} with a
#'   \code{group} column containing biome names (matching geobr's
#'   \code{name_biome}).
#' @param path_prefix  File path prefix (without extension).
#' @param title_suffix  Optional string appended to plot titles.
#' @param biomes_sf  Optional pre-loaded \code{geobr::read_biomes()} sf
#'   object. If NULL, read from the local geobr cache or downloaded.
#' @param states_sf  Optional pre-loaded \code{geobr::read_state()} for
#'   state borders overlay.
#' @param formats  File formats to save (\code{"pdf"}, \code{"png"}).
#' @param caption  Optional plot caption, e.g. to note that biomes in a
#'   merged group share one coefficient block.
#' @export
plot_paf_biome_map <- function(paf_biome,
                               path_prefix,
                               title_suffix = "",
                               biomes_sf  = NULL,
                               states_sf  = NULL,
                               formats    = c("pdf", "png"),
                               caption    = NULL) {

  formats <- match.arg(formats, choices = c("pdf", "png"), several.ok = TRUE)

  # Prefer the local geobr cache (written by cached_geobr_layer()). The geobr
  # server is sometimes unreachable and then returns NULL.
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
  # magma for AN, inferno for PAF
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
