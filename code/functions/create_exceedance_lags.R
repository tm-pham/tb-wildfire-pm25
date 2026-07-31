# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham, mui.k.pham@gmail.com
# Date: Nov 2025
# Title: create_exceedance_lags() function
# ============================================================================ #

# ------------------------------------------------------------------------------
# Exceedance lag feature creation function
# ------------------------------------------------------------------------------
#' Create exceedance lag features (collapsed, distributed, weighted distributed,
#' or polynomial distributed lags)
#'
#' @description
#' `create_exceedance_lags()` generates lagged exceedance features from monthly exceedance-count
#' variables (e.g., number of days per month above a threshold). It supports five modes:
#'
#' \itemize{
#'   \item \strong{collapsed}: create a rolling \emph{sum} of exceedance days over a lag window
#'   (your original behavior).
#'   \item \strong{weighted}: create a \emph{weighted sum} using custom weights over a lag window.
#'   \item \strong{distributed}: create \emph{separate} lag terms for each lag month.
#'   \item \strong{pdl}: create a \emph{polynomial distributed lag} (PDL) basis representation,
#'   producing a small number of regressors that impose a polynomial structure over lag.
#'   \item \strong{lead}: create a rolling \emph{sum} of \emph{future} exceedance days
#'   (months t+1 through t+L). Used as a negative exposure sensitivity analysis:
#'   if future exposure predicts current disease, it suggests confounding.
#' }
#'
#' The function assumes `data` are already ordered appropriately within each unit
#' (e.g., municipality) and that `dplyr::lag()` is meaningful in the given row order. In panel
#' data workflows, you should typically `arrange(unit_id, time)` and `group_by(unit_id)` before
#' calling this function.
#'
#' @details
#' \strong{Input exceedance variables}
#'
#' For each threshold value in `thresholds`, the function looks for a column named
#' `paste0(var_name, threshold)`. For example, with `var_name = "days_above"` and
#' `threshold = 25`, the expected input column is \code{days_above25}.
#' This column should represent the \emph{monthly count} of days exceeding that threshold.
#'
#' \strong{Mode = "collapsed"} (rolling sum)
#'
#' For each lag window length \eqn{L} in `lag_months`, the function creates:
#' \deqn{X^{(L)}_t = \sum_{k=1}^{L} x_{t-k}}
#' where \eqn{x_{t-k}} is the exceedance-days count in month \eqn{t-k}. This corresponds to the
#' cumulative burden over the prior \eqn{L} months (excluding lag 0 by default).
#'
#' The output variable naming pattern is:
#' \code{<type>_exceed<threshold>_lag<L>mo}, with `type` cleaned to alphanumeric and lower-case
#' (e.g., \code{"PM2.5"} -> \code{"pm25"}).
#'
#' \strong{Mode = "distributed"} (individual lags)
#'
#' For each lag \eqn{k} in \eqn{1,\dots,L} (or \eqn{0,\dots,L} if `include_lag0 = TRUE`), the
#' function creates:
#' \deqn{X^{(k)}_t = x_{t-k}}
#' yielding one column per lag month.
#'
#' The output naming pattern is:
#' \code{<type>_exceed<threshold>_lag<k>mo}.
#'
#' Note: calling this function with multiple values in `lag_months` will (re)create
#' lag columns up to the maximum \eqn{L}; duplicates will be overwritten with identical values.
#'
#' \strong{Mode = "weighted"} (custom weighted sum)
#'
#' Creates a weighted sum of lagged values using custom weights provided in the `weights` parameter.
#' For each lag window length \eqn{L}, the function creates:
#' \deqn{X^{(L)}_t = \sum_{k \in \mathcal{K}} w_k \cdot x_{t-k}}
#' where \eqn{w_k} are user-supplied weights and \eqn{\mathcal{K} = \{1,\dots,L\}} (or includes 0 if `include_lag0 = TRUE`).
#'
#' The output naming pattern is:
#' \code{<type>_exceed<threshold>_wDL<L>mo}.
#'
#' \strong{Mode = "pdl"} (polynomial distributed lag)
#'
#' PDL reduces collinearity by constraining lag weights to follow a polynomial pattern.
#' Weights are computed using the `compute_pdl_weights()` helper function based on the specified
#' polynomial degree and endpoint constraints. The function creates:
#' \deqn{X^{(L)}_t = \sum_{k \in \mathcal{K}} w_k \cdot x_{t-k}}
#' where \eqn{w_k} follow a polynomial pattern and \eqn{\mathcal{K} = \{1,\dots,L\}} (or includes 0 if `include_lag0 = TRUE`).
#'
#' The output naming pattern is:
#' \code{<type>_exceed<threshold>_PDL<L>mo_d<degree>}.
#'
#' The function stores weight metadata as an attribute on the returned data frame to facilitate
#' reconstruction of the implied lag-response curve.
#'
#' \strong{Missingness}
#'
#' - In \code{mode = "collapsed"}, rolling sums use \code{rowSums(..., na.rm = FALSE)}, so if any
#'   required lagged month is missing, the result is \code{NA}. This avoids partially observed
#'   exposure windows.
#' - In \code{mode = "distributed"}, \code{"weighted"}, and \code{"pdl"}, missingness follows from \code{dplyr::lag()}.
#'   Weighted sums will be \code{NA} if any of the underlying lagged values are \code{NA}.
#'
#' @param data A data frame containing exceedance-count columns (e.g., \code{days_above25}).
#'   Data should be pre-sorted (and typically grouped) so that \code{dplyr::lag()} corresponds
#'   to the intended time ordering within units.
#' @param type Character. Pollutant or exposure label used only for naming output variables
#'   (e.g., \code{"PM2.5"}, \code{"NO2"}, \code{"CO"}). Non-alphanumeric characters are removed
#'   and the result is lowercased.
#' @param var_name Character. Base prefix for input exceedance-count variables. For each threshold
#'   \code{thr}, the function expects an input column named \code{paste0(var_name, thr)}.
#'   Example: \code{var_name = "days_above"} and \code{thr = 25} implies \code{days_above25}.
#' @param thresholds Numeric vector of exceedance thresholds to process (e.g., \code{c(25, 35)}).
#' @param lag_months Integer vector of lag window lengths (in months) to process (e.g., \code{c(6, 12, 18)}).
#' @param mode Character. One of \code{"collapsed"}, \code{"distributed"}, \code{"weighted"}, \code{"pdl"}, \code{"lead"}.
#'   See Details for definitions.
#' @param weights Numeric vector of custom weights for \code{mode = "weighted"}. Must have length
#'   equal to the lag window (max_lag + 1 if include_lag0 = TRUE, otherwise max_lag). Weights will be
#'   normalized to sum to 1 if they don't already.
#' @param pdl_degree Integer. Degree of the polynomial used in \code{mode = "pdl"}.
#'   Typical values are 2 or 3.
#' @param pdl_far_end Character. Endpoint constraint for PDL: \code{"left"}, \code{"right"}, \code{"both"}, or \code{"none"}.
#'   Default \code{"right"} forces weight at max_lag to be 0.
#' @param include_lag0 Logical. If \code{TRUE}, include lag 0 (current month) in distributed, weighted, or PDL
#'   constructions. Default \code{FALSE} matches the original collapsed-lag convention of summing
#'   over past months only (\eqn{t-1}...\eqn{t-L}).
#' @param raw_poly Logical. (DEPRECATED for PDL mode - now uses custom weight computation)
#'   Previously passed to \code{stats::poly()} when \code{mode = "pdl"}.
#' @param name_sep Character. Separator used when constructing new variable names (default \code{"_"}).
#' @param verbose Logical. If \code{TRUE}, print progress messages.
#'
#' @return A data frame with newly added columns corresponding to the requested lag features.
#'   In \code{mode = "pdl"}, additional weight metadata is stored as attributes on the returned
#'   data frame for each (type, threshold, L) combination.
#'
#' @note This function depends on helper functions from \code{lag_helpers.R}.
#'   For weighted and PDL modes, the following functions must be available:
#'   \itemize{
#'     \item \code{compute_pdl_weights()} - Computes polynomial distributed lag weights
#'     \item \code{apply_distributed_lag()} - Applies weights to create distributed lags (used internally in weighted mode)
#'   }
#'   Make sure to source \code{lag_helpers.R} before using this function with weighted or PDL modes.
#'
#' @examples
#' \dontrun{
#' library(dplyr)
#'
#' # Collapsed rolling sums (original behavior)
#' df2 <- df %>%
#'   arrange(code_municip, date_month) %>%
#'   group_by(code_municip) %>%
#'   create_exceedance_lags(
#'     type = "PM2.5", var_name = "days_above",
#'     thresholds = c(25, 35), lag_months = c(6, 12),
#'     mode = "collapsed"
#'   ) %>%
#'   ungroup()
#'
#' # Distributed lags (one column per lag month)
#' df3 <- df %>%
#'   arrange(code_municip, date_month) %>%
#'   group_by(code_municip) %>%
#'   create_exceedance_lags(
#'     type = "NO2", var_name = "no2_days_above",
#'     thresholds = c(25), lag_months = c(6),
#'     mode = "distributed"
#'   ) %>%
#'   ungroup()
#'
#' # Weighted distributed lags with custom weights
#' custom_weights <- c(0.05, 0.1, 0.15, 0.2, 0.25, 0.25) # for lags 1-6
#' df4 <- df %>%
#'   arrange(code_municip, date_month) %>%
#'   group_by(code_municip) %>%
#'   create_exceedance_lags(
#'     type = "PM2.5", var_name = "days_above",
#'     thresholds = c(25), lag_months = c(6),
#'     mode = "weighted", weights = custom_weights
#'   ) %>%
#'   ungroup()
#'
#' # Polynomial distributed lags (quadratic with weights declining to 0 at far end)
#' df5 <- df %>%
#'   arrange(code_municip, date_month) %>%
#'   group_by(code_municip) %>%
#'   create_exceedance_lags(
#'     type = "PM2.5", var_name = "days_above",
#'     thresholds = c(25), lag_months = c(12),
#'     mode = "pdl", pdl_degree = 2, pdl_far_end = "right"
#'   ) %>%
#'   ungroup()
#' }
#'
#' @export
create_exceedance_lags <- function(data,
                                   type = "PM2.5",
                                   var_name = "days_above",
                                   thresholds = TEST_PM25_THRESHOLDS,
                                   lag_months = PM25_LAG_MONTHS,
                                   # NEW:
                                   mode = c("collapsed", "distributed", "weighted", "pdl", "lead", "distributed_lead"),
                                   weights = NULL,
                                   pdl_degree = PDL_DEGREE,
                                   pdl_far_end = "right",
                                   include_lag0 = FALSE,
                                   raw_poly = TRUE,
                                   name_sep = "_",
                                   verbose = TRUE) {
  mode <- match.arg(mode)
  type_clean <- tolower(gsub("[^A-Za-z0-9]", "", type))

  if (verbose) cat("Creating", type, "exceedance terms (mode =", mode, ")...\n")

  is_lead <- mode %in% c("lead", "distributed_lead")
  dir_label <- if (is_lead) "lead" else "lag"

  for (threshold in thresholds) {
    # Input variable in original data: e.g. days_above25
    days_var <- paste0(var_name, threshold)

    if (!days_var %in% names(data)) {
      warning("Variable ", days_var, " not found in data. Skipping.")
      next
    }

    if (verbose) cat("  Threshold", threshold, ":", lag_months, "months\n")

    # Build a single cached shift matrix covering all lag_months at once.
    max_L <- max(lag_months)
    M <- get_lag_matrix(data, days_var, max_L, direction = dir_label)

    for (L in lag_months) {
      if (mode == "collapsed") {
        new_var <- paste0(type_clean, name_sep, "exceed", threshold,
                          name_sep, "lag", L, "mo")
        data[[new_var]] <- rowSums(M[, seq_len(L), drop = FALSE], na.rm = FALSE)

      } else if (mode == "distributed") {
        lags <- if (include_lag0) 0:L else 1:L
        for (k in lags) {
          new_var <- paste0(type_clean, name_sep, "exceed", threshold,
                            name_sep, "dist", name_sep, "lag", k, "mo")
          data[[new_var]] <- if (k == 0) data[[days_var]] else M[, k]
        }

      } else if (mode == "weighted") {
        if (is.null(weights)) {
          stop("For weighted lags, you must provide 'weights' vector")
        }
        lags <- if (include_lag0) 0:L else 1:L
        if (length(weights) != length(lags)) {
          stop("Weights vector must have length equal to the lag window (length = ",
               length(lags), ")")
        }
        if (abs(sum(weights) - 1) > 1e-6) {
          if (verbose) cat("    Normalizing weights to sum to 1\n")
          weights <- weights / sum(weights)
        }
        if (verbose) cat("    Weights:", paste(round(weights, 3), collapse = ", "), "\n")

        new_var <- paste0(type_clean, name_sep, "exceed", threshold,
                          name_sep, "wDL", L, "mo")

        if (include_lag0) {
          data[[new_var]] <- as.numeric(
            weights[1] * data[[days_var]] +
              M[, seq_len(L), drop = FALSE] %*% weights[-1]
          )
        } else {
          data[[new_var]] <- as.numeric(
            M[, seq_len(L), drop = FALSE] %*% weights
          )
        }

      } else if (mode == "pdl") {
        if (!exists("compute_pdl_weights")) {
          source(here::here("code", "functions", "lag_helpers.R"))
        }
        pdl_weights <- compute_pdl_weights(max_lag = L, degree = pdl_degree, far_end = pdl_far_end)
        if (!include_lag0) {
          pdl_weights <- pdl_weights[-1]
          pdl_weights <- pdl_weights / sum(pdl_weights)
        }
        if (verbose) {
          cat("    PDL degree:", pdl_degree, "| Endpoint constraint:", pdl_far_end, "\n")
          cat("    Computed weights:", paste(round(pdl_weights, 3), collapse = ", "), "\n")
        }

        new_var <- paste0(
          type_clean, name_sep, "exceed", threshold, name_sep,
          "PDL", L, "mo", name_sep, "d", pdl_degree
        )

        lags <- if (include_lag0) 0:L else 1:L
        if (include_lag0) {
          data[[new_var]] <- as.numeric(
            pdl_weights[1] * data[[days_var]] +
              M[, seq_len(L), drop = FALSE] %*% pdl_weights[-1]
          )
        } else {
          data[[new_var]] <- as.numeric(
            M[, seq_len(L), drop = FALSE] %*% pdl_weights
          )
        }

        attr(data, paste0(type_clean, "_exceed", threshold, "_pdl",
                          pdl_degree, "_lag", L, "mo")) <-
          list(
            type = type, threshold = threshold, L = L, lags = lags,
            degree = pdl_degree, far_end = pdl_far_end,
            weights = pdl_weights, days_var = days_var
          )

      } else if (mode == "lead") {
        new_var <- paste0(type_clean, name_sep, "exceed", threshold,
                          name_sep, "lead", L, "mo")
        data[[new_var]] <- rowSums(M[, seq_len(L), drop = FALSE], na.rm = FALSE)

      } else if (mode == "distributed_lead") {
        for (k in 1:L) {
          new_var <- paste0(type_clean, name_sep, "exceed", threshold,
                            name_sep, "dist", name_sep, "lead", k, "mo")
          data[[new_var]] <- M[, k]
        }
      }
    }

    # Done with this threshold's source variable — free its lag matrix.
    reset_lag_cache_for(days_var)
  }

  if (verbose) cat("✓", type, "exceedance terms created\n\n")
  data
}

# ------------------------------------------------------------------------------
# Wrapper to add all exceedance lags based on specs
# ------------------------------------------------------------------------------
#' Add exceedance lag features for multiple exposure specifications
#'
#' @description
#' `add_exceedance_lags_all()` applies `create_exceedance_lags()` repeatedly using a list of
#' specification objects (one per exposure/pollutant). This provides a convenient way to generate
#' exceedance lag features for multiple pollutants (e.g., PM2.5, NO2, CO) with different input
#' column prefixes, thresholds, and lag windows.
#'
#' This wrapper forwards any additional arguments (`...`) to `create_exceedance_lags()`, which
#' allows you to switch between \code{mode = "collapsed"}, \code{mode = "distributed"}, and
#' \code{mode = "pdl"} globally across all specs.
#'
#' @param .df A data frame containing the exceedance-count columns needed by each spec.
#'   Typically pre-sorted and grouped prior to calling the wrapper (if lags are computed within units).
#' @param specs A list of lists. Each element must contain at least:
#'   \itemize{
#'     \item \code{type}: character label used for naming (e.g., "PM2.5")
#'     \item \code{var_name}: base prefix for input exceedance-count variables (e.g., "days_above")
#'     \item \code{thresholds}: numeric vector of thresholds
#'     \item \code{lag_months}: integer vector of lag window lengths
#'   }
#' @param ... Additional arguments forwarded to `create_exceedance_lags()`, such as
#'   \code{mode}, \code{pdl_degree}, \code{include_lag0}, \code{raw_poly}, \code{verbose}, etc.
#'
#' @return A data frame with exceedance lag features added for all specs.
#'
#' @examples
#' \dontrun{
#' library(dplyr)
#' library(purrr)
#'
#' specs <- list(
#'   list(type = "PM2.5", var_name = "days_above", thresholds = c(25, 35), lag_months = c(6, 12)),
#'   list(type = "NO2", var_name = "no2_days_above", thresholds = c(25), lag_months = c(6, 12)),
#'   list(type = "CO", var_name = "co_days_above", thresholds = c(10), lag_months = c(6, 12))
#' )
#'
#' df2 <- df %>%
#'   arrange(code_municip, date_month) %>%
#'   group_by(code_municip) %>%
#'   add_exceedance_lags_all(specs, mode = "collapsed") %>%
#'   ungroup()
#'
#' df3 <- df %>%
#'   arrange(code_municip, date_month) %>%
#'   group_by(code_municip) %>%
#'   add_exceedance_lags_all(specs, mode = "pdl", pdl_degree = 3) %>%
#'   ungroup()
#' }
#'
#' @export
add_exceedance_lags_all <- function(.df, specs, ...) {
  purrr::reduce(
    specs,
    .init = .df,
    .f = function(d, s) {
      do.call(
        create_exceedance_lags,
        c(
          list(data = d),
          s,
          list(...)
        )
      )
    }
  )
}
