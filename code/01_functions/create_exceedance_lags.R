# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Date: Nov 2025
# Title: create_exceedance_lags() function
# ============================================================================ #

#' Create exceedance lag features (collapsed, distributed, weighted, polynomial
#' distributed or lead terms)
#'
#' @description
#' `create_exceedance_lags()` builds lagged features from monthly exceedance
#' counts (days per month above a threshold). Modes:
#'
#' \itemize{
#'   \item \strong{collapsed}: rolling \emph{sum} of exceedance days over a lag window.
#'   \item \strong{weighted}: \emph{weighted sum} with user-supplied weights over a lag window.
#'   \item \strong{distributed}: one lag term per lag month.
#'   \item \strong{pdl}: \emph{polynomial distributed lag}, a weighted sum with
#'   weights constrained to a polynomial over lag.
#'   \item \strong{lead}: rolling \emph{sum} of \emph{future} exceedance days
#'   (months t+1 to t+L), for a negative-control exposure check. Future exposure
#'   should not predict current disease.
#'   \item \strong{distributed_lead}: one lead term per future month.
#' }
#'
#' Lags are taken within \code{code_municip} in row order (via
#' \code{get_lag_matrix()}), so sort with `arrange(code_municip, date_month)`
#' before calling.
#'
#' @details
#' \strong{Input exceedance variables}
#'
#' For each threshold in `thresholds`, the input column is
#' `paste0(var_name, threshold)`, e.g. \code{days_above25} for
#' `var_name = "days_above"` and `threshold = 25`. It holds the \emph{monthly
#' count} of days above the threshold.
#'
#' \strong{Mode = "collapsed"} (rolling sum)
#'
#' For each window length \eqn{L} in `lag_months`:
#' \deqn{X^{(L)}_t = \sum_{k=1}^{L} x_{t-k}}
#' where \eqn{x_{t-k}} is the exceedance-day count in month \eqn{t-k}, i.e.
#' the burden over the prior \eqn{L} months (lag 0 excluded).
#'
#' Output name: \code{<type>_exceed<threshold>_lag<L>mo}, with `type` reduced
#' to lower-case alphanumerics (e.g. \code{"PM2.5"} -> \code{"pm25"}).
#'
#' \strong{Mode = "distributed"} (individual lags)
#'
#' For each lag \eqn{k} in \eqn{1,\dots,L} (or \eqn{0,\dots,L} if
#' `include_lag0 = TRUE`):
#' \deqn{X^{(k)}_t = x_{t-k}}
#'
#' Output name: \code{<type>_exceed<threshold>_dist_lag<k>mo}.
#'
#' With several values in `lag_months`, shorter lags are rewritten with the
#' same values.
#'
#' \strong{Mode = "weighted"} (custom weighted sum)
#'
#' For each window length \eqn{L}:
#' \deqn{X^{(L)}_t = \sum_{k \in \mathcal{K}} w_k \cdot x_{t-k}}
#' with user-supplied \eqn{w_k} and \eqn{\mathcal{K} = \{1,\dots,L\}} (plus 0
#' if `include_lag0 = TRUE`).
#'
#' Output name: \code{<type>_exceed<threshold>_wDL<L>mo}.
#'
#' \strong{Mode = "pdl"} (polynomial distributed lag)
#'
#' Same weighted sum, with weights from `compute_pdl_weights()` that follow a
#' polynomial of the given degree and endpoint constraint. This reduces
#' collinearity across lags.
#'
#' Output name: \code{<type>_exceed<threshold>_PDL<L>mo_d<degree>}.
#'
#' The weights are stored as an attribute on the returned data frame so the
#' implied lag-response curve can be reconstructed.
#'
#' \strong{Missingness}
#'
#' - Collapsed and lead sums use \code{rowSums(..., na.rm = FALSE)}, so a
#'   window with any missing month is \code{NA}.
#' - Other modes: a term is \code{NA} where the underlying lagged value is
#'   missing, and weighted sums are \code{NA} if any lagged value is.
#'
#' @param data Data frame with exceedance-count columns (e.g. \code{days_above25}),
#'   sorted so that lags follow the time order within units.
#' @param type Character. Exposure label used only in output names
#'   (e.g. \code{"PM2.5"}, \code{"NO2"}). Lower-cased, non-alphanumerics removed.
#' @param var_name Character. Prefix of the input count columns: the column
#'   for threshold \code{thr} is \code{paste0(var_name, thr)}.
#' @param thresholds Numeric vector of thresholds (e.g. \code{c(25, 35)}).
#' @param lag_months Integer vector of lag window lengths in months (e.g. \code{c(6, 12, 18)}).
#' @param mode Character. One of \code{"collapsed"}, \code{"distributed"},
#'   \code{"weighted"}, \code{"pdl"}, \code{"lead"}, \code{"distributed_lead"}.
#' @param weights Numeric weights for \code{mode = "weighted"}, one per lag in
#'   the window (L + 1 if \code{include_lag0 = TRUE}, else L). Rescaled to sum to 1.
#' @param pdl_degree Integer. Polynomial degree for \code{mode = "pdl"} (usually 2 or 3).
#' @param pdl_far_end Character. PDL endpoint constraint: \code{"left"},
#'   \code{"right"}, \code{"both"} or \code{"none"}. \code{"right"} (default)
#'   sets the weight at the maximum lag to 0.
#' @param include_lag0 Logical. Include lag 0 (current month) in distributed,
#'   weighted and PDL terms. Default \code{FALSE}: past months only
#'   (\eqn{t-1} to \eqn{t-L}).
#' @param raw_poly Logical. Not used.
#' @param name_sep Character. Separator in new variable names (default \code{"_"}).
#' @param verbose Logical. Print progress messages.
#'
#' @return The data frame with the new columns. In \code{mode = "pdl"}, the
#'   weights for each (type, threshold, L) are stored as attributes.
#'
#' @note Requires \code{get_lag_matrix()}, \code{reset_lag_cache_for()} and,
#'   for PDL mode, \code{compute_pdl_weights()} from \code{lag_helpers.R}.
#'
#' @examples
#' \dontrun{
#' library(dplyr)
#'
#' # Collapsed rolling sums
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
#' # Quadratic PDL with weights declining to 0 at the far end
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
    # Input column, e.g. days_above25
    days_var <- paste0(var_name, threshold)

    if (!days_var %in% names(data)) {
      warning("Variable ", days_var, " not found in data. Skipping.")
      next
    }

    if (verbose) cat("  Threshold", threshold, ":", lag_months, "months\n")

    # One cached shift matrix covering all lag_months.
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
          source(file.path(dirname(parent.frame()$ofile), "lag_functions.R"))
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

    # Free this variable's cached lag matrix.
    reset_lag_cache_for(days_var)
  }

  if (verbose) cat("✓", type, "exceedance terms created\n\n")
  data
}

# ------------------------------------------------------------------------------
# Wrapper: exceedance lags for several exposures
# ------------------------------------------------------------------------------
#' Add exceedance lag features for multiple exposure specifications
#'
#' @description
#' `add_exceedance_lags_all()` calls `create_exceedance_lags()` once per
#' specification (one per exposure), e.g. PM2.5, NO2 and CO with different
#' input prefixes, thresholds and lag windows. Extra arguments (`...`), such
#' as \code{mode}, apply to all specs.
#'
#' @param .df Data frame with the exceedance-count columns for each spec,
#'   sorted (and grouped) by unit and time.
#' @param specs List of lists. Each element contains at least:
#'   \itemize{
#'     \item \code{type}: character label used for naming (e.g., "PM2.5")
#'     \item \code{var_name}: prefix of the input count columns (e.g. "days_above")
#'     \item \code{thresholds}: numeric vector of thresholds
#'     \item \code{lag_months}: integer vector of lag window lengths
#'   }
#' @param ... Further arguments passed to `create_exceedance_lags()`
#'   (\code{mode}, \code{pdl_degree}, \code{include_lag0}, \code{verbose}, ...).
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
