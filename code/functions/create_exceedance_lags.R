# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham, mui.k.pham@gmail.com
# Date: Nov 2025
# Title: create_exceedance_lags() function
# ============================================================================ #

# ------------------------------------------------------------------------------
#' Build lagged exceedance-day features
#'
#' @description
#' Turns a monthly exceedance-day count (days in the month above a threshold)
#' into lagged exposure columns. The manuscript panel uses `mode =
#' "distributed"`; the other modes exist for sensitivity work.
#'
#' \itemize{
#'   \item \strong{distributed}: one column per lag k, \eqn{X^{(k)}_t = x_{t-k}},
#'     named `<type>_exceed<threshold>_dist_lag<k>mo`. These are the columns the
#'     penalized spline DLM projects onto its lag basis.
#'   \item \strong{collapsed}: rolling sum over the window,
#'     \eqn{X^{(L)}_t = \sum_{k=1}^{L} x_{t-k}}, named
#'     `<type>_exceed<threshold>_lag<L>mo`.
#'   \item \strong{weighted}: as collapsed, but with user-supplied weights
#'     (normalised to sum to 1); named `..._wDL<L>mo`.
#'   \item \strong{pdl}: polynomial distributed lag, weights from
#'     `compute_pdl_weights()`; named `..._PDL<L>mo_d<degree>`. The weights are
#'     stored as an attribute on the returned data frame.
#'   \item \strong{lead} / \strong{distributed_lead}: the same constructions
#'     over months t+1 .. t+L, for the future-exposure falsification check.
#' }
#'
#' For each threshold `thr` the input column is `paste0(var_name, thr)` — with
#' `var_name = "days_above_"` and `thr = 25`, that is `days_above_25`.
#'
#' Rows are shifted within municipality by `get_lag_matrix()`, so the data must
#' be sorted with `arrange(code_municip, date_month)` first. Lags that reach
#' past the start of a municipality's series are NA, and any window containing
#' an NA yields NA rather than a partially observed exposure.
#'
#' @param data Data frame holding the exceedance-count columns.
#' @param type Pollutant label, used only for naming: non-alphanumerics are
#'   stripped and the result lowercased ("PM2.5" -> "pm25").
#' @param var_name Prefix of the input exceedance-count columns.
#' @param thresholds Numeric vector of thresholds to process.
#' @param lag_months Integer vector of lag-window lengths in months.
#' @param mode One of "collapsed", "distributed", "weighted", "pdl", "lead",
#'   "distributed_lead".
#' @param weights Weights for `mode = "weighted"`; length must match the lag
#'   window.
#' @param pdl_degree,pdl_far_end Polynomial degree and endpoint constraint for
#'   `mode = "pdl"`.
#' @param include_lag0 Include the current month in the distributed, weighted
#'   and PDL constructions. Default FALSE (past months only).
#' @param raw_poly Unused; retained so older call sites keep working.
#' @param name_sep Separator for the generated column names.
#' @param verbose Print progress.
#'
#' @return `data` with the new lag columns added.
#'
#' @examples
#' \dontrun{
#' panel <- panel %>%
#'   arrange(code_municip, date_month) %>%
#'   create_exceedance_lags(
#'     type = "PM2.5", var_name = "days_above_",
#'     thresholds = c(15, 25, 35), lag_months = 24,
#'     mode = "distributed"
#'   )
#' }
#'
#' @export
create_exceedance_lags <- function(data,
                                   type = "PM2.5",
                                   var_name = "days_above",
                                   thresholds = TEST_PM25_THRESHOLDS,
                                   lag_months = PM25_LAG_MONTHS,
                                   mode = c("collapsed", "distributed", "weighted",
                                            "pdl", "lead", "distributed_lead"),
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

  if (verbose) cat(type, "exceedance terms created\n\n")
  data
}

# ------------------------------------------------------------------------------
#' Apply create_exceedance_lags() over several exposure specifications.
#'
#' @param .df Data frame holding the exceedance-count columns of every spec.
#' @param specs List of lists, each with `type`, `var_name`, `thresholds` and
#'   `lag_months`.
#' @param ... Forwarded to `create_exceedance_lags()` (`mode`, `verbose`, ...),
#'   so one mode applies to all specs.
#' @return `.df` with the lag columns of every spec added.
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
