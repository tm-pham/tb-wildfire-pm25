# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham, mui.k.pham@gmail.com
# Date: Nov 2025
# Title: create_var_lags function
# ============================================================================ #
# ------------------------------------------------------------------------------
#' Create variable lags (simple, distributed, or polynomial distributed)
# ------------------------------------------------------------------------------
#'
#' @param data Grouped data frame
#' @param var Name of variable to lag
#' @param new_var Prefix for new variable names
#' @param var_name Human-readable variable name (for messages)
#' @param max_lag Maximum lag to create
#' @param lag_type Type of lag: "simple", "distributed", or "pdl" (polynomial distributed lag)
#' @param weights Custom weights for distributed lags (optional, used when lag_type = "distributed")
#' @param pdl_degree Polynomial degree for PDL (default 2 for quadratic, used when lag_type = "pdl")
#' @param pdl_far_end Endpoint constraint for PDL: "left", "right", "both", or "none" (default "right")
#' @return Data frame with new lagged columns
#'
#' @note This function depends on helper functions from \code{lag_helpers.R}.
#'   For distributed and PDL modes, the following functions must be available:
#'   \itemize{
#'     \item \code{compute_pdl_weights()} - Computes polynomial distributed lag weights
#'     \item \code{apply_distributed_lag()} - Applies weights to create distributed lags
#'   }
#'   Make sure to source \code{lag_helpers.R} before using this function.
#'
#' @examples
#' # Simple lags (original behavior)
#' data <- create_var_lags(data, var = "avg_temp", max_lag = 5, lag_type = "simple")
#'
#' # Distributed lag with custom weights
#' data <- create_var_lags(data,
#'   var = "avg_temp", max_lag = 5,
#'   lag_type = "distributed", weights = c(0.1, 0.2, 0.3, 0.2, 0.1, 0.1)
#' )
#'
#' # Polynomial distributed lag (quadratic, declining to 0 at far end)
#' data <- create_var_lags(data,
#'   var = "avg_temp", max_lag = 5,
#'   lag_type = "pdl", pdl_degree = 2, pdl_far_end = "right"
#' )
#'
create_var_lags <- function(data,
                            var = "avg_temp",
                            new_var = "temp_lag",
                            var_name = "temperature",
                            max_lag = 5,
                            lag_type = "simple",
                            weights = NULL,
                            pdl_degree = 2,
                            pdl_far_end = "right") {
  # Validate lag_type
  lag_type <- match.arg(lag_type, c("simple", "distributed", "pdl"))

  if (lag_type == "simple") {
    # Original behavior: create individual lags
    cat("Creating ", var_name, " lags: 1 to", max_lag, "months (simple)\n")

    for (i in 1:max_lag) {
      new_var_name <- paste0(new_var, i)
      data[[new_var_name]] <- dplyr::lag(data[[var]], n = i)
    }
  } else if (lag_type == "distributed") {
    # Distributed lag with custom weights
    if (is.null(weights)) {
      stop("For distributed lags, you must provide 'weights' vector")
    }

    if (length(weights) != max_lag + 1) {
      stop("Weights vector must have length max_lag + 1 (for lags 0 to max_lag)")
    }

    if (abs(sum(weights) - 1) > 1e-6) {
      warning("Weights do not sum to 1, normalizing...")
      weights <- weights / sum(weights)
    }

    cat("Creating ", var_name, " distributed lag (max_lag =", max_lag, ")\n")
    cat("  Weights:", paste(round(weights, 3), collapse = ", "), "\n")

    new_var_name <- paste0(new_var, "DL", max_lag)
    data[[new_var_name]] <- apply_distributed_lag(data, var, weights)
  } else if (lag_type == "pdl") {
    # Polynomial distributed lag
    cat("Creating ", var_name, " polynomial distributed lag (max_lag =", max_lag, ")\n")
    cat("  Polynomial degree:", pdl_degree, "\n")
    cat("  Endpoint constraint:", pdl_far_end, "\n")

    # Compute weights based on polynomial
    weights <- compute_pdl_weights(max_lag, degree = pdl_degree, far_end = pdl_far_end)
    cat("  Computed weights:", paste(round(weights, 3), collapse = ", "), "\n")

    new_var_name <- paste0(new_var, "PDL", max_lag, "_d", pdl_degree)
    data[[new_var_name]] <- apply_distributed_lag(data, var, weights)
  }

  cat("✓ ", var_name, " lags created\n\n")

  return(data)
}
