# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham, mui.k.pham@gmail.com
# Date: Nov 2025
# Title: Lag Creation Helper Functions
# ============================================================================ #

# ==============================================================================
# Lag-matrix cache + builder
# ------------------------------------------------------------------------------
# Per-row reductions (rowSums for collapsed, rowMeans for mean, rowMaxs for max,
# rowQuantiles for q90, etc.) share an N x max_lag shift matrix per
# (source variable, direction). Building that matrix once and slicing it for
# every metric is the speedup over the original
# lapply(1:p, dplyr::lag) %>% cbind() %>% apply() pattern.
#
# Backend: flat shift on the underlying vector with vectorised NA-stamping at
# group boundaries. Faster than data.table::shift(..., by = group_var) when
# group_var has many levels (per-group dispatch overhead dominates there);
# produces identical output.
#
# Correctness note: the original helpers asserted grouped_df status but called
# dplyr::lag on an extracted vector — which ignores grouping and silently leaks
# values across municipality boundaries. This builder inserts NA at boundaries
# instead. The downstream model slices the first MAX_LAG rows per muni so the
# fit is unchanged, but interim lag columns will now have NA at muni boundaries
# rather than leaked values from the previous muni.
#
# Requires: data sorted so rows for the same group_var are contiguous
# (arrange(code_municip, date_month) before calling).
# ==============================================================================

.lag_matrix_cache <- new.env(parent = emptyenv())

# Row-quantile helper, ~85x faster than matrixStats::rowQuantiles on the
# (1.4M x 24) panel — see row_quantile_fast.cpp for the algorithm. Compiled on
# first use rather than on source, so the figure scripts (which only read saved
# model results) do not need a C++ toolchain. Rcpp::sourceCpp caches the build:
# later sessions skip compilation unless the .cpp file changed.
ensure_row_quantile_fast <- function() {
  if (exists("row_quantile_fast", mode = "function")) return(invisible(TRUE))
  if (!requireNamespace("Rcpp", quietly = TRUE)) {
    stop("row_quantile_fast requires the Rcpp package. ",
         "Run install.packages('Rcpp').", call. = FALSE)
  }
  Rcpp::sourceCpp(here::here("code", "functions", "row_quantile_fast.cpp"),
                  env = globalenv())
  invisible(TRUE)
}

#' Reset the lag-matrix cache.
#' @export
reset_lag_cache <- function() {
  rm(list = ls(envir = .lag_matrix_cache), envir = .lag_matrix_cache)
  invisible(NULL)
}

#' Drop cached entries for a specific source variable.
#' @keywords internal
reset_lag_cache_for <- function(var_name) {
  keys <- ls(envir = .lag_matrix_cache)
  pat <- paste0("::", var_name, "::")
  drop_keys <- keys[grepl(pat, keys, fixed = TRUE)]
  if (length(drop_keys) > 0) {
    rm(list = drop_keys, envir = .lag_matrix_cache)
  }
  invisible(NULL)
}

#' Build (or fetch a cached) lag/lead matrix for a variable.
#'
#' Returns an N x max_lag matrix where column k is lag-k (or lead-k) of
#' data[[var_name]] within groups of group_var. Cached by (dataset fingerprint,
#' variable, direction).
#'
#' Construction uses a flat shift on the underlying vector and then stamps NA
#' at rows where the lag would cross a group boundary. This is materially
#' faster than data.table::shift(..., by = group_var) when group_var has many
#' levels (overhead per group dominates), while producing identical output.
#'
#' Dataset fingerprint = (nrow, first/last group key, first/last date) — stable
#' across mutate-only pipelines, invalid once the row set changes.
#'
#' @export
get_lag_matrix <- function(data, var_name, max_lag,
                           direction = c("lag", "lead"),
                           group_var = "code_municip",
                           date_var = "date_month") {
  direction <- match.arg(direction)
  stopifnot(
    is.character(var_name), length(var_name) == 1L,
    var_name %in% names(data),
    group_var %in% names(data),
    max_lag >= 1L
  )

  N <- nrow(data)
  grp <- data[[group_var]]

  fp <- paste(
    N,
    as.character(grp[1L]),
    as.character(grp[N]),
    if (date_var %in% names(data)) as.character(data[[date_var]][1L]) else "",
    if (date_var %in% names(data)) as.character(data[[date_var]][N]) else "",
    sep = ":"
  )
  key <- paste(fp, var_name, direction, sep = "::")

  cached <- .lag_matrix_cache[[key]]
  if (!is.null(cached) && ncol(cached) >= max_lag) {
    return(cached[, seq_len(max_lag), drop = FALSE])
  }

  # Contiguity check — cheap; catches the common "forgot to arrange()" footgun.
  runs <- rle(if (is.factor(grp)) as.integer(grp) else as.character(grp))
  if (anyDuplicated(runs$values)) {
    stop(
      "get_lag_matrix: rows for the same ", group_var,
      " are not contiguous. Call arrange(", group_var,
      ", <date>) before building lags."
    )
  }

  x <- data[[var_name]]
  # 1-indexed within-group position (forward) and within-group position-from-end.
  bnd       <- which(c(TRUE, grp[-1] != grp[-N]))
  run_lens  <- diff(c(bnd, N + 1L))
  grp_start <- rep(bnd, run_lens)
  grp_idx   <- seq_len(N) - grp_start + 1L

  M <- matrix(NA_real_, nrow = N, ncol = max_lag)
  if (direction == "lag") {
    for (k in seq_len(max_lag)) {
      valid <- which(grp_idx > k)
      M[valid, k] <- x[valid - k]
    }
  } else {
    grp_end <- rep(c(bnd[-1] - 1L, N), run_lens)
    grp_rev <- grp_end - seq_len(N) + 1L
    for (k in seq_len(max_lag)) {
      valid <- which(grp_rev > k)
      M[valid, k] <- x[valid + k]
    }
  }

  .lag_matrix_cache[[key]] <- M
  M
}


# ------------------------------------------------------------------------------
#' Create rolling sum lags for multiple periods
# ------------------------------------------------------------------------------
#'
#' @param data Grouped data frame (must be grouped by municipality!)
#' @param var_name Name of variable to lag
#' @param lag_months Vector of lag periods in months
#' @param suffix Suffix for new variable names
#' @return Data frame with new lagged columns
create_rolling_sum_lags <- function(data, var_name, lag_months, suffix = "mo") {
  # Check if data is grouped
  if (!inherits(data, "grouped_df")) {
    stop(
      "Data must be grouped by municipality before creating lags!\n",
      "Use: data %>% group_by(code_municip) %>% create_rolling_sum_lags(...)"
    )
  }

  for (lag_period in lag_months) {
    new_var_name <- paste0(var_name, "_lag", lag_period, suffix)

    # Calculate rolling sum: sum from t-lag_period to t-1
    lag_values <- lapply(1:lag_period, function(i) {
      dplyr::lag(data[[var_name]], n = i)
    })

    # Sum across all lags
    data[[new_var_name]] <- rowSums(do.call(cbind, lag_values), na.rm = FALSE)
  }

  return(data)
}

# ------------------------------------------------------------------------------
#' Create individual lags (not rolling sums)
# ------------------------------------------------------------------------------
#'
#' @param data Grouped data frame
#' @param var_name Name of variable to lag
#' @param lag_months Vector of individual lags
#' @return Data frame with new lagged columns
create_individual_lags <- function(data, var_name, lag_months) {
  if (!inherits(data, "grouped_df")) {
    stop("Data must be grouped by municipality!")
  }

  for (lag_period in lag_months) {
    new_var_name <- paste0(var_name, "_lag", lag_period)
    data[[new_var_name]] <- dplyr::lag(data[[var_name]], n = lag_period)
  }

  return(data)
}

# ------------------------------------------------------------------------------
#' Create all exceedance lags for testing
# ------------------------------------------------------------------------------
#' This function creates lagged cumulative exposure variables that summarize
#' how often air pollution exceeded a given threshold over a past time window.
#' It answers questions like:
#' “In the last 6 months, how many days did PM2.5 exceed 25 µg/m³?”
#' Before this function runs, your data must already contain variables like:
#' - days_above_15
#' - days_above_25
#' - days_above_35
#'
#' @param data Grouped data frame
#' @param type Type of variable (default "PM2.5")
#' @param var_name Name of variable with exceedance days
#' @param thresholds Vector of PM2.5 thresholds
#' @param lag_months Vector of lag periods
#' @return Data frame with all exceedance lags
# create_exceedance_lags <- function(data,
#                                    type = "PM2.5",
#                                    var_name = "days_above",
#                                    thresholds = TEST_PM25_THRESHOLDS,
#                                    lag_months = PM25_LAG_MONTHS) {
#
#   cat("Creating", type, "exceedance lags...\n")
#
#   for (threshold in thresholds) {
#
#     # Variable name in original data
#     days_var <- paste0(var_name, threshold)
#
#     if (!days_var %in% names(data)) {
#       warning("Variable ", days_var, " not found in data. Skipping.")
#       next
#     }
#
#     cat("  Threshold", threshold, "μg/m³:", lag_months, "months\n")
#
#     # Create lags with threshold in name
#     for (lag_period in lag_months) {
#       # Remove special characters from type variable
#       type_clean <- tolower(gsub("[^A-Za-z0-9]", "", type))
#
#       new_var_name <- paste0(type_clean, "_exceed", threshold, "_lag", lag_period, "mo")
#
#       # Calculate rolling sum
#       lag_values <- lapply(1:lag_period, function(i) {
#         dplyr::lag(data[[days_var]], n = i)
#       })
#
#       data[[new_var_name]] <- rowSums(do.call(cbind, lag_values), na.rm = FALSE)
#     }
#   }
#
#   cat("✓", type, "exceedance lags created\n\n")
#
#   return(data)
# }

# ------------------------------------------------------------------------------
# Wrapper to add dose-response metrics (supports mean, max, and quantiles)
# ------------------------------------------------------------------------------
#'
#' @param .df Grouped data frame
#' @param var_name Variable to lag
#' @param lag_periods Vector of lag periods
#' @param metrics Character vector of metrics to compute. Can include:
#'   - "mean": mean of lagged values
#'   - "max": maximum of lagged values
#'   - "min": minimum of lagged values
#'   - "q##" or "p##": quantiles (e.g., "q90" for 90th percentile, "p75" for 75th)
#' @return Data frame with new metric columns
#'
#' @examples
#' # Mean and max
#' data %>% add_dose_response_metrics("temp", c(3, 6), metrics = c("mean", "max"))
#'
#' # 90th percentile
#' data %>% add_dose_response_metrics("temp", c(3, 6), metrics = c("q90"))
#'
#' # Multiple quantiles
#' data %>% add_dose_response_metrics("temp", c(3, 6), metrics = c("mean", "q75", "q90", "q95"))
add_dose_response_metrics <- function(.df, var_name, lag_periods,
                                      metrics = c("mean", "max"),
                                      direction = c("lag", "lead")) {
  direction <- match.arg(direction)

  # Parse metrics to separate standard metrics from quantiles
  standard_metrics <- c("mean", "max", "min")

  # Extract quantile specifications (q## or p##)
  quantile_metrics <- grep("^[qp][0-9]{1,3}$", metrics, value = TRUE, ignore.case = TRUE)
  other_metrics <- setdiff(metrics, quantile_metrics)

  # Validate standard metrics
  invalid_metrics <- setdiff(other_metrics, standard_metrics)
  if (length(invalid_metrics) > 0) {
    stop(
      "Invalid metrics: ", paste(invalid_metrics, collapse = ", "),
      "\nValid options: mean, max, min, or quantiles like q90, p75"
    )
  }

  reduce(
    lag_periods,
    .init = .df,
    .f = function(d, p) {
      d2 <- d

      # Standard metrics
      if ("mean" %in% other_metrics) d2 <- d2 %>% create_mean_lag(var_name = var_name, lag_period = p, direction = direction)
      if ("max" %in% other_metrics) d2 <- d2 %>% create_max_lag(var_name = var_name, lag_period = p, direction = direction)
      if ("min" %in% other_metrics) d2 <- d2 %>% create_min_lag(var_name = var_name, lag_period = p, direction = direction)

      # Quantile metrics
      for (qmetric in quantile_metrics) {
        # Extract quantile value (e.g., "q90" -> 90, "p75" -> 75)
        q_value <- as.numeric(sub("^[qp]", "", qmetric, ignore.case = TRUE))
        d2 <- d2 %>% create_quantile_lag(
          var_name = var_name, lag_period = p,
          quantile = q_value / 100, direction = direction
        )
      }

      d2
    }
  )
}

# ------------------------------------------------------------------------------
# Wrapper to add all dose-response metrics based on specs
# ------------------------------------------------------------------------------
add_dose_metrics_all <- function(.df, specs, metrics = c("mean", "max"),
                                 direction = "lag") {
  reduce(
    specs,
    .init = .df,
    .f = function(d, s) {
      result <- add_dose_response_metrics(
        d,
        var_name = s$var, lag_periods = s$lag_periods,
        metrics = metrics, direction = direction
      )
      # Free this spec's lag matrix; the next spec uses a different var.
      reset_lag_cache_for(s$var)
      result
    }
  )
}


# ------------------------------------------------------------------------------
#' Compute polynomial distributed lag weights (Almon lags)
# ------------------------------------------------------------------------------
#'
#' @param max_lag Maximum lag period
#' @param degree Polynomial degree (e.g., 2 for quadratic, 3 for cubic)
#' @param far_end Constraint: "left" (lag 0), "right" (max_lag), "both", or "none"
#' @return Vector of normalized weights summing to 1
compute_pdl_weights <- function(max_lag, degree = 2, far_end = "right") {
  # Create lags 0 to max_lag
  lags <- 0:max_lag

  # Build polynomial matrix (Vandermonde matrix)
  poly_matrix <- outer(lags, 0:degree, "^")

  # Apply endpoint constraints
  if (far_end == "right") {
    # Force weight at max_lag to be 0
    constraint_matrix <- matrix(max_lag^(0:degree), nrow = 1)
    poly_matrix <- rbind(poly_matrix[-nrow(poly_matrix), ], constraint_matrix)
    weights_raw <- poly_matrix %*% c(rep(1, degree), 0)
    weights_raw[length(weights_raw)] <- 0
  } else if (far_end == "left") {
    # Force weight at lag 0 to be 0
    constraint_matrix <- matrix(0^(0:degree), nrow = 1)
    poly_matrix <- rbind(constraint_matrix, poly_matrix[-1, ])
    weights_raw <- poly_matrix %*% c(0, rep(1, degree))
    weights_raw[1] <- 0
  } else if (far_end == "both") {
    # Force both endpoints to be 0
    weights_raw <- lags * (max_lag - lags)
    if (degree > 1) {
      weights_raw <- weights_raw^degree
    }
  } else {
    # No endpoint constraints - use simple polynomial
    weights_raw <- (max_lag - lags)^degree
  }

  # Normalize to sum to 1
  weights <- as.numeric(weights_raw) / sum(weights_raw)
  return(weights)
}

# ------------------------------------------------------------------------------
#' Apply distributed lag with given weights
# ------------------------------------------------------------------------------
#'
#' @param data Grouped data frame
#' @param var Variable name to apply distributed lag to
#' @param weights Vector of weights (length = max_lag + 1, for lags 0 to max_lag)
#' @return Vector of weighted lag values
apply_distributed_lag <- function(data, var, weights) {
  max_lag <- length(weights) - 1

  # Create all lag values (including lag 0 = current value)
  lag_values <- lapply(0:max_lag, function(i) {
    if (i == 0) {
      data[[var]]
    } else {
      dplyr::lag(data[[var]], n = i)
    }
  })

  # Apply weights element-wise
  weighted_lags <- Map("*", lag_values, weights)

  # Sum across all weighted lags
  result <- Reduce("+", weighted_lags)

  return(result)
}


#' Verify lags were created correctly
#'
#' @param data Data frame with lags
#' @param municip_id Sample municipality to check
verify_lags <- function(data, municip_id = NULL) {
  cat("\n🔍 Verifying lag creation...\n")

  # Select a municipality
  if (is.null(municip_id)) {
    municip_id <- sample(unique(data$code_municip), 1)
  }

  cat("Checking municipality:", municip_id, "\n\n")

  # Get data for this municipality
  municip_data <- data %>%
    filter(code_municip == municip_id) %>%
    arrange(date_month) %>%
    select(date_month, days_above_35, starts_with("pm25_exceed35")) %>%
    head(20)

  print(municip_data)

  # Manual check: calculate lag12 manually
  if ("pm25_exceed35_lag12mo" %in% names(municip_data)) {
    cat("\n📊 Manual verification for lag 12:\n")

    # For row 13, lag12 should equal sum of rows 1-12 of days_above_35
    if (nrow(municip_data) >= 13) {
      manual_sum <- sum(municip_data$days_above_35[1:12], na.rm = TRUE)
      computed_lag <- municip_data$pm25_exceed35_lag12mo[13]

      cat("  Row 13 manual sum (rows 1-12):", manual_sum, "\n")
      cat("  Row 13 computed lag12:", computed_lag, "\n")

      if (abs(manual_sum - computed_lag) < 0.001) {
        cat("  ✓ Lag calculation CORRECT\n")
      } else {
        cat("  ✗ Lag calculation INCORRECT - check grouping!\n")
      }
    }
  }

  cat("\n")
}

# ------------------------------------------------------------------------------
#' Create mean of lagged values
# ------------------------------------------------------------------------------
#'
#' @param data Grouped data frame
#' @param var_name Variable to lag
#' @param lag_period Number of months to average over
#' @param suffix Suffix for new variable name
#' @return Data frame with new mean lag variable
create_mean_lag <- function(data, var_name, lag_period, suffix = "mo",
                            direction = "lag") {
  dir_label <- if (direction == "lead") "lead" else "lag"
  new_var_name <- paste0(var_name, "_mean_", dir_label, lag_period, suffix)

  cat("  Creating", new_var_name, "\n")

  M <- get_lag_matrix(data, var_name, lag_period, direction = dir_label)
  data[[new_var_name]] <- rowSums(M, na.rm = FALSE) / lag_period

  return(data)
}

# ------------------------------------------------------------------------------
#' Create maximum of lagged values
# ------------------------------------------------------------------------------
#'
#' @param data Grouped data frame
#' @param var_name Variable to lag
#' @param lag_period Number of months to check for maximum
#' @param suffix Suffix for new variable name
#' @return Data frame with new max lag variable
create_max_lag <- function(data, var_name, lag_period, suffix = "mo",
                           direction = "lag") {
  dir_label <- if (direction == "lead") "lead" else "lag"
  new_var_name <- paste0(var_name, "_max_", dir_label, lag_period, suffix)

  cat("  Creating", new_var_name, "\n")

  M <- get_lag_matrix(data, var_name, lag_period, direction = dir_label)
  data[[new_var_name]] <- matrixStats::rowMaxs(M, na.rm = TRUE)

  return(data)
}

# ------------------------------------------------------------------------------
#' Create minimum of lagged values
# ------------------------------------------------------------------------------
#'
#' @param data Grouped data frame
#' @param var_name Variable to lag
#' @param lag_period Number of months to check for minimum
#' @param suffix Suffix for new variable name
#' @return Data frame with new min lag variable
create_min_lag <- function(data, var_name, lag_period, suffix = "mo",
                           direction = "lag") {
  dir_label <- if (direction == "lead") "lead" else "lag"
  new_var_name <- paste0(var_name, "_min_", dir_label, lag_period, suffix)

  cat("  Creating", new_var_name, "\n")

  M <- get_lag_matrix(data, var_name, lag_period, direction = dir_label)
  data[[new_var_name]] <- matrixStats::rowMins(M, na.rm = TRUE)

  return(data)
}

# ------------------------------------------------------------------------------
#' Create quantile of lagged values
# ------------------------------------------------------------------------------
#'
#' @param data Grouped data frame
#' @param var_name Variable to lag
#' @param lag_period Number of months to compute quantile over
#' @param quantile Quantile to compute (e.g., 0.9 for 90th percentile)
#' @param suffix Suffix for new variable name
#' @return Data frame with new quantile lag variable
create_quantile_lag <- function(data, var_name, lag_period, quantile = 0.9, suffix = "mo",
                                direction = "lag") {
  dir_label <- if (direction == "lead") "lead" else "lag"
  q_pct <- round(quantile * 100)
  new_var_name <- paste0(var_name, "_q", q_pct, "_", dir_label, lag_period, suffix)

  cat("  Creating", new_var_name, "\n")

  ensure_row_quantile_fast()
  M <- get_lag_matrix(data, var_name, lag_period, direction = dir_label)
  data[[new_var_name]] <- row_quantile_fast(M, prob = quantile, na_rm = TRUE)

  return(data)
}

# ------------------------------------------------------------------------------
#' Create collapsed lag (metric over a range of lags)
# ------------------------------------------------------------------------------
#'
#' @param data Grouped data frame
#' @param var_name Variable to lag
#' @param lag_start Starting lag month (inclusive)
#' @param lag_end Ending lag month (inclusive)
#' @param metric Metric to compute: "mean", "max", "min", or quantile like "q90"
#' @param suffix Suffix for new variable name
#' @return Data frame with new collapsed lag variable
#'
#' @examples
#' # Mean over lags 1-3
#' data %>% create_collapsed_lag("max_pm25", 1, 3, "mean")
#'
#' # 90th percentile over lags 4-6
#' data %>% create_collapsed_lag("max_pm25", 4, 6, "q90")
create_collapsed_lag <- function(data, var_name, lag_start, lag_end,
                                 metric = "mean", suffix = "mo") {
  # Validate inputs
  if (lag_start < 1 || lag_end < lag_start) {
    stop("Invalid lag range: lag_start must be >= 1 and lag_end must be >= lag_start")
  }

  # Parse metric
  is_quantile <- grepl("^[qp][0-9]{1,3}$", metric, ignore.case = TRUE)

  if (is_quantile) {
    # Extract quantile value
    q_value <- as.numeric(sub("^[qp]", "", metric, ignore.case = TRUE))
    q_pct <- round(q_value)
    metric_name <- paste0("q", q_pct)
  } else {
    metric_name <- metric
  }

  # Create variable name: {var}_{metric}_lag{start}_{end}mo
  new_var_name <- paste0(var_name, "_", metric_name, "_lag", lag_start, "_", lag_end, suffix)

  cat("  Creating", new_var_name, "\n")

  # Pull a single cached lag matrix up to lag_end and slice the [start:end] block.
  M_full <- get_lag_matrix(data, var_name, lag_end, direction = "lag")
  lag_matrix <- M_full[, lag_start:lag_end, drop = FALSE]

  if (metric == "mean") {
    data[[new_var_name]] <- rowMeans(lag_matrix, na.rm = FALSE)
  } else if (metric == "max") {
    data[[new_var_name]] <- matrixStats::rowMaxs(lag_matrix, na.rm = TRUE)
  } else if (metric == "min") {
    data[[new_var_name]] <- matrixStats::rowMins(lag_matrix, na.rm = TRUE)
  } else if (is_quantile) {
    ensure_row_quantile_fast()
    data[[new_var_name]] <- row_quantile_fast(lag_matrix,
                                              prob = q_value / 100,
                                              na_rm = TRUE)
  } else {
    stop(
      "Invalid metric: ", metric,
      "\nValid options: mean, max, min, or quantiles like q90, p75"
    )
  }

  return(data)
}

# ------------------------------------------------------------------------------
#' Add multiple collapsed lags to data
# ------------------------------------------------------------------------------
#'
#' @param data Grouped data frame
#' @param var_name Variable to create lags for
#' @param collapsed_specs List of collapsed lag specifications, each with:
#'   - lag_start: Starting lag month
#'   - lag_end: Ending lag month
#'   - metrics: Character vector of metrics to compute
#' @return Data frame with new collapsed lag variables
#'
#' @examples
#' specs <- list(
#'   list(lag_start = 1, lag_end = 3, metrics = c("mean", "max")),
#'   list(lag_start = 4, lag_end = 6, metrics = c("mean", "q90"))
#' )
#' data %>% add_collapsed_lags("max_pm25", specs)
add_collapsed_lags <- function(data, var_name, collapsed_specs) {
  if (length(collapsed_specs) == 0) {
    return(data)
  }

  result <- data

  for (spec in collapsed_specs) {
    # Validate spec
    if (!all(c("lag_start", "lag_end", "metrics") %in% names(spec))) {
      stop("Each collapsed_spec must have: lag_start, lag_end, metrics")
    }

    # Apply each metric for this lag range
    for (metric in spec$metrics) {
      result <- result %>%
        create_collapsed_lag(
          var_name = var_name,
          lag_start = spec$lag_start,
          lag_end = spec$lag_end,
          metric = metric
        )
    }
  }

  return(result)
}

# ------------------------------------------------------------------------------
#' Add collapsed lags for all variables
# ------------------------------------------------------------------------------
#'
#' @param data Grouped data frame
#' @param var_names Character vector of variable names
#' @param collapsed_specs List of collapsed lag specifications
#' @return Data frame with collapsed lags for all variables
#'
#' @examples
#' specs <- list(
#'   list(lag_start = 1, lag_end = 3, metrics = c("mean", "max")),
#'   list(lag_start = 4, lag_end = 6, metrics = c("q90"))
#' )
#' data %>% add_collapsed_lags_all(c("max_pm25", "max_no2"), specs)
add_collapsed_lags_all <- function(data, var_names, collapsed_specs) {
  result <- data

  for (var in var_names) {
    if (!var %in% names(data)) {
      warning("Variable '", var, "' not found in data. Skipping.")
      next
    }
    result <- result %>% add_collapsed_lags(var, collapsed_specs)
    # Free this var's lag matrix before moving to the next one.
    reset_lag_cache_for(var)
  }

  return(result)
}


# ==============================================================================
# Ensure grouped-lag climate variables exist (create from monthly lags if not)
# ==============================================================================

#' Ensure grouped-lag climate variables exist in the panel.
#'
#' Checks whether the grouped-lag mean columns required by the model formula
#' (e.g. `avg_temp_mean_lag19_24mo`) are present in the data. If any are
#' missing, tries to build them on the fly by averaging the corresponding
#' individual monthly-lag columns (e.g. `avg_temp_mean_lag19mo` through
#' `avg_temp_mean_lag24mo`), which ARE present for months 1-24.
#'
#' This avoids having to re-run the full data pipeline just because a new
#' grouped-lag window (like "19_24") was added to the model specs.
#'
#' @param data Data frame (the analysis panel).
#' @param climate_vars Character vector of climate variable base names
#'   (e.g. `c("avg_temp", "avg_precip")`).
#' @param lag_windows Character vector of grouped-lag windows
#'   (e.g. `c("1_3", "4_6", ..., "19_24")`).
#' @param summary_metric Character. The summary metric in the column name
#'   (default "mean"). Used to construct `{var}_{metric}_lag{window}mo`.
#' @param verbose Logical.
#' @return The data frame with any missing grouped-lag columns added.
#' @export
ensure_grouped_climate_lags <- function(data,
                                        climate_vars = c("avg_temp", "avg_precip"),
                                        lag_windows  = c("1_3", "4_6", "7_9",
                                                         "10_12", "13_15",
                                                         "16_18", "19_24"),
                                        summary_metric = "mean",
                                        verbose = TRUE) {
  n_created <- 0L

  for (var in climate_vars) {
    for (win in lag_windows) {
      target_col <- sprintf("%s_%s_lag%smo", var, summary_metric, win)

      if (target_col %in% names(data)) next

      # Parse window endpoints: "19_24" -> start = 19, end = 24
      parts <- as.integer(strsplit(win, "_")[[1]])
      if (length(parts) != 2 || any(is.na(parts))) {
        if (verbose) message("  Skipping non-parseable window: ", win)
        next
      }
      lag_start <- parts[1]
      lag_end   <- parts[2]

      # Check that the individual monthly-lag columns exist
      monthly_cols <- sprintf("%s_%s_lag%dmo", var, summary_metric, lag_start:lag_end)
      missing <- setdiff(monthly_cols, names(data))
      if (length(missing) > 0) {
        warning(sprintf(
          "Cannot create '%s': missing monthly lags: %s",
          target_col, paste(missing, collapse = ", ")
        ))
        next
      }

      # Build the grouped mean from the monthly columns
      M <- as.matrix(data[, monthly_cols, drop = FALSE])
      data[[target_col]] <- rowMeans(M, na.rm = FALSE)
      n_created <- n_created + 1L

      if (verbose) {
        message(sprintf(
          "  Created '%s' as mean of %d monthly lags (%s..%s)",
          target_col, length(monthly_cols),
          monthly_cols[1], monthly_cols[length(monthly_cols)]
        ))
      }
    }
  }

  if (verbose && n_created > 0) {
    message(sprintf("  -> %d grouped climate lag column(s) created", n_created))
  }
  data
}
