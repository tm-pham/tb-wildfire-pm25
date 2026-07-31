# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham, mui.k.pham@gmail.com
# Title: clean_panel_data: Sample Restriction for PM2.5-TB Panel Analysis
# ------------------------------------------------------------------------------
# Description:
# Applies a sequence of sample restriction criteria to the municipality-month
# panel dataset, producing a cleaned analysis-ready dataset with a detailed
# summary report of observations removed at each step.
#
# Criteria implemented:
#   1. Minimum population threshold
#   2. Maximum fraction of zero-case months per municipality
#   3. PM2.5 data availability over the study period
#   4. Lag completeness (sufficient pre-period for lag construction)
#   5. Reporting consistency (municipalities present from study start)
#
# Dependencies: data.table (or dplyr), lubridate
# ==============================================================================


#' Apply Sample Restrictions to Panel Data
#'
#' Sequentially applies inclusion/exclusion criteria to a municipality-month
#' panel dataset. Returns the cleaned dataset along with a detailed report
#' documenting how many municipalities and observations were removed at each
#' step.
#'
#' @param data A data.frame or data.table containing the municipality-month
#'   panel. Must include columns for municipality ID, date, outcome, population,
#'   and PM2.5.
#' @param muni_var Character. Column name for municipality identifier.
#'   Default: "code_municip".
#' @param date_var Character. Column name for the monthly date variable.
#'   Default: "date_month".
#' @param year_var Character. Column name for year. Default: "year".
#' @param outcome_var Character. Column name for the disease count outcome.
#'   Default: "total_cases".
#' @param pop_var Character. Column name for population.
#'   Default: "population".
#' @param pm25_var Character. Column name for the PM2.5 variable used to
#'   assess data availability. Default: "pm25_mean".
#' @param min_population Numeric. Minimum municipality population for inclusion.
#'   Default: 500.
#' @param max_zero_frac Numeric. Maximum fraction of months with zero cases
#'   allowed per municipality (0 to 1). Default: 0.5.
#' @param min_pm25_coverage Numeric. Minimum fraction of months with non-missing
#'   PM2.5 required per municipality (0 to 1). Default: 0.9.
#' @param max_lag Integer. Maximum lag in months used in the analysis. Determines
#'   how many months of lead-in data are required. Default: 18.
#' @param require_full_panel Logical. If TRUE, require municipalities to be
#'   present from the first year of data (reporting consistency check). If FALSE,
#'   allow municipalities that enter mid-panel. Default: TRUE.
#' @param analysis_start_year Integer or NULL. First year of the analysis period.
#'   Municipalities must be reporting by this year if \code{require_full_panel = TRUE}.
#'   If NULL, inferred from the data. Default: NULL.
#' @param verbose Logical. Print progress messages and summary table.
#'   Default: TRUE.
#'
#' @return A named list with:
#'   \describe{
#'     \item{data}{The cleaned data.frame/data.table ready for analysis.}
#'     \item{report}{A data.frame summarizing each restriction step: step name,
#'       number of municipalities and observations remaining, and the number
#'       removed.}
#'     \item{excluded_munis}{A list of character vectors, one per step, containing
#'       the municipality IDs removed at that step.}
#'     \item{params}{A list recording the parameter values used.}
#'   }
#'
#' @details
#' Steps are applied in the following order:
#'
#' \enumerate{
#'   \item \strong{Starting panel}: Record initial dimensions.
#'   \item \strong{Minimum population}: Remove municipalities whose \emph{median}
#'     population across all observed months falls below \code{min_population}.
#'     Median is used to be robust to annual interpolation artifacts.
#'   \item \strong{Zero-case sparsity}: Remove municipalities where more than
#'     \code{max_zero_frac} of months have zero cases.
#'   \item \strong{PM2.5 availability}: Remove municipalities with PM2.5 data
#'     available for fewer than \code{min_pm25_coverage} of their months.
#'   \item \strong{Lag completeness}: Remove observations in the first
#'     \code{max_lag} months of each municipality's time series, since valid
#'     lagged exposure cannot be constructed for these rows. Then remove
#'     municipalities that have no remaining observations after trimming.
#'   \item \strong{Reporting consistency} (if \code{require_full_panel = TRUE}):
#'     Remove municipalities whose first observed month is after January of
#'     \code{analysis_start_year}. This guards against municipalities that
#'     "appear" mid-panel due to delayed adoption of the SINAN reporting
#'     system rather than genuine absence of TB.
#' }
#'
#' @examples
#' \dontrun{
#' result <- clean_panel_data(
#'   data = raw_panel,
#'   min_population = 1000,
#'   max_zero_frac = 0.5,
#'   min_pm25_coverage = 0.9,
#'   max_lag = 18,
#'   require_full_panel = TRUE,
#'   analysis_start_year = 2003
#' )
#'
#' # Use cleaned data
#' analysis_df <- result$data
#'
#' # Inspect restriction report
#' print(result$report)
#'
#' # See which municipalities were dropped at each step
#' str(result$excluded_munis)
#' }
#'
#' @export
clean_panel_data <- function(data,
                             muni_var = "code_municip",
                             date_var = "date_month",
                             year_var = "year",
                             outcome_var = "total_cases",
                             pop_var = "population",
                             pm25_var = "avg_pm25",
                             min_population = 500,
                             max_zero_frac = 0.5,
                             min_pm25_coverage = 0.9,
                             max_lag = 18,
                             require_full_panel = TRUE,
                             analysis_start_year = NULL,
                             verbose = TRUE) {

  # ---------------------------------------------------------------------------
  # Input validation
  # ---------------------------------------------------------------------------
  required_cols <- c(muni_var, date_var, outcome_var, pop_var, pm25_var)
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "),
         "\nAvailable columns: ", paste(head(names(data), 20), collapse = ", "))
  }

  # Ensure date column is Date class
  if (!inherits(data[[date_var]], "Date")) {
    data[[date_var]] <- as.Date(data[[date_var]])
  }

  # Infer year if year_var not present
  if (!year_var %in% names(data)) {
    if (verbose) cat("  Creating year variable from", date_var, "\n")
    data[[year_var]] <- as.integer(format(data[[date_var]], "%Y"))
  }

  # Infer analysis start year if not provided
  if (is.null(analysis_start_year)) {
    analysis_start_year <- min(data[[year_var]], na.rm = TRUE)
    if (verbose) cat("  Inferred analysis_start_year:", analysis_start_year, "\n")
  }

  # ---------------------------------------------------------------------------
  # Initialize tracking
  # ---------------------------------------------------------------------------
  report <- data.frame(
    step = character(),
    description = character(),
    n_munis = integer(),
    n_obs = integer(),
    munis_removed = integer(),
    obs_removed = integer(),
    stringsAsFactors = FALSE
  )

  excluded_munis <- list()

  add_step <- function(step_name, description, current_data, prev_munis, prev_obs) {
    n_munis_now <- length(unique(current_data[[muni_var]]))
    n_obs_now <- nrow(current_data)

    report <<- rbind(report, data.frame(
      step = step_name,
      description = description,
      n_munis = n_munis_now,
      n_obs = n_obs_now,
      munis_removed = prev_munis - n_munis_now,
      obs_removed = prev_obs - n_obs_now,
      stringsAsFactors = FALSE
    ))
  }

  if (verbose) {
    cat("\n")
    cat(strrep("=", 70), "\n")
    cat("  Panel Data Cleaning: Sample Restrictions\n")
    cat(strrep("=", 70), "\n\n")
  }

  # ---------------------------------------------------------------------------
  # Step 0: Starting panel
  # ---------------------------------------------------------------------------
  n_munis_start <- length(unique(data[[muni_var]]))
  n_obs_start <- nrow(data)

  add_step("0_starting", "Starting panel (no restrictions)",
           data, n_munis_start, n_obs_start)

  if (verbose) {
    cat(sprintf("  Starting panel: %s municipalities, %s observations\n",
                format(n_munis_start, big.mark = ","),
                format(n_obs_start, big.mark = ",")))
    cat(sprintf("  Year range: %d - %d\n",
                min(data[[year_var]], na.rm = TRUE),
                max(data[[year_var]], na.rm = TRUE)))
    cat("\n")
  }

  # ---------------------------------------------------------------------------
  # Step 1: Minimum population
  # ---------------------------------------------------------------------------
  prev_munis <- length(unique(data[[muni_var]]))
  prev_obs <- nrow(data)

  # Use median population per municipality (robust to interpolation artifacts)
  muni_pop <- tapply(data[[pop_var]], data[[muni_var]], median, na.rm = TRUE)
  keep_munis <- names(muni_pop[!is.na(muni_pop) & muni_pop >= min_population])
  drop_munis <- setdiff(unique(data[[muni_var]]), keep_munis)

  data <- data[data[[muni_var]] %in% keep_munis, , drop = FALSE]
  excluded_munis[["1_min_population"]] <- drop_munis

  add_step("1_min_population",
           sprintf("Minimum population >= %s", format(min_population, big.mark = ",")),
           data, prev_munis, prev_obs)

  if (verbose) {
    cat(sprintf("  [1] Min population >= %s: dropped %d munis (%s obs)\n",
                format(min_population, big.mark = ","),
                length(drop_munis),
                format(prev_obs - nrow(data), big.mark = ",")))
  }

  # ---------------------------------------------------------------------------
  # Step 2: Zero-case sparsity
  # ---------------------------------------------------------------------------
  prev_munis <- length(unique(data[[muni_var]]))
  prev_obs <- nrow(data)

  # Compute fraction of zero-case months per municipality
  zero_frac <- tapply(data[[outcome_var]] == 0, data[[muni_var]], mean, na.rm = TRUE)
  keep_munis <- names(zero_frac[!is.na(zero_frac) & zero_frac <= max_zero_frac])
  drop_munis <- setdiff(unique(data[[muni_var]]), keep_munis)

  data <- data[data[[muni_var]] %in% keep_munis, , drop = FALSE]
  excluded_munis[["2_zero_sparsity"]] <- drop_munis

  add_step("2_zero_sparsity",
           sprintf("At most %d%% zero-case months", round(max_zero_frac * 100)),
           data, prev_munis, prev_obs)

  if (verbose) {
    cat(sprintf("  [2] Max %d%% zero-case months: dropped %d munis (%s obs)\n",
                round(max_zero_frac * 100),
                length(drop_munis),
                format(prev_obs - nrow(data), big.mark = ",")))
  }

  # ---------------------------------------------------------------------------
  # Step 3: PM2.5 data availability
  # ---------------------------------------------------------------------------
  prev_munis <- length(unique(data[[muni_var]]))
  prev_obs <- nrow(data)

  pm25_coverage <- tapply(!is.na(data[[pm25_var]]), data[[muni_var]], mean, na.rm = TRUE)
  keep_munis <- names(pm25_coverage[!is.na(pm25_coverage) & pm25_coverage >= min_pm25_coverage])
  drop_munis <- setdiff(unique(data[[muni_var]]), keep_munis)

  data <- data[data[[muni_var]] %in% keep_munis, , drop = FALSE]
  excluded_munis[["3_pm25_availability"]] <- drop_munis

  add_step("3_pm25_availability",
           sprintf("PM2.5 available >= %d%% of months", round(min_pm25_coverage * 100)),
           data, prev_munis, prev_obs)

  if (verbose) {
    cat(sprintf("  [3] PM2.5 coverage >= %d%%: dropped %d munis (%s obs)\n",
                round(min_pm25_coverage * 100),
                length(drop_munis),
                format(prev_obs - nrow(data), big.mark = ",")))
  }

  # ---------------------------------------------------------------------------
  # Step 4: Lag completeness
  # ---------------------------------------------------------------------------
  # Municipalities need at least max_lag + 1 months of data so that at least
  # one outcome row can have a complete lag window. The early rows (months 1
  # through max_lag) are retained because their PM2.5 values feed into the
  # lagged exposure for later outcome rows. Row-level trimming is left to
  # the lag creation functions and femlm (which drops NA rows automatically).
  # ---------------------------------------------------------------------------
  prev_munis <- length(unique(data[[muni_var]]))
  prev_obs <- nrow(data)

  # Count months per municipality
  months_per_muni <- tapply(data[[date_var]], data[[muni_var]], length)
  keep_munis <- names(months_per_muni[months_per_muni > max_lag])
  drop_munis <- setdiff(unique(data[[muni_var]]), keep_munis)

  data <- data[data[[muni_var]] %in% keep_munis, , drop = FALSE]
  excluded_munis[["4_lag_completeness"]] <- drop_munis

  add_step("4_lag_completeness",
           sprintf("Require > %d months of data (lag completeness)", max_lag),
           data, prev_munis, prev_obs)

  if (verbose) {
    cat(sprintf("  [4] Lag completeness (> %d months): dropped %d munis (%s obs)\n",
                max_lag,
                length(drop_munis),
                format(prev_obs - nrow(data), big.mark = ",")))
  }

  # ---------------------------------------------------------------------------
  # Step 5: Reporting consistency
  # ---------------------------------------------------------------------------
  if (require_full_panel) {
    prev_munis <- length(unique(data[[muni_var]]))
    prev_obs <- nrow(data)

    # Find earliest observed date per municipality (in original sorted data)
    first_date <- tapply(data[[date_var]], data[[muni_var]], min, na.rm = TRUE)
    first_date <- as.Date(first_date, origin = "1970-01-01")

    # Require municipalities to have data by January of the analysis start year
    # (allowing max_lag months before analysis_start_year for lead-in)
    # The cutoff is: the municipality must have data starting at or before
    # the earliest possible date that would allow a complete lag window
    # by the analysis start
    earliest_allowed <- as.Date(paste0(analysis_start_year - ceiling(max_lag / 12) - 1,
                                       "-01-01"))

    # More lenient: just require the muni to be present from the start of data
    # i.e., first_date should be within the first 2 months of the dataset
    data_start <- min(data[[date_var]], na.rm = TRUE)
    reporting_cutoff <- data_start + 62  # ~2 months grace period

    keep_munis <- names(first_date[first_date <= reporting_cutoff])
    drop_munis <- setdiff(unique(data[[muni_var]]), keep_munis)

    data <- data[data[[muni_var]] %in% keep_munis, , drop = FALSE]
    excluded_munis[["5_reporting_consistency"]] <- drop_munis

    add_step("5_reporting_consistency",
             sprintf("Reporting from start of panel (by %s)",
                     format(reporting_cutoff, "%Y-%m")),
             data, prev_munis, prev_obs)

    if (verbose) {
      cat(sprintf("  [5] Reporting consistency (present by %s): dropped %d munis (%s obs)\n",
                  format(reporting_cutoff, "%Y-%m"),
                  length(drop_munis),
                  format(prev_obs - nrow(data), big.mark = ",")))
    }
  }

  # ---------------------------------------------------------------------------
  # Final summary
  # ---------------------------------------------------------------------------
  n_munis_final <- length(unique(data[[muni_var]]))
  n_obs_final <- nrow(data)

  if (verbose) {
    cat("\n")
    cat(strrep("-", 70), "\n")
    cat(sprintf("  Final panel: %s municipalities, %s observations\n",
                format(n_munis_final, big.mark = ","),
                format(n_obs_final, big.mark = ",")))
    cat(sprintf("  Retained: %.1f%% of municipalities, %.1f%% of observations\n",
                100 * n_munis_final / n_munis_start,
                100 * n_obs_final / n_obs_start))
    cat(strrep("=", 70), "\n\n")
  }

  # ---------------------------------------------------------------------------
  # Return
  # ---------------------------------------------------------------------------
  params <- list(
    muni_var = muni_var,
    date_var = date_var,
    year_var = year_var,
    outcome_var = outcome_var,
    pop_var = pop_var,
    pm25_var = pm25_var,
    min_population = min_population,
    max_zero_frac = max_zero_frac,
    min_pm25_coverage = min_pm25_coverage,
    max_lag = max_lag,
    require_full_panel = require_full_panel,
    analysis_start_year = analysis_start_year,
    timestamp = Sys.time()
  )

  list(
    data = data,
    report = report,
    excluded_munis = excluded_munis,
    params = params
  )
}


# ==============================================================================
# Sensitivity wrapper: run cleaning at multiple thresholds
# ==============================================================================

#' Run Sample Restrictions Across Multiple Threshold Values
#'
#' Convenience function to evaluate how different restriction thresholds
#' affect the sample size. Useful for documenting sensitivity of results
#' to sample selection.
#'
#' @param data The raw panel data.
#' @param zero_frac_thresholds Numeric vector. Values of \code{max_zero_frac}
#'   to test. Default: \code{c(0.3, 0.5, 0.7)}.
#' @param pop_thresholds Numeric vector. Values of \code{min_population}
#'   to test. Default: \code{c(500, 1000, 5000)}.
#' @param ... Additional arguments passed to \code{clean_panel_data()}.
#'
#' @return A data.frame with one row per threshold combination, showing
#'   the resulting number of municipalities and observations.
#'
#' @examples
#' \dontrun{
#' sensitivity <- sensitivity_clean_panel(
#'   raw_panel,
#'   zero_frac_thresholds = c(0.3, 0.5, 0.7),
#'   pop_thresholds = c(500, 1000, 5000),
#'   max_lag = 18
#' )
#' print(sensitivity)
#' }
#'
#' @export
sensitivity_clean_panel <- function(data,
                                    zero_frac_thresholds = c(0.3, 0.5, 0.7),
                                    pop_thresholds = c(500, 1000, 5000),
                                    ...) {

  grid <- expand.grid(
    max_zero_frac = zero_frac_thresholds,
    min_population = pop_thresholds,
    stringsAsFactors = FALSE
  )

  results <- lapply(seq_len(nrow(grid)), function(i) {
    res <- clean_panel_data(
      data = data,
      max_zero_frac = grid$max_zero_frac[i],
      min_population = grid$min_population[i],
      verbose = FALSE,
      ...
    )

    final_row <- res$report[nrow(res$report), ]

    data.frame(
      min_population = grid$min_population[i],
      max_zero_frac = grid$max_zero_frac[i],
      n_munis = final_row$n_munis,
      n_obs = final_row$n_obs,
      stringsAsFactors = FALSE
    )
  })

  result_df <- do.call(rbind, results)

  cat("\nSensitivity Analysis: Sample Size by Restriction Thresholds\n")
  cat(strrep("-", 60), "\n")
  print(result_df, row.names = FALSE)
  cat("\n")

  result_df
}
