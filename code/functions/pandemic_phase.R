# ==============================================================================
# add_pandemic_phase()
# ------------------------------------------------------------------------------
# Tags each observation in a panel data frame with a SARS-CoV-2 pandemic-phase
# factor, defined (for Brazil) as:
#
#   pre_pandemic     < 2020-03-01
#   wave1_ancestral  2020-03-01 -- 2020-10-31
#   wave2_gamma      2020-11-01 -- 2021-10-31
#   wave3_omicron    2021-11-01 -- 2022-04-30
#   post_acute       >= 2022-05-01
#
# Intended use in DLM / panel-regression scripts: pass the augmented data
# frame to bam() / fit_dlm() and include "state_pandemic_phase" among the
# covariates / fixed effects (e.g. via ADDITIONAL_COVARS). The bare
# "pandemic_phase" column is retained for descriptive use; the state-by-phase
# interaction is the modelling default since pandemic phases cross calendar
# years and state_year FEs cannot fully absorb state-specific pandemic shocks.
# ==============================================================================

#' Add pandemic_phase and state_pandemic_phase factor columns to a panel.
#'
#' @param data Data frame with a date column (default `"date_month"`) and a
#'   state column (default `"abbrev_state"`).
#' @param date_var Name of the date column. The column must be coercible to
#'   `Date`.
#' @param state_var Name of the state column used to build the state-by-phase
#'   interaction. Override to `"code_state"` for IBGE-coded panels.
#' @param column_name Name of the phase-only output column. Default
#'   `"pandemic_phase"`.
#' @param state_phase_column Name of the state-by-phase interaction column.
#'   Default `"state_pandemic_phase"`.
#' @return `data` with two new factor columns. `pandemic_phase` levels:
#'   pre_pandemic, wave1_ancestral, wave2_gamma, wave3_omicron, post_acute.
#'   `state_pandemic_phase` is `interaction(state, pandemic_phase, drop=TRUE)`.
#' @export
add_pandemic_phase <- function(data,
                               date_var           = "date_month",
                               state_var          = "abbrev_state",
                               column_name        = "pandemic_phase",
                               state_phase_column = "state_pandemic_phase") {
  if (!date_var %in% names(data)) {
    stop("Column not found: ", date_var)
  }
  if (!state_var %in% names(data)) {
    stop("Column not found: ", state_var)
  }

  d <- as.Date(data[[date_var]])

  phase <- dplyr::case_when(
    d <  as.Date("2020-03-01")                                ~ "pre_pandemic",
    d >= as.Date("2020-03-01") & d <  as.Date("2020-11-01")   ~ "wave1_ancestral",
    d >= as.Date("2020-11-01") & d <  as.Date("2021-11-01")   ~ "wave2_gamma",
    d >= as.Date("2021-11-01") & d <  as.Date("2022-05-01")   ~ "wave3_omicron",
    d >= as.Date("2022-05-01")                                ~ "post_acute"
  )

  data[[column_name]] <- factor(
    phase,
    levels = c("pre_pandemic", "wave1_ancestral", "wave2_gamma",
               "wave3_omicron", "post_acute")
  )

  data[[state_phase_column]] <- interaction(
    factor(data[[state_var]]),
    data[[column_name]],
    drop = TRUE,
    sep  = "_"
  )

  data
}
