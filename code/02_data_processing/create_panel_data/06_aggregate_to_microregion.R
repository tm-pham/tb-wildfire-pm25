# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Aggregate municipality-level panel to IBGE micro-region level
# ---------------------------------------------------------------------------- #
# Description:
#   Sensitivity analysis: collapse the municipality-month panel to a
#   microregion-month panel and rebuild lag variables from scratch on the
#   aggregated time series. The output panel has the same column shape as
#   the original (lag-variable names unchanged) so the downstream analysis
#   scripts only need to swap `code_municip` -> `code_micro` as the FE.
#
# Aggregation rules (within (code_micro, date_month)):
#   - total_cases, population               : sum
#   - lat / lon                             : population-weighted mean
#   - exposure intensity                    : population-weighted mean
#       (avg_pm25, q90_pm25, sd_pm25, days_above_*, no2_days_above_*,
#        co_days_above_*, go3_days_above_*, avg_no2/co/go3,
#        avg_temp, avg_precip, avg_hum, urban_area_prop, prop_geneXpert)
#   - aids_rate_per_100k                    : state-level, take first
#   - abbrev_state                          : majority by population (in
#       practice always one state per microregion under IBGE)
#
# After aggregation, lag variables are rebuilt via the same helpers used in
# 02_prepare_panel_TB_pm25_data.R (add_exceedance_lags_all,
# add_dose_metrics_all, add_collapsed_lags_all) so naming/structure exactly
# matches the muni-level panel.
#
# Run order:
#   1. 02_prepare_panel_TB_pm25_data.R  (creates muni-level panel)
#   2. THIS SCRIPT                       (creates microregion-level panel)
#   3. 04_analysis/threshold/16_microregion/* (analysis scripts)
#
# Output: brazil_tb_pm25_<source>_collapsed_microregion_analysis_data.rds
#
# Set PM25_SOURCE env var to control which source panel to aggregate
# (defaults to "GFED_fire" to match the primary analysis).
# ============================================================================ #

remove(list = ls())

# Default to GFED_fire (the primary exposure source) if not already set.
if (!nzchar(Sys.getenv("PM25_SOURCE"))) Sys.setenv(PM25_SOURCE = "GFED_fire")
PM25_SOURCE <- Sys.getenv("PM25_SOURCE")

source(here::here("00_config/init.R"))

# ============================================================================ #
# 1. LOAD MUNICIPALITY-LEVEL PANEL
# ============================================================================ #

cat("\n[Aggregate to microregion] PM25_SOURCE =", PM25_SOURCE, "\n")

input_path <- file.path(
  DATA_PROCESSED, "panel_regression_data",
  REGRESSION_DATA
)
cat("Loading muni-level panel:", basename(input_path), "\n")

muni_panel <- readRDS(input_path)
cat(sprintf("  %s rows x %d cols (%d municipalities)\n",
  format(nrow(muni_panel), big.mark = ","), ncol(muni_panel),
  dplyr::n_distinct(muni_panel$code_municip)))


# ============================================================================ #
# 2. ATTACH MICRO-REGION CODE FROM IBGE LOOKUP
# ============================================================================ #
# geobr::lookup_muni() returns the full IBGE hierarchy
# (code_muni, name_muni, code_micro, name_micro, code_meso, name_meso, ...).
# `code_muni` is the 7-digit code; the panel uses 6-digit `code_municip`.

cat("\nAttaching IBGE microregion codes via geobr::lookup_muni()...\n")
muni_lookup <- geobr::lookup_muni(name_muni = "all") %>%
  as.data.frame() %>%
  dplyr::transmute(
    code_municip = as.numeric(floor(as.numeric(code_muni) / 10)),
    code_micro   = as.numeric(code_micro),
    name_micro   = as.character(name_micro)
  ) %>%
  dplyr::distinct(code_municip, .keep_all = TRUE)

muni_panel <- dplyr::left_join(muni_panel, muni_lookup, by = "code_municip")

n_no_micro <- sum(is.na(muni_panel$code_micro))
if (n_no_micro > 0) {
  cat(sprintf(
    "  Dropping %d rows (%.2f%%) with no IBGE microregion match.\n",
    n_no_micro, 100 * n_no_micro / nrow(muni_panel)))
  muni_panel <- muni_panel[!is.na(muni_panel$code_micro), ]
}
cat(sprintf("  %d distinct microregions in panel\n",
  dplyr::n_distinct(muni_panel$code_micro)))


# ============================================================================ #
# 3. AGGREGATE CONTEMPORANEOUS VARIABLES TO (code_micro, date_month)
# ============================================================================ #
# Drop pre-existing lag columns first; we'll rebuild them on the aggregated
# time series so the within-microregion lag operator is correct.

cat("\nDropping pre-existing lag columns (will be rebuilt on aggregated panel)...\n")
lag_pattern <- "_lag\\d+mo$|_lead\\d+mo$|_dist_lag\\d+mo$|_dist_lead\\d+mo$|_PDL\\d+mo|_wDL\\d+mo$"
lag_cols    <- grep(lag_pattern, names(muni_panel), value = TRUE)
# Also drop the legacy non-distributed collapsed lags / collapsed-window cols.
collapsed_cols <- grep("^pm25_exceed\\d+_lag\\d+mo$|^no2_exceed\\d+_lag\\d+mo$|^co_exceed\\d+_lag\\d+mo$|^go3_exceed\\d+_lag\\d+mo$|_lag\\d+_\\d+mo$", names(muni_panel), value = TRUE)
drop_cols <- union(lag_cols, collapsed_cols)
cat(sprintf("  Dropping %d lag columns\n", length(drop_cols)))
muni_panel <- muni_panel[, setdiff(names(muni_panel), drop_cols), drop = FALSE]


# Helper: population-weighted mean (NA-safe; falls back to unweighted if all
# weights are zero/NA, which can happen when a microregion has no recorded
# population in a given month).
pwmean <- function(x, w) {
  ok <- !is.na(x) & !is.na(w) & w > 0
  if (!any(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}

# Identify which contemporaneous columns are present and should be aggregated
# as a population-weighted mean.
candidate_pwmean_vars <- c(
  # Pollutant intensity
  "avg_pm25", "q90_pm25", "sd_pm25",
  paste0("days_above_", c(15, 25, 35)),
  paste0("no2_days_above_", c(10, 25, 40)),
  paste0("co_days_above_", c(4, 10)),
  paste0("go3_days_above_", c(60, 80, 100, 120)),
  "avg_no2", "avg_co", "avg_go3",
  # Climate
  "avg_temp", "avg_precip", "avg_hum",
  # Land use / health system / context
  "urban_area_prop", "prop_geneXpert"
)
pwmean_vars <- intersect(candidate_pwmean_vars, names(muni_panel))
cat(sprintf("\nPopulation-weighted aggregation for %d variables:\n  %s\n",
  length(pwmean_vars), paste(pwmean_vars, collapse = ", ")))

# Confirm required base columns
required_cols <- c("code_micro", "date_month", "year", "month",
                   "abbrev_state", "population", OUTCOME_VAR, "lat", "lon")
miss_required <- setdiff(required_cols, names(muni_panel))
if (length(miss_required) > 0) {
  stop("Missing required columns for aggregation: ",
       paste(miss_required, collapse = ", "))
}

cat("\nAggregating to (code_micro, date_month)...\n")
t0 <- Sys.time()

# Build the per-month per-microregion aggregate. We group by code_micro +
# date_month + year + month so the latter three carry through unchanged.
muni_dt <- as.data.frame(muni_panel)

aggregate_one_month <- function(df) {
  pop_total <- sum(df$population, na.rm = TRUE)

  # State assignment: take the abbrev_state of the muni with the largest
  # population (microregions never cross state boundaries in IBGE, so this
  # is a tie-break against the rare situation where the lookup disagrees).
  if (pop_total > 0) {
    abbrev_state <- df$abbrev_state[which.max(df$population)]
  } else {
    abbrev_state <- df$abbrev_state[1]
  }

  out <- list(
    abbrev_state = abbrev_state,
    population   = pop_total,
    total_cases  = sum(df[[OUTCOME_VAR]], na.rm = TRUE),
    lat          = pwmean(df$lat, df$population),
    lon          = pwmean(df$lon, df$population),
    n_munis      = nrow(df)
  )

  for (v in pwmean_vars) {
    out[[v]] <- pwmean(df[[v]], df$population)
  }

  # AIDS rate is state-level, identical across munis in the same (state, year)
  if ("aids_rate_per_100k" %in% names(df)) {
    out$aids_rate_per_100k <- df$aids_rate_per_100k[1]
  }

  out$name_micro <- df$name_micro[1]
  as.data.frame(out, stringsAsFactors = FALSE)
}

micro_panel <- muni_dt %>%
  dplyr::group_by(code_micro, date_month, year, month) %>%
  dplyr::group_modify(~ aggregate_one_month(.x)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    log_pop     = log(population),
    state_year  = interaction(abbrev_state, year, drop = TRUE),
    state_month = interaction(abbrev_state, month, drop = TRUE)
  )

cat(sprintf("  Aggregation: %.1f minutes\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
cat(sprintf("  Microregion-month panel: %s rows, %d microregions, %d months\n",
  format(nrow(micro_panel), big.mark = ","),
  dplyr::n_distinct(micro_panel$code_micro),
  dplyr::n_distinct(micro_panel$date_month)))


# Mirror code_micro into code_municip BEFORE building lags: the lag helpers
# (get_lag_matrix) lag within group_var = "code_municip" by default, so that
# column must exist on the aggregated panel. With code_municip == code_micro,
# lags are computed within each microregion's time series, as intended.
micro_panel$code_municip <- micro_panel$code_micro


# ============================================================================ #
# 4. REBUILD LAG VARIABLES ON THE AGGREGATED PANEL
# ============================================================================ #
# Use the same lag-creation helpers as 02_prepare_panel_TB_pm25_data.R so the
# variable names and structure exactly match the muni-level panel. Because
# group_by here is by code_micro (== code_municip), the lag helpers respect
# the microregion time series.

cat("\nRebuilding lag variables on microregion panel...\n")
t0 <- Sys.time()

micro_panel <- micro_panel %>%
  dplyr::arrange(code_micro, date_month) %>%
  dplyr::group_by(code_micro) %>%
  add_exceedance_lags_all(pollutant_specs,             mode = MODE) %>%
  add_exceedance_lags_all(pollutant_specs_distributed, mode = "distributed") %>%
  add_dose_metrics_all(dose_specs,        metrics = c("mean", "q90")) %>%
  add_collapsed_lags_all(collapsed_lag_vars, collapsed_lag_specs) %>%
  add_exceedance_lags_all(pollutant_specs_leads,       mode = "lead") %>%
  add_exceedance_lags_all(pollutant_specs_leads,       mode = "distributed_lead") %>%
  add_dose_metrics_all(dose_specs_leads,
    metrics   = c("mean", "q90"),
    direction = "lead"
  ) %>%
  dplyr::ungroup()

cat(sprintf("  Lag rebuild: %.1f minutes\n",
  as.numeric(difftime(Sys.time(), t0, units = "mins"))))


# ============================================================================ #
# 5. COMPATIBILITY: code_micro MIRRORED INTO code_municip (done above)
# ============================================================================ #
# code_municip == code_micro was set before the lag rebuild (section 4) so the
# lag helpers could group on it. Downstream helpers (clean_panel_data,
# prepare_bam_factors, vcov_conley_bam, etc.) reference `code_municip` by
# default and reuse it verbatim, while top-level analysis scripts can still
# refer to `code_micro` for clarity.


# ============================================================================ #
# 6. QUICK SANITY CHECKS
# ============================================================================ #

cat("\nSanity checks:\n")
cat(sprintf("  Microregions present:        %d\n",
  dplyr::n_distinct(micro_panel$code_micro)))
cat(sprintf("  Date range:                  %s to %s\n",
  as.character(min(micro_panel$date_month)),
  as.character(max(micro_panel$date_month))))
cat(sprintf("  Total cases (microregion):   %s\n",
  format(sum(micro_panel$total_cases, na.rm = TRUE), big.mark = ",")))
cat(sprintf("  Total cases (muni, check):   %s\n",
  format(sum(muni_panel$total_cases, na.rm = TRUE), big.mark = ",")))
# These should agree (sum of sums is invariant to the partition).

# Verify that pop-weighted exposures fall in the right range
for (v in intersect(c("avg_pm25", "avg_temp", "days_above_25"),
                    names(micro_panel))) {
  vals <- micro_panel[[v]]
  cat(sprintf("  %-20s  range = [%.3f, %.3f]   median = %.3f\n",
    v, min(vals, na.rm = TRUE), max(vals, na.rm = TRUE),
    median(vals, na.rm = TRUE)))
}

# Spot-check that lag variables exist and look sensible
expected_lag <- "pm25_exceed25_dist_lag12mo"
if (expected_lag %in% names(micro_panel)) {
  cat(sprintf("  %-30s  present, NA frac = %.3f\n",
    expected_lag, mean(is.na(micro_panel[[expected_lag]]))))
} else {
  warning("Expected lag column ", expected_lag, " not present in output panel.")
}


# ============================================================================ #
# 7. SAVE
# ============================================================================ #

out_name <- sub("_collapsed_analysis_data\\.rds$",
                "_collapsed_microregion_analysis_data.rds",
                REGRESSION_DATA)
out_path <- file.path(DATA_PROCESSED, "panel_regression_data", out_name)

cat(sprintf("\nSaving microregion panel: %s\n", basename(out_path)))
saveRDS(micro_panel, out_path)
cat(sprintf("  %s rows x %d cols\n",
  format(nrow(micro_panel), big.mark = ","), ncol(micro_panel)))

cat("\n[Aggregate to microregion] DONE.\n")
