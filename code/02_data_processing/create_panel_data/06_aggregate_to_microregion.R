# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Aggregate municipality-level panel to IBGE micro-region level
# ---------------------------------------------------------------------------- #
# Description:
#   Sensitivity analysis: collapses the municipality-month panel to
#   microregion-months and rebuilds the lag variables on the aggregated
#   series. Column names match the municipality panel, so analysis scripts
#   only swap `code_municip` for `code_micro` as the FE.
#
# Aggregation rules (within (code_micro, date_month)):
#   - total_cases, population               : sum
#   - lat / lon                             : population-weighted mean
#   - exposure intensity                    : population-weighted mean
#       (avg_pm25, q90_pm25, sd_pm25, days_above_*, no2_days_above_*,
#        co_days_above_*, go3_days_above_*, avg_no2/co/go3,
#        avg_temp, avg_precip, avg_hum, urban_area_prop, prop_geneXpert)
#   - aids_rate_per_100k                    : state-level, take first
#   - abbrev_state                          : state of the most populous
#       municipality (microregions lie within one state)
#
# Lags are rebuilt with the helpers used in 02_prepare_panel_TB_pm25_data.R.
#
# Run order:
#   1. 02_prepare_panel_TB_pm25_data.R  (creates muni-level panel)
#   2. this script                       (creates microregion-level panel)
#   3. 04_analysis/threshold/16_microregion/* (analysis scripts)
#
# Output: brazil_tb_pm25_<source>_collapsed_microregion_analysis_data.rds
#
# PM25_SOURCE selects the source panel (default "GFED_fire").
# ============================================================================ #

remove(list = ls())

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
# geobr::lookup_muni() gives the IBGE hierarchy. Its code_muni has 7 digits,
# the panel's code_municip 6.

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
# Drop existing lag columns. They are rebuilt on the aggregated series.

cat("\nDropping pre-existing lag columns (will be rebuilt on aggregated panel)...\n")
lag_pattern <- "_lag\\d+mo$|_lead\\d+mo$|_dist_lag\\d+mo$|_dist_lead\\d+mo$|_PDL\\d+mo|_wDL\\d+mo$"
lag_cols    <- grep(lag_pattern, names(muni_panel), value = TRUE)
# Also drop the non-distributed and collapsed-window lag columns
collapsed_cols <- grep("^pm25_exceed\\d+_lag\\d+mo$|^no2_exceed\\d+_lag\\d+mo$|^co_exceed\\d+_lag\\d+mo$|^go3_exceed\\d+_lag\\d+mo$|_lag\\d+_\\d+mo$", names(muni_panel), value = TRUE)
drop_cols <- union(lag_cols, collapsed_cols)
cat(sprintf("  Dropping %d lag columns\n", length(drop_cols)))
muni_panel <- muni_panel[, setdiff(names(muni_panel), drop_cols), drop = FALSE]


# Population-weighted mean ignoring NA. NA if no valid weight.
pwmean <- function(x, w) {
  ok <- !is.na(x) & !is.na(w) & w > 0
  if (!any(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}

# Contemporaneous columns aggregated as population-weighted means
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

required_cols <- c("code_micro", "date_month", "year", "month",
                   "abbrev_state", "population", OUTCOME_VAR, "lat", "lon")
miss_required <- setdiff(required_cols, names(muni_panel))
if (length(miss_required) > 0) {
  stop("Missing required columns for aggregation: ",
       paste(miss_required, collapse = ", "))
}

cat("\nAggregating to (code_micro, date_month)...\n")
t0 <- Sys.time()

muni_dt <- as.data.frame(muni_panel)

aggregate_one_month <- function(df) {
  pop_total <- sum(df$population, na.rm = TRUE)

  # Microregions lie within one state. Use the most populous municipality's
  # state in case the lookup disagrees.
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

  # AIDS rate is state-level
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


# Copy code_micro into code_municip before building lags. get_lag_matrix()
# lags within "code_municip", and downstream helpers (clean_panel_data,
# prepare_bam_factors, vcov_conley_bam) also key on it.
micro_panel$code_municip <- micro_panel$code_micro


# ============================================================================ #
# 4. REBUILD LAG VARIABLES ON THE AGGREGATED PANEL
# ============================================================================ #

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
# 5. QUICK SANITY CHECKS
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
# The two totals should agree.

for (v in intersect(c("avg_pm25", "avg_temp", "days_above_25"),
                    names(micro_panel))) {
  vals <- micro_panel[[v]]
  cat(sprintf("  %-20s  range = [%.3f, %.3f]   median = %.3f\n",
    v, min(vals, na.rm = TRUE), max(vals, na.rm = TRUE),
    median(vals, na.rm = TRUE)))
}

expected_lag <- "pm25_exceed25_dist_lag12mo"
if (expected_lag %in% names(micro_panel)) {
  cat(sprintf("  %-30s  present, NA frac = %.3f\n",
    expected_lag, mean(is.na(micro_panel[[expected_lag]]))))
} else {
  warning("Expected lag column ", expected_lag, " not present in output panel.")
}


# ============================================================================ #
# 6. SAVE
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
