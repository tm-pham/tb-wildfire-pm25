# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Create bacteriologically-confirmed-cases panel regression data
# ------------------------------------------------------------------------------
# Description:
# Loads the raw SINAN TB data, flags each case as bacteriologically confirmed
# or not, and creates a municipality-month case count restricted to
# bacteriologically-confirmed cases. This count is merged onto the existing
# panel regression dataset (which already contains exposure lags, climate
# covariates, and fixed-effect variables), producing an analysis-ready panel
# for the bacteriologically-confirmed-only sensitivity analysis.
#
# Bacteriological confirmation rule (CONFIGURABLE):
#   The rule is set by the BAC_INCLUDE_FIELDS vector at the top of the
#   USER CONFIGURATION section below. A case is "bacteriologically
#   confirmed" if ANY listed field is positive at diagnosis (== 1, except
#   TEST_MOLEC which uses %in% c(1, 2) for "detectable" results).
#
#   Supported fields:
#     BACILOSC_E   sputum smear, 1st sample (at diagnosis)
#     BACILOS_E2   sputum smear, 2nd sample (at diagnosis; v4-only field)
#     BACILOSC_O   smear of other material (extra-pulmonary)
#     CULTURA_ES   sputum culture
#     CULTURA_OU   culture of other material (extra-pulmonary)
#     TEST_MOLEC   rapid molecular (Xpert MTB/RIF)
#
#   Default excludes BACILOS_E2: it is a v4-only SINAN field that drops
#   to ~0 from 2015 onward and creates a 2007-2014 inflation artefact
#   (~+1.7 pp during those years only), undermining time-consistency of
#   the outcome. Re-include it by adding "BACILOS_E2" to BAC_INCLUDE_FIELDS.
#
#   Follow-up smears (BACILOSC_1..6, during treatment) and HISTOPATOL
#   (histopathology) are excluded by design and not exposed as options.
#   NA on the indicator is treated as "not confirmed" (conservative).
#
#   The chosen rule is attached to the saved panel as attr(., "bac_rule_fields")
#   so the analysis script can echo it into the run README automatically.
#
#   Two named rules, picked with the BAC_RULE env var:
#     culture_xpert   (default) culture or rapid molecular test
#     smear_inclusive adds BACILOSC_E / BACILOSC_O smear (WHO definition, R2-3);
#                     saved with a "_smear_inclusive" file suffix so both
#                     panels coexist.
#
# Case definition: new and relapse only (TB_ENTRY_TYPES, config.R), matching
# the main panel outcome.
#
# Rationale:
# Total notified cases include clinically diagnosed cases (radiographic /
# clinical / contact-tracing criteria) that may be more sensitive to
# health-system factors than to true incidence. Restricting to laboratory-
# confirmed cases tests whether the PM2.5 -> TB association persists under a
# more specific case definition.
#
# Output:
#   {DATA_PROCESSED}/panel_regression_data/
#     brazil_tb_pm25_{PM25_SOURCE}_collapsed_bac_confirmed_analysis_data.rds
#
# Run order:
#   1. This script (creates the bac-confirmed panel)
#   2. code/04_analysis/threshold/18_bacteriological_confirmation/
#        run_bac_confirmed_penalized.R
# ==============================================================================

remove(list = ls())

# ==============================================================================
# 0. SETUP
# ==============================================================================

PM25_SOURCE <- Sys.getenv("PM25_SOURCE", unset = "GFED_fire")
Sys.setenv(PM25_SOURCE = PM25_SOURCE)

source(here::here("00_config/init.R"))

# ==============================================================================
# USER CONFIGURATION — bacteriological confirmation rule
# ==============================================================================
# BACILOS_E2 excluded from both rules (see docstring above for rationale).
BAC_RULE <- Sys.getenv("BAC_RULE", unset = "culture_xpert")
BAC_INCLUDE_FIELDS <- switch(BAC_RULE,
    culture_xpert = c(
        "CULTURA_ES",   # sputum culture
        "CULTURA_OU",   # culture of other material (extra-pulmonary)
        "TEST_MOLEC"    # rapid molecular (Xpert MTB/RIF; positive = codes 1 or 2)
    ),
    smear_inclusive = c(
        "BACILOSC_E",   # sputum smear, 1st sample (at diagnosis)
        "BACILOSC_O",   # smear of other material (extra-pulmonary)
        "CULTURA_ES",
        "CULTURA_OU",
        "TEST_MOLEC"
    ),
    stop("Unknown BAC_RULE: ", BAC_RULE, " (use culture_xpert or smear_inclusive)")
)
BAC_FILE_SUFFIX <- if (BAC_RULE == "culture_xpert") "" else paste0("_", BAC_RULE)

# Catch typos / unsupported field names early.
BAC_SUPPORTED <- c("BACILOSC_E", "BACILOS_E2", "BACILOSC_O",
                   "CULTURA_ES", "CULTURA_OU", "TEST_MOLEC")
stopifnot(all(BAC_INCLUDE_FIELDS %in% BAC_SUPPORTED))

cat("==============================================================\n")
cat("CREATE BACTERIOLOGICALLY-CONFIRMED PANEL DATA\n")
cat("PM2.5 source:", PM25_SOURCE, "\n")
cat("Bac-confirmation rule fields (", length(BAC_INCLUDE_FIELDS), "):\n", sep = "")
cat(paste0("  - ", BAC_INCLUDE_FIELDS, collapse = "\n"), "\n", sep = "")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. LOAD RAW TB DATA AND FLAG BACTERIOLOGICAL CONFIRMATION
# ==============================================================================

cat("Loading raw TB data...\n")
tb_raw <- readRDS(TB_DATA)
tb_raw <- tb_raw[as.character(tb_raw$TRATAMENTO) %in% TB_ENTRY_TYPES, ]
cat(sprintf("  New + relapse records (TRATAMENTO %s): %s\n",
    paste(TB_ENTRY_TYPES, collapse = ","), format(nrow(tb_raw), big.mark = ",")))

tb_raw <- tb_raw %>%
    mutate(
        diag_date    = as.Date(DT_DIAG, format = "%Y-%m-%d"),
        year         = as.integer(format(diag_date, "%Y")),
        date_month   = as.Date(format(diag_date, "%Y-%m-01")),
        # Residence at notification (ID_MN_RESI), else current residence
        # (ID_MUNIC_2), else notification municipality (ID_MUNICIP); see
        # coalesce_municip.R.
        code_municip = coalesce_municip(ID_MN_RESI, ID_MUNIC_2, ID_MUNICIP)
    ) %>%
    filter(!is.na(diag_date), !is.na(code_municip))

cat(sprintf("  Raw TB records: %s\n", format(nrow(tb_raw), big.mark = ",")))

# Bacteriological confirmation flag (built from BAC_INCLUDE_FIELDS)
pos_per_field <- lapply(BAC_INCLUDE_FIELDS, function(f) {
    if (f == "TEST_MOLEC") tb_raw[[f]] %in% c(1, 2)
    else                   (tb_raw[[f]] == 1) %in% TRUE  # NA -> FALSE
})
tb_raw$bac_confirmed <- as.integer(Reduce(`|`, pos_per_field))
tb_raw$bac_confirmed[is.na(tb_raw$bac_confirmed)] <- 0L

n_bac    <- sum(tb_raw$bac_confirmed == 1L)
n_total  <- nrow(tb_raw)
pct_bac  <- 100 * n_bac / n_total
cat(sprintf(
    "  Bacteriologically confirmed: %s of %s (%.1f%%)\n",
    format(n_bac, big.mark = ","), format(n_total, big.mark = ","), pct_bac
))

# Per-method positivity for the configured rule (helps audit the choice)
cat("  Positives per included field (NA treated as not positive):\n")
for (f in BAC_INCLUDE_FIELDS) {
    n_f <- if (f == "TEST_MOLEC") sum(tb_raw[[f]] %in% c(1, 2))
           else                   sum(tb_raw[[f]] == 1, na.rm = TRUE)
    cat(sprintf("    %-12s : %s\n", f, format(n_f, big.mark = ",")))
}

# Aggregate to municipality-month, restricted to bac-confirmed cases
bac_counts <- tb_raw %>%
    filter(bac_confirmed == 1L) %>%
    group_by(code_municip, date_month) %>%
    summarise(cases_bac_confirmed = n(), .groups = "drop")

cat(sprintf(
    "\n  Confirmed-case municipality-months with >=1 case: %s\n",
    format(nrow(bac_counts), big.mark = ",")
))

rm(tb_raw)
gc()


# ==============================================================================
# 2. LOAD EXISTING PANEL DATA AND MERGE BAC-CONFIRMED COUNTS
# ==============================================================================

cat("\nLoading existing panel regression data...\n")
cat("  File:", REGRESSION_DATA, "\n")

panel_data <- readRDS(file.path(DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA))
cat(sprintf("  Panel: %s rows x %d cols\n",
    format(nrow(panel_data), big.mark = ","), ncol(panel_data)))

panel_data <- panel_data %>%
    left_join(bac_counts, by = c("code_municip", "date_month"))

# Fill NAs with 0 (no bac-confirmed case in that municipality-month)
panel_data$cases_bac_confirmed[is.na(panel_data$cases_bac_confirmed)] <- 0L

# Sanity check: bac-confirmed must never exceed total notified
if ("total_cases" %in% names(panel_data)) {
    over_idx <- which(
        !is.na(panel_data$total_cases) &
            panel_data$cases_bac_confirmed > panel_data$total_cases
    )
    if (length(over_idx) > 0) {
        cat(sprintf(
            "\n  WARNING: %d rows where cases_bac_confirmed > total_cases\n",
            length(over_idx)
        ))
        print(utils::head(panel_data[over_idx,
            c("code_municip", "date_month", "total_cases", "cases_bac_confirmed")]))
    } else {
        cat("\n  Sanity check: cases_bac_confirmed <= total_cases on all rows.\n")
    }
}

rm(bac_counts)


# ==============================================================================
# 3. SUMMARY STATISTICS
# ==============================================================================

cat("\n--- Bac-confirmed panel summary ---\n")
cat(sprintf("  Date range: %s to %s\n",
    as.character(min(panel_data$date_month, na.rm = TRUE)),
    as.character(max(panel_data$date_month, na.rm = TRUE))
))
cat(sprintf("  Municipalities: %d\n", n_distinct(panel_data$code_municip)))
cat(sprintf("  Total observations: %s\n", format(nrow(panel_data), big.mark = ",")))
cat(sprintf("  Total columns: %d\n", ncol(panel_data)))

vals <- panel_data$cases_bac_confirmed
zeros <- sum(vals == 0, na.rm = TRUE)
cat(sprintf(
    "  cases_bac_confirmed: total=%s, mean=%.2f, median=%.0f, zero-months=%.1f%%\n",
    format(sum(vals, na.rm = TRUE), big.mark = ","),
    mean(vals, na.rm = TRUE),
    median(vals, na.rm = TRUE),
    100 * zeros / length(vals)
))

if ("total_cases" %in% names(panel_data)) {
    tot <- panel_data$total_cases
    cat(sprintf(
        "  total_cases (reference):    total=%s, mean=%.2f, median=%.0f\n",
        format(sum(tot, na.rm = TRUE), big.mark = ","),
        mean(tot, na.rm = TRUE),
        median(tot, na.rm = TRUE)
    ))
    cat(sprintf(
        "  Confirmed share of notified cases (panel): %.1f%%\n",
        100 * sum(vals, na.rm = TRUE) / sum(tot, na.rm = TRUE)
    ))
}


# ==============================================================================
# 4. SAVE
# ==============================================================================

output_file <- file.path(
    DATA_PROCESSED,
    "panel_regression_data",
    sprintf("brazil_tb_pm25_%s_collapsed_bac_confirmed%s_analysis_data.rds",
            PM25_SOURCE, BAC_FILE_SUFFIX)
)

# Record the chosen rule on the panel so downstream scripts can echo it.
attr(panel_data, "bac_rule_fields") <- BAC_INCLUDE_FIELDS

cat(sprintf("\nSaving: %s\n", basename(output_file)))
saveRDS(panel_data, output_file)
cat(sprintf("  Saved: %s rows x %d cols to %s\n",
    format(nrow(panel_data), big.mark = ","), ncol(panel_data), basename(output_file)
))
cat(sprintf("  attr(., 'bac_rule_fields') = %s\n",
    paste(BAC_INCLUDE_FIELDS, collapse = ", ")))

cat("\n==============================================================\n")
cat("BAC-CONFIRMED PANEL DATA READY\n")
cat("==============================================================\n")
