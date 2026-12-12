# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Create bacteriologically-confirmed-cases panel regression data
# ------------------------------------------------------------------------------
# Description:
# Counts bacteriologically confirmed TB cases per municipality-month from the
# raw SINAN data and joins them onto the main panel, for the
# laboratory-confirmed-only sensitivity analysis. Clinically diagnosed cases
# may depend more on health-system factors than on true incidence, so this
# tests the PM2.5 -> TB association under a more specific case definition.
#
# Confirmation rule:
#   A case is confirmed if any included field is positive at diagnosis
#   (code 1, or codes 1 or 2 for TEST_MOLEC). NA counts as not confirmed.
#   Two rules, chosen with the BAC_RULE environment variable:
#     culture_xpert   (default) CULTURA_ES, CULTURA_OU, TEST_MOLEC
#     smear_inclusive also BACILOSC_E and BACILOSC_O (WHO definition). Saved
#                     with a "_smear_inclusive" file suffix.
#
#   Fields:
#     BACILOSC_E   sputum smear, 1st sample (at diagnosis)
#     BACILOS_E2   sputum smear, 2nd sample (at diagnosis, SINAN v4 only)
#     BACILOSC_O   smear of other material (extra-pulmonary)
#     CULTURA_ES   sputum culture
#     CULTURA_OU   culture of other material (extra-pulmonary)
#     TEST_MOLEC   rapid molecular test (Xpert MTB/RIF)
#
#   BACILOS_E2 is not used. It exists only in SINAN v4, drops to about 0 from
#   2015 and inflates 2007-2014 counts by about 1.7 percentage points.
#   Follow-up smears (BACILOSC_1..6) and histopathology are not used.
#
#   The fields used are stored as attr(., "bac_rule_fields") on the panel.
#
# Case definition: new and relapse cases (TB_ENTRY_TYPES, config.R), as in
# the main panel.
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
# USER CONFIGURATION: bacteriological confirmation rule
# ==============================================================================
# BAC_RULE selects the rule (see header). BACILOS_E2 is in neither.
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
        # (ID_MUNIC_2), else notification municipality (ID_MUNICIP). See
        # coalesce_municip.R.
        code_municip = coalesce_municip(ID_MN_RESI, ID_MUNIC_2, ID_MUNICIP)
    ) %>%
    filter(!is.na(diag_date), !is.na(code_municip))

cat(sprintf("  Raw TB records: %s\n", format(nrow(tb_raw), big.mark = ",")))

# Confirmed if any included field is positive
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

# Positives per included field, for checking the rule
cat("  Positives per included field (NA treated as not positive):\n")
for (f in BAC_INCLUDE_FIELDS) {
    n_f <- if (f == "TEST_MOLEC") sum(tb_raw[[f]] %in% c(1, 2))
           else                   sum(tb_raw[[f]] == 1, na.rm = TRUE)
    cat(sprintf("    %-12s : %s\n", f, format(n_f, big.mark = ",")))
}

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

# No confirmed case in that municipality-month -> 0
panel_data$cases_bac_confirmed[is.na(panel_data$cases_bac_confirmed)] <- 0L

# Check: confirmed cases never exceed total notified cases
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

# Store the rule on the panel so the analysis can report it.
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
