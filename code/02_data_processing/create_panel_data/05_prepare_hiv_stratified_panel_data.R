# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Create HIV-stratified panel regression data
# ------------------------------------------------------------------------------
# Description:
# Loads the raw SINAN TB data, stratifies by HIV status, and creates
# municipality-month case counts for HIV-positive and HIV-negative groups.
# These are then merged onto the existing panel regression dataset (which
# already contains exposure lags, climate covariates, and fixed-effect
# variables), producing an analysis-ready HIV-stratified panel.
#
# HIV status coding in SINAN:
#   1 = Positive (HIV+)
#   2 = Negative (HIV-)
#   0, 3, 4, 9, NA = Not tested / Unknown / Other
#
# Stratification convention (decided 2026-05-01):
#   HIV+  = hiv_status == 1
#   HIV-  = everything else (2, 0, 3, 4, 9, NA) — i.e. cases NOT confirmed HIV+
# Untested / unknown TB cases are pooled with confirmed-negative because
# Brazil's HIV prevalence is low and assigning them to the negative group
# is the conservative null-biasing choice. Under this rule the sum
# cases_hiv_positive + cases_hiv_negative equals total_cases by construction.
#
# Output:
#   {DATA_PROCESSED}/panel_regression_data/
#     brazil_tb_pm25_{PM25_SOURCE}_collapsed_hiv_stratified_analysis_data.rds
#
# Run order:
#   1. This script (creates the HIV-stratified panel)
#   2. code/04_analysis/threshold/14_hiv_stratification/run_hiv_stratified_penalized.R
# ==============================================================================

remove(list = ls())

# ==============================================================================
# 0. SETUP
# ==============================================================================

PM25_SOURCE <- Sys.getenv("PM25_SOURCE", unset = "GFED_fire")
Sys.setenv(PM25_SOURCE = PM25_SOURCE)

source(here::here("00_config/init.R"))

cat("==============================================================\n")
cat("CREATE HIV-STRATIFIED PANEL DATA\n")
cat("PM2.5 source:", PM25_SOURCE, "\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. LOAD RAW TB DATA AND COMPUTE HIV-STRATIFIED CASE COUNTS
# ==============================================================================

cat("Loading raw TB data for HIV stratification...\n")
tb_raw <- readRDS(TB_DATA)
# Case definition: new and relapse only (TB_ENTRY_TYPES, config.R), matching
# the main panel outcome (total_cases).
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
        code_municip = coalesce_municip(ID_MN_RESI, ID_MUNIC_2, ID_MUNICIP),
        hiv_status   = as.integer(as.character(HIV))
    ) %>%
    filter(!is.na(diag_date), !is.na(code_municip))

cat(sprintf("  Raw TB records: %s\n", format(nrow(tb_raw), big.mark = ",")))

# HIV status distribution
cat("  HIV status distribution:\n")
print(table(tb_raw$hiv_status, useNA = "ifany"))

# Define HIV groups (NA / untested -> negative, see header note)
# HIV+: hiv_status == 1
# HIV-: !is.na(hiv_status) & hiv_status != 1, OR is.na(hiv_status)
HIV_GROUPS <- c("hiv_positive", "hiv_negative")

HIV_GROUP_LABELS <- c(
    "hiv_positive" = "HIV+ (confirmed positive)",
    "hiv_negative" = "HIV- (negative or unknown)"
)

# Build per-group filter expressions explicitly so the assignment rule is
# auditable in one place.
hiv_filter <- list(
    hiv_positive = function(x) !is.na(x) & x == 1,
    hiv_negative = function(x) is.na(x) | x != 1
)

hiv_counts_list <- lapply(HIV_GROUPS, function(grp) {
    keep <- hiv_filter[[grp]](tb_raw$hiv_status)
    tb_raw[keep, , drop = FALSE] %>%
        group_by(code_municip, date_month) %>%
        summarise(cases = n(), .groups = "drop") %>%
        rename(!!paste0("cases_", grp) := cases)
})
names(hiv_counts_list) <- HIV_GROUPS

cat("\nHIV-stratified case counts (total across all municipality-months):\n")
for (grp in HIV_GROUPS) {
    case_col <- paste0("cases_", grp)
    total <- sum(hiv_counts_list[[grp]][[case_col]], na.rm = TRUE)
    cat(sprintf("  %s: %s cases\n", HIV_GROUP_LABELS[grp],
        format(total, big.mark = ",")))
}

# Coverage check (under the new convention this should be 100%)
total_hiv_cases <- sum(sapply(HIV_GROUPS, function(grp) {
    case_col <- paste0("cases_", grp)
    sum(hiv_counts_list[[grp]][[case_col]], na.rm = TRUE)
}))
total_all_cases <- nrow(tb_raw)
pct_assigned <- 100 * total_hiv_cases / total_all_cases
cat(sprintf("\n  Cases assigned to a group: %.1f%% of total records\n",
    pct_assigned))
if (abs(pct_assigned - 100) > 0.01) {
    stop(sprintf(
        "HIV stratification did not partition all cases (%.2f%%). Check filter rule.",
        pct_assigned
    ))
}

# Confirmed-positive fraction is the key ascertainment indicator under
# the new convention: it varies with HIV testing rollout over time.
n_confirmed_pos <- sum(hiv_counts_list[["hiv_positive"]][["cases_hiv_positive"]],
    na.rm = TRUE)
cat(sprintf(
    "  Confirmed HIV+ (overall): %s cases (%.1f%% of total)\n",
    format(n_confirmed_pos, big.mark = ","),
    100 * n_confirmed_pos / total_all_cases
))

rm(tb_raw)
gc()


# ==============================================================================
# 2. LOAD EXISTING PANEL DATA AND MERGE HIV COUNTS
# ==============================================================================

cat("\nLoading existing panel regression data...\n")
cat("  File:", REGRESSION_DATA, "\n")

panel_data <- readRDS(file.path(DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA))
cat(sprintf("  Panel: %s rows x %d cols\n",
    format(nrow(panel_data), big.mark = ","), ncol(panel_data)))

# Merge HIV-stratified counts
for (grp in HIV_GROUPS) {
    panel_data <- panel_data %>%
        left_join(hiv_counts_list[[grp]], by = c("code_municip", "date_month"))
}

# Fill NA counts with 0. Under the new convention NAs only occur where
# there were no TB cases at all — the HIV+/HIV- partition is exact when
# at least one case exists.
for (grp in HIV_GROUPS) {
    case_col <- paste0("cases_", grp)
    panel_data[[case_col]][is.na(panel_data[[case_col]])] <- 0L
}

rm(hiv_counts_list)

# Strict partition check: HIV+ + HIV- must equal total_cases on every row
# where total_cases is observed. Any deviation indicates a bug.
hiv_cols <- paste0("cases_", HIV_GROUPS)
panel_data$cases_hiv_sum <- rowSums(panel_data[, hiv_cols, drop = FALSE])
mismatch_idx <- which(
    !is.na(panel_data$total_cases) &
    panel_data$cases_hiv_sum != panel_data$total_cases
)
if (length(mismatch_idx) > 0) {
    cat(sprintf(
        "\n  WARNING: %d rows where HIV+ + HIV- != total_cases\n",
        length(mismatch_idx)
    ))
    cat("  First few mismatches:\n")
    print(utils::head(panel_data[mismatch_idx,
        c("code_municip", "date_month", "total_cases", hiv_cols)]))
} else {
    cat("\n  Partition check: HIV+ + HIV- == total_cases on all rows.\n")
}

panel_data$cases_hiv_sum <- NULL


# ==============================================================================
# 3. SUMMARY STATISTICS
# ==============================================================================

cat("\n--- HIV-stratified panel summary ---\n")
cat(sprintf("  Date range: %s to %s\n",
    as.character(min(panel_data$date_month, na.rm = TRUE)),
    as.character(max(panel_data$date_month, na.rm = TRUE))
))
cat(sprintf("  Municipalities: %d\n", n_distinct(panel_data$code_municip)))
cat(sprintf("  Total observations: %s\n", format(nrow(panel_data), big.mark = ",")))
cat(sprintf("  Total columns: %d\n", ncol(panel_data)))

cat("\n  Per-group summary:\n")
for (grp in HIV_GROUPS) {
    case_col <- paste0("cases_", grp)
    vals <- panel_data[[case_col]]
    zeros <- sum(vals == 0, na.rm = TRUE)
    cat(sprintf("    %s: total=%s, mean=%.2f, median=%.0f, zero-months=%.1f%%\n",
        HIV_GROUP_LABELS[grp],
        format(sum(vals, na.rm = TRUE), big.mark = ","),
        mean(vals, na.rm = TRUE),
        median(vals, na.rm = TRUE),
        100 * zeros / length(vals)
    ))
}


# ==============================================================================
# 4. SAVE
# ==============================================================================

output_file <- file.path(
    DATA_PROCESSED,
    "panel_regression_data",
    sprintf("brazil_tb_pm25_%s_collapsed_hiv_stratified_analysis_data.rds", PM25_SOURCE)
)

cat(sprintf("\nSaving: %s\n", basename(output_file)))
saveRDS(panel_data, output_file)
cat(sprintf("  Saved: %s rows x %d cols to %s\n",
    format(nrow(panel_data), big.mark = ","), ncol(panel_data), basename(output_file)
))

cat("\n==============================================================\n")
cat("HIV-STRATIFIED PANEL DATA READY\n")
cat("==============================================================\n")
