# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Create sex-stratified TB case counts (slim, disk-saving)
# ------------------------------------------------------------------------------
# Description:
# Loads the raw SINAN TB data and produces a slim municipality-month case-count
# table stratified by sex. Unlike 02_prepare_age_stratified_panel_data.R and
# 05_prepare_hiv_stratified_panel_data.R, this script does NOT duplicate the
# full panel regression dataset on disk. It writes only the new columns:
#
#   code_municip  date_month  cases_male  cases_female
#
# The downstream analysis script joins these counts onto the existing panel
# data in memory at runtime, which keeps the on-disk footprint to a few MB.
#
# Sex coding in SINAN (CS_SEXO):
#   "M" = Male
#   "F" = Female
#   "I" or NA = Unknown
#
# Cases with sex == "I" / missing are excluded from sex-specific counts but
# remain in total_cases. Coverage is reported.
#
# Output:
#   {DATA_PROCESSED}/panel_regression_data/brazil_tb_sex_case_counts.rds
#
# Run order:
#   1. (optional) 01c_fetch_sex_populations.R  - if you want sex-specific pop
#                                                offsets instead of total pop
#   2. This script
#   3. code/04_analysis/threshold/17_sex_stratification/run_sex_stratified_penalized.R
# ==============================================================================

remove(list = ls())

# ==============================================================================
# 0. SETUP
# ==============================================================================

source(here::here("00_config/init.R"))

cat("==============================================================\n")
cat("CREATE SEX-STRATIFIED TB CASE COUNTS (slim)\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. LOAD RAW TB DATA AND COMPUTE SEX-STRATIFIED CASE COUNTS
# ==============================================================================

cat("Loading raw TB data for sex stratification...\n")
tb_raw <- readRDS(TB_DATA)
# Case definition: new and relapse only (TB_ENTRY_TYPES, config.R), matching
# the main panel outcome (total_cases).
tb_raw <- tb_raw[as.character(tb_raw$TRATAMENTO) %in% TB_ENTRY_TYPES, ]
cat(sprintf("  New + relapse records (TRATAMENTO %s): %s\n",
    paste(TB_ENTRY_TYPES, collapse = ","), format(nrow(tb_raw), big.mark = ",")))

tb_raw <- tb_raw %>%
    mutate(
        diag_date    = as.Date(DT_DIAG, format = "%Y-%m-%d"),
        date_month   = as.Date(format(diag_date, "%Y-%m-01")),
        # Residence at notification (ID_MN_RESI), else current residence
        # (ID_MUNIC_2), else notification municipality (ID_MUNICIP); see
        # coalesce_municip.R.
        code_municip = coalesce_municip(ID_MN_RESI, ID_MUNIC_2, ID_MUNICIP),
        sex_raw      = toupper(trimws(as.character(CS_SEXO))),
        sex          = dplyr::case_when(
            sex_raw == "M" ~ "male",
            sex_raw == "F" ~ "female",
            TRUE           ~ NA_character_
        )
    ) %>%
    filter(!is.na(diag_date), !is.na(code_municip))

cat(sprintf("  Raw TB records: %s\n", format(nrow(tb_raw), big.mark = ",")))

# Sex coverage
n_male    <- sum(tb_raw$sex == "male",   na.rm = TRUE)
n_female  <- sum(tb_raw$sex == "female", na.rm = TRUE)
n_unknown <- sum(is.na(tb_raw$sex))
n_total   <- nrow(tb_raw)
cat(sprintf("  CS_SEXO distribution:\n"))
cat(sprintf("    Male    : %s (%.2f%%)\n",
    format(n_male, big.mark = ","), 100 * n_male / n_total))
cat(sprintf("    Female  : %s (%.2f%%)\n",
    format(n_female, big.mark = ","), 100 * n_female / n_total))
cat(sprintf("    Unknown : %s (%.2f%%)\n",
    format(n_unknown, big.mark = ","), 100 * n_unknown / n_total))

SEX_GROUPS <- c("male", "female")

sex_counts_list <- lapply(SEX_GROUPS, function(s) {
    tb_raw %>%
        filter(!is.na(sex), sex == s) %>%
        group_by(code_municip, date_month) %>%
        summarise(cases = dplyr::n(), .groups = "drop") %>%
        rename(!!paste0("cases_", s) := cases)
})
names(sex_counts_list) <- SEX_GROUPS

cat("\nSex-stratified case counts (totals):\n")
for (s in SEX_GROUPS) {
    case_col <- paste0("cases_", s)
    total <- sum(sex_counts_list[[s]][[case_col]], na.rm = TRUE)
    cat(sprintf("  %-7s : %s cases\n", s, format(total, big.mark = ",")))
}

rm(tb_raw)
gc(verbose = FALSE)


# ==============================================================================
# 2. ASSEMBLE A SLIM (code_municip x date_month) TABLE
# ==============================================================================
# The downstream analysis script restricts dates with [START_DATE, END_DATE].
# We keep all observed (muni, month) pairs here; trimming happens at runtime,
# which keeps this prep step independent of the analysis window.

slim <- sex_counts_list[["male"]] %>%
    full_join(sex_counts_list[["female"]],
              by = c("code_municip", "date_month"))

# Replace NA cell counts with 0 (a missing cell means no cases of that sex
# in that muni-month, not missing data).
slim$cases_male  [is.na(slim$cases_male)]   <- 0L
slim$cases_female[is.na(slim$cases_female)] <- 0L

# Drop rows with completely zero counts to avoid storing empty cells
# unnecessarily. The analysis-side left_join + na->0 fill recovers them.
n_before <- nrow(slim)
slim <- slim %>% filter(cases_male > 0 | cases_female > 0)
cat(sprintf(
    "\n  Slim table: %s rows (dropped %s all-zero (muni, month) pairs)\n",
    format(nrow(slim), big.mark = ","),
    format(n_before - nrow(slim), big.mark = ",")
))

# Use the smallest integer type that fits — counts are tiny per muni-month.
slim$cases_male   <- as.integer(slim$cases_male)
slim$cases_female <- as.integer(slim$cases_female)


# ==============================================================================
# 3. SUMMARY STATISTICS
# ==============================================================================

cat("\n--- Sex-stratified slim table summary ---\n")
cat(sprintf("  Date range: %s to %s\n",
    as.character(min(slim$date_month, na.rm = TRUE)),
    as.character(max(slim$date_month, na.rm = TRUE))
))
cat(sprintf("  Municipalities (any cases): %d\n",
    n_distinct(slim$code_municip)))
cat(sprintf("  Rows: %s\n", format(nrow(slim), big.mark = ",")))

for (s in SEX_GROUPS) {
    case_col <- paste0("cases_", s)
    vals <- slim[[case_col]]
    cat(sprintf(
        "    %-7s: total=%s, mean=%.2f, median=%.0f, max=%d\n",
        s,
        format(sum(vals, na.rm = TRUE), big.mark = ","),
        mean(vals, na.rm = TRUE),
        median(vals, na.rm = TRUE),
        max(vals, na.rm = TRUE)
    ))
}


# ==============================================================================
# 4. SAVE (slim — does NOT duplicate the full panel)
# ==============================================================================

out_dir  <- file.path(DATA_PROCESSED, "panel_regression_data")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, "brazil_tb_sex_case_counts.rds")

cat(sprintf("\nSaving: %s\n", basename(out_file)))
saveRDS(slim, out_file, compress = "xz")
sz_mb <- file.info(out_file)$size / 1024 / 1024
cat(sprintf("  %s rows x %d cols, on-disk size = %.2f MB\n",
    format(nrow(slim), big.mark = ","), ncol(slim), sz_mb))

cat("\n==============================================================\n")
cat("SEX-STRATIFIED CASE COUNTS READY\n")
cat("==============================================================\n")
