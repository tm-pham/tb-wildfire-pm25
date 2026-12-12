# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Create age-stratified panel regression data
# ------------------------------------------------------------------------------
# Description:
# Computes age from birth year (ANO_NASC) in the raw SINAN TB data, counts
# cases per municipality-month and age group, and merges the counts and
# age-specific populations onto the panel regression dataset.
#
# Age groups:
#   Pediatric (0-14):    mainly recent transmission
#   Working-age (15-59): recent transmission and reactivation
#   Elderly (60+):       highest reactivation risk
#
# Age = year of diagnosis - ANO_NASC (birth year)
# Implausible ages (< 0 or > 120) and missing birth years are excluded from
# age-specific counts but remain in total_cases.
#
# Output:
#   {DATA_PROCESSED}/panel_regression_data/
#     brazil_tb_pm25_{PM25_SOURCE}_collapsed_age_stratified_analysis_data.rds
# ==============================================================================

remove(list = ls())

# ==============================================================================
# 0. SETUP
# ==============================================================================

Sys.setenv(PM25_SOURCE = "GFED_fire")
PM25_SOURCE <- Sys.getenv("PM25_SOURCE")

source(here::here("00_config/init.R"))

cat("==============================================================\n")
cat("CREATE AGE-STRATIFIED PANEL DATA\n")
cat("PM2.5 source:", PM25_SOURCE, "\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")

# ==============================================================================
# AGE GROUP DEFINITIONS
# ==============================================================================

AGE_GROUPS <- list(
    "pediatric_0_14"    = c(0, 14),
    "working_age_15_59" = c(15, 59),
    "elderly_60_plus"   = c(60, Inf)
)

AGE_GROUP_LABELS <- c(
    "pediatric_0_14"    = "Pediatric (0-14)",
    "working_age_15_59" = "Working-age (15-59)",
    "elderly_60_plus"   = "Elderly (60+)"
)


# ==============================================================================
# 1. LOAD RAW TB DATA AND COMPUTE AGE-STRATIFIED CASE COUNTS
# ==============================================================================

cat("Loading raw TB data for age stratification...\n")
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
        # (ID_MUNIC_2), else notification municipality (ID_MUNICIP). See
        # coalesce_municip.R.
        code_municip = coalesce_municip(ID_MN_RESI, ID_MUNIC_2, ID_MUNICIP),
        birth_year   = as.numeric(as.character(ANO_NASC)),
        age          = year - birth_year,
        age          = ifelse(age < 0 | age > 120, NA_real_, age)
    ) %>%
    filter(!is.na(diag_date), !is.na(code_municip))

cat(sprintf("  Raw TB records: %s\n", format(nrow(tb_raw), big.mark = ",")))

n_valid_age <- sum(!is.na(tb_raw$age))
cat(sprintf("  Valid age: %s (%.1f%%)\n",
    format(n_valid_age, big.mark = ","),
    100 * n_valid_age / nrow(tb_raw)
))

age_counts_list <- lapply(names(AGE_GROUPS), function(ag) {
    bounds <- AGE_GROUPS[[ag]]
    tb_raw %>%
        filter(!is.na(age), age >= bounds[1], age <= bounds[2]) %>%
        group_by(code_municip, date_month) %>%
        summarise(cases = n(), .groups = "drop") %>%
        rename(!!paste0("cases_", ag) := cases)
})
names(age_counts_list) <- names(AGE_GROUPS)

cat("\nAge-stratified case counts (total across all municipality-months):\n")
for (ag in names(AGE_GROUPS)) {
    case_col <- paste0("cases_", ag)
    total <- sum(age_counts_list[[ag]][[case_col]], na.rm = TRUE)
    cat(sprintf("  %s: %s cases\n", AGE_GROUP_LABELS[ag], format(total, big.mark = ",")))
}

rm(tb_raw)
gc()


# ==============================================================================
# 2. LOAD EXISTING PANEL DATA AND MERGE AGE COUNTS
# ==============================================================================

cat("\nLoading existing panel regression data...\n")
cat("  File:", REGRESSION_DATA, "\n")

panel_data <- readRDS(file.path(DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA))
cat(sprintf("  Panel: %s rows x %d cols\n", format(nrow(panel_data), big.mark = ","), ncol(panel_data)))

for (ag in names(AGE_GROUPS)) {
    panel_data <- panel_data %>%
        left_join(age_counts_list[[ag]], by = c("code_municip", "date_month"))
}

# No match means no cases in that age group
for (ag in names(AGE_GROUPS)) {
    case_col <- paste0("cases_", ag)
    panel_data[[case_col]][is.na(panel_data[[case_col]])] <- 0L
}

rm(age_counts_list)

# Age-specific counts must not exceed total_cases. They can be lower because
# of missing or implausible ages.
age_cols <- paste0("cases_", names(AGE_GROUPS))
panel_data$cases_age_sum <- rowSums(panel_data[, age_cols, drop = FALSE])
mismatch <- sum(panel_data$cases_age_sum > panel_data$total_cases, na.rm = TRUE)

if (mismatch > 0) {
    cat(sprintf("\n  Warning: %d rows where age-sum > total_cases (check age computation)\n", mismatch))
} else {
    pct_captured <- 100 * sum(panel_data$cases_age_sum) / sum(panel_data$total_cases)
    cat(sprintf("\n  Age-specific cases capture %.1f%% of total cases\n", pct_captured))
    cat("  (Remainder = missing or implausible birth year)\n")
}

panel_data$cases_age_sum <- NULL


# ==============================================================================
# 2b. ATTACH AGE-SPECIFIC POPULATION COLUMNS
# ==============================================================================
# Census 2010 and 2022 populations by age group (01b_fetch_age_populations.R),
# linearly interpolated between the censuses and held constant outside them.
# Adds pop_pediatric_0_14, pop_working_age_15_59 and pop_elderly_60_plus, the
# per-group offsets in run_age_stratified_penalized.R.

age_pop_file <- file.path(DATA_PROCESSED, "age_populations",
    "age_populations_census2010_2022.rds")

if (!file.exists(age_pop_file)) {
    stop("Age-population table not found: ", age_pop_file,
         "\nRun code/02_data_processing/create_panel_data/01b_fetch_age_populations.R first.")
}

cat("\nAttaching age-specific population columns...\n")
age_pop <- readRDS(age_pop_file)

# One row per (municipality, age group), one column per census year
age_pop_wide <- age_pop %>%
    tidyr::pivot_wider(
        id_cols     = c(code_municip, age_group),
        names_from  = census_year,
        names_prefix = "pop_",
        values_from = population
    )

panel_years <- sort(unique(as.integer(format(panel_data$date_month, "%Y"))))

# Yearly population per (municipality, age group). rule = 2 holds the end
# values constant outside 2010-2022.
interpolate_one <- function(p2010, p2022, years_out) {
    if (is.na(p2010) && is.na(p2022)) return(rep(NA_real_, length(years_out)))
    if (is.na(p2010)) return(rep(p2022, length(years_out)))
    if (is.na(p2022)) return(rep(p2010, length(years_out)))
    approx(c(2010, 2022), c(p2010, p2022),
           xout = years_out, rule = 2)$y
}

yearly_pop <- age_pop_wide %>%
    rowwise() %>%
    mutate(
        year_pop = list(tibble(
            year       = panel_years,
            population = interpolate_one(pop_2010, pop_2022, panel_years)
        ))
    ) %>%
    ungroup() %>%
    select(code_municip, age_group, year_pop) %>%
    tidyr::unnest(year_pop)

# One column per age group
yearly_pop_wide <- yearly_pop %>%
    tidyr::pivot_wider(
        id_cols     = c(code_municip, year),
        names_from  = age_group,
        names_prefix = "pop_",
        values_from = population
    )

panel_data <- panel_data %>%
    mutate(year = as.integer(format(date_month, "%Y"))) %>%
    left_join(yearly_pop_wide, by = c("code_municip", "year")) %>%
    select(-year)

# Sanity checks
pop_cols <- c("pop_pediatric_0_14", "pop_working_age_15_59", "pop_elderly_60_plus")
missing_pop_cols <- setdiff(pop_cols, names(panel_data))
if (length(missing_pop_cols) > 0) {
    warning("Missing age-population columns after merge: ",
            paste(missing_pop_cols, collapse = ", "))
} else {
    for (col in pop_cols) {
        na_frac <- mean(is.na(panel_data[[col]]))
        cat(sprintf("  %-22s : %.2f%% NA\n", col, 100 * na_frac))
    }

    # Sum of age-group populations vs total `population`
    panel_data$pop_age_sum <- rowSums(panel_data[, pop_cols, drop = FALSE], na.rm = FALSE)
    rel_diff <- (panel_data$pop_age_sum - panel_data$population) / panel_data$population
    bad <- abs(rel_diff) > 0.10
    cat(sprintf(
        "  Sum(age pops) vs total population: median rel diff = %+.3f%%, |rel diff|>10%% in %.1f%% of rows\n",
        100 * median(rel_diff, na.rm = TRUE),
        100 * mean(bad, na.rm = TRUE)
    ))
    panel_data$pop_age_sum <- NULL
}


# ==============================================================================
# 3. SUMMARY STATISTICS
# ==============================================================================

cat("\n--- Age-stratified panel summary ---\n")
cat(sprintf("  Date range: %s to %s\n",
    as.character(min(panel_data$date_month, na.rm = TRUE)),
    as.character(max(panel_data$date_month, na.rm = TRUE))
))
cat(sprintf("  Municipalities: %d\n", n_distinct(panel_data$code_municip)))
cat(sprintf("  Total observations: %s\n", format(nrow(panel_data), big.mark = ",")))
cat(sprintf("  Total columns: %d\n", ncol(panel_data)))

cat("\n  Per-group summary:\n")
for (ag in names(AGE_GROUPS)) {
    case_col <- paste0("cases_", ag)
    vals <- panel_data[[case_col]]
    zeros <- sum(vals == 0, na.rm = TRUE)
    cat(sprintf("    %s: total=%s, mean=%.2f, median=%.0f, zero-months=%.1f%%\n",
        AGE_GROUP_LABELS[ag],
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
    sprintf("brazil_tb_pm25_%s_collapsed_age_stratified_analysis_data.rds", PM25_SOURCE)
)

cat(sprintf("\nSaving: %s\n", basename(output_file)))
saveRDS(panel_data, output_file)
cat(sprintf("  Saved: %s rows x %d cols to %s\n",
    format(nrow(panel_data), big.mark = ","), ncol(panel_data), basename(output_file)
))

cat("\n==============================================================\n")
cat("AGE-STRATIFIED PANEL DATA READY\n")
cat("==============================================================\n")
