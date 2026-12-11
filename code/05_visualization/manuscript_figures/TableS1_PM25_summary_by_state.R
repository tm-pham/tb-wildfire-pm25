# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-04-22  (moved to manuscript_figures/ and extended 2026-06-01)
# Title: Table S1 — wildfire-related PM2.5 summary statistics by state
# ---------------------------------------------------------------------------- #
# Description:
# Computes per-state and national summary statistics of wildfire-related
# PM2.5 and renders the manuscript supplementary table (Table S1).
#
# Supplementary table (TABLES/manuscript/TableS1/):
#   TableS1_PM25_summary_by_state.{csv,rds,docx}
#     A single formatted table with two blocks:
#       - "Overall": national, arc-of-deforestation, rest-of-country
#       - "By state": all 27 states, sorted by 90th-percentile PM2.5
#     Columns: mean PM2.5, 90th-percentile PM2.5, mean days per year
#     exceeding 15 / 25 / 35 µg/m³, and the % of municipality-years with
#     >=1 day above each threshold.
#
# Supporting CSVs (FIGURES/PM25/) used for the results-section paragraph:
#   1. pm25_summary_state_<years>.csv
#        Per-state (27 rows): mean of annual avg_pm25 and q90_pm25,
#        mean of annual days per year exceeding 15/25/35 µg/m³ (averaged
#        across municipalities within each state-year, then across years).
#   2. pm25_summary_national_<years>.csv
#        One row per geographic stratum (national, arc-of-deforestation,
#        rest-of-country) containing mean PM2.5, q90 PM2.5, and mean
#        municipality-level days/year above each threshold.
#   3. pm25_summary_municip_exceedance_<years>.csv
#        Percentage of municipality-years with ≥1 day above each threshold,
#        overall and split by arc vs. rest-of-country.
#   4. pm25_summary_monthly_<years>.csv
#        Per calendar month (1–12), total number of high-exposure days
#        (>15/25/35 µg/m³) summed across municipality-months and its share
#        of the annual total, plus monthly mean and q90 PM2.5
#        (averaged across municipality-months). Stratified by
#        national / arc / rest.
#   5. pm25_summary_monthly_state_<years>.csv
#        Same per-calendar-month breakdown as (4) but computed separately
#        for each state; shares are relative to each state's annual total.
# ============================================================================ #

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

# ==============================================================================
# USER SETTINGS
# ==============================================================================
YEAR_START <- 2003
YEAR_END   <- 2023

# "Arc of deforestation" states — used to split national stats into
# arc vs. rest-of-country. Whole-state approximation; tighten to
# specific meso-regions if finer geographic resolution is needed.
ARC_STATES <- c("PA", "MT", "RO", "AC", "AM", "TO")

# ==============================================================================
# 1. Load data
# ==============================================================================
# GFED4.1s wildfire-related PM2.5 — the primary-exposure product used in
# the main analyses (matches the GFED4.1s attribution stated in the caption).
pm25_yearly  <- readRDS(file.path(
    DATA_PROCESSED, "GFED_pm25", "pm25_gfed_state_yearly.rds"
))
pm25_municip <- readRDS(file.path(
    DATA_PROCESSED, "GFED_pm25", "pm25_gfed_municip_monthly.rds"
))

# ==============================================================================
# 2. Filter to year range
# ==============================================================================
if (!is.null(YEAR_START)) {
    pm25_yearly  <- pm25_yearly  %>% filter(year >= YEAR_START)
    pm25_municip <- pm25_municip %>% filter(year >= YEAR_START)
}
if (!is.null(YEAR_END)) {
    pm25_yearly  <- pm25_yearly  %>% filter(year <= YEAR_END)
    pm25_municip <- pm25_municip %>% filter(year <= YEAR_END)
}
year_range  <- paste(range(pm25_yearly$year), collapse = "-")
file_suffix <- paste0(min(pm25_yearly$year), "_", max(pm25_yearly$year))

# ==============================================================================
# 3. Municipality × year exceedance days (sum months → year)
# ==============================================================================
municip_year <- pm25_municip %>%
    group_by(abbrev_state, code_municip7, year) %>%
    summarise(
        days_above_15 = sum(days_above_15, na.rm = TRUE),
        days_above_25 = sum(days_above_25, na.rm = TRUE),
        days_above_35 = sum(days_above_35, na.rm = TRUE),
        .groups = "drop"
    )

# ==============================================================================
# 4. Per-state summary
# ==============================================================================
# PM2.5 concentration summary: mean of annual avg and annual q90
state_pm25 <- pm25_yearly %>%
    group_by(abbrev_state) %>%
    summarise(
        mean_pm25 = mean(avg_pm25, na.rm = TRUE),
        q90_pm25  = mean(q90_pm25, na.rm = TRUE),
        n_years   = n(),
        .groups   = "drop"
    )

# Days exceeding thresholds: mean across municipalities within each state-year,
# then mean across years (matches the logic used in 13_PM25_exceedance_state_map.R)
state_exceed <- municip_year %>%
    group_by(abbrev_state, year) %>%
    summarise(
        days_above_15 = mean(days_above_15, na.rm = TRUE),
        days_above_25 = mean(days_above_25, na.rm = TRUE),
        days_above_35 = mean(days_above_35, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    group_by(abbrev_state) %>%
    summarise(
        avg_days_above_15 = mean(days_above_15, na.rm = TRUE),
        avg_days_above_25 = mean(days_above_25, na.rm = TRUE),
        avg_days_above_35 = mean(days_above_35, na.rm = TRUE),
        .groups = "drop"
    )

state_summary <- state_pm25 %>%
    left_join(state_exceed, by = "abbrev_state") %>%
    arrange(desc(q90_pm25))

# ==============================================================================
# 5. National / arc / rest summary
# ==============================================================================
# Helper that computes mean PM2.5 and mean exceedance days over a set of
# municipalities (defined by the states included).
summarise_region <- function(stratum_name, states_included) {
    yearly_sub  <- pm25_yearly  %>% filter(abbrev_state %in% states_included)
    municip_sub <- municip_year %>% filter(abbrev_state %in% states_included)

    tibble::tibble(
        stratum           = stratum_name,
        states            = paste(states_included, collapse = ", "),
        n_states          = length(states_included),
        mean_pm25         = mean(yearly_sub$avg_pm25, na.rm = TRUE),
        q90_pm25          = mean(yearly_sub$q90_pm25, na.rm = TRUE),
        avg_days_above_15 = mean(municip_sub$days_above_15, na.rm = TRUE),
        avg_days_above_25 = mean(municip_sub$days_above_25, na.rm = TRUE),
        avg_days_above_35 = mean(municip_sub$days_above_35, na.rm = TRUE)
    )
}

all_states  <- sort(unique(pm25_yearly$abbrev_state))
rest_states <- setdiff(all_states, ARC_STATES)

national_summary <- dplyr::bind_rows(
    summarise_region("national", all_states),
    summarise_region("arc_of_deforestation", ARC_STATES),
    summarise_region("rest_of_country", rest_states)
)

# ==============================================================================
# 6. % of municipality-years with ≥1 day above each threshold
# ==============================================================================
exceedance_region <- function(stratum_name, states_included) {
    sub <- municip_year %>% filter(abbrev_state %in% states_included)
    n_total <- nrow(sub)

    tibble::tibble(
        stratum                       = stratum_name,
        n_municip_years               = n_total,
        pct_municip_years_any_above_15 = 100 *
            mean(sub$days_above_15 > 0, na.rm = TRUE),
        pct_municip_years_any_above_25 = 100 *
            mean(sub$days_above_25 > 0, na.rm = TRUE),
        pct_municip_years_any_above_35 = 100 *
            mean(sub$days_above_35 > 0, na.rm = TRUE)
    )
}

exceedance_summary <- dplyr::bind_rows(
    exceedance_region("national", all_states),
    exceedance_region("arc_of_deforestation", ARC_STATES),
    exceedance_region("rest_of_country", rest_states)
)

# ==============================================================================
# 7. Monthly (calendar-month) breakdown of high-exposure days and PM2.5
# ==============================================================================
# For each calendar month (1–12), within a stratum:
#   - total high-exposure days across all municipality-months in that month
#   - share (%) of the annual total falling in that month
#   - mean of municipality-month avg_pm25 and q90_pm25
monthly_region <- function(stratum_name, states_included) {
    pm25_municip %>%
        ungroup() %>%
        filter(abbrev_state %in% states_included) %>%
        mutate(month = as.integer(format(date_month, "%m"))) %>%
        group_by(month) %>%
        summarise(
            n_municip_months = n(),
            days_above_15    = sum(days_above_15, na.rm = TRUE),
            days_above_25    = sum(days_above_25, na.rm = TRUE),
            days_above_35    = sum(days_above_35, na.rm = TRUE),
            mean_pm25        = mean(avg_pm25, na.rm = TRUE),
            q90_pm25         = mean(q90_pm25, na.rm = TRUE),
            .groups = "drop"
        ) %>%
        mutate(
            stratum = stratum_name,
            share_days_above_15 = 100 * days_above_15 / sum(days_above_15),
            share_days_above_25 = 100 * days_above_25 / sum(days_above_25),
            share_days_above_35 = 100 * days_above_35 / sum(days_above_35)
        ) %>%
        select(
            stratum, month, n_municip_months,
            days_above_15, share_days_above_15,
            days_above_25, share_days_above_25,
            days_above_35, share_days_above_35,
            mean_pm25, q90_pm25
        )
}

monthly_summary <- dplyr::bind_rows(
    monthly_region("national", all_states),
    monthly_region("arc_of_deforestation", ARC_STATES),
    monthly_region("rest_of_country", rest_states)
)

# Per-state monthly breakdown: shares are relative to each state's annual total
monthly_state_summary <- pm25_municip %>%
    ungroup() %>%
    mutate(month = as.integer(format(date_month, "%m"))) %>%
    group_by(abbrev_state, month) %>%
    summarise(
        n_municip_months = n(),
        days_above_15    = sum(days_above_15, na.rm = TRUE),
        days_above_25    = sum(days_above_25, na.rm = TRUE),
        days_above_35    = sum(days_above_35, na.rm = TRUE),
        mean_pm25        = mean(avg_pm25, na.rm = TRUE),
        q90_pm25         = mean(q90_pm25, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    group_by(abbrev_state) %>%
    mutate(
        share_days_above_15 = 100 * days_above_15 / sum(days_above_15),
        share_days_above_25 = 100 * days_above_25 / sum(days_above_25),
        share_days_above_35 = 100 * days_above_35 / sum(days_above_35)
    ) %>%
    ungroup() %>%
    select(
        abbrev_state, month, n_municip_months,
        days_above_15, share_days_above_15,
        days_above_25, share_days_above_25,
        days_above_35, share_days_above_35,
        mean_pm25, q90_pm25
    ) %>%
    arrange(abbrev_state, month)

# ==============================================================================
# 8. Save supporting CSVs (results-section inputs)
# ==============================================================================
output_dir <- file.path(FIGURES, "PM25")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

write.csv(
    state_summary,
    file = file.path(
        output_dir, paste0("pm25_summary_state_", file_suffix, ".csv")
    ),
    row.names = FALSE
)

write.csv(
    national_summary,
    file = file.path(
        output_dir, paste0("pm25_summary_national_", file_suffix, ".csv")
    ),
    row.names = FALSE
)

write.csv(
    exceedance_summary,
    file = file.path(
        output_dir,
        paste0("pm25_summary_municip_exceedance_", file_suffix, ".csv")
    ),
    row.names = FALSE
)

write.csv(
    monthly_summary,
    file = file.path(
        output_dir, paste0("pm25_summary_monthly_", file_suffix, ".csv")
    ),
    row.names = FALSE
)

write.csv(
    monthly_state_summary,
    file = file.path(
        output_dir, paste0("pm25_summary_monthly_state_", file_suffix, ".csv")
    ),
    row.names = FALSE
)

# ==============================================================================
# 9. Build the manuscript supplementary table (Table S1)
# ==============================================================================
# Single formatted table: an "Overall" block (national / arc / rest) on top,
# then a "By state" block (27 states, sorted by 90th-percentile PM2.5).
# Layout mirrors Table1_descriptive_by_biome.R: section-header rows have empty
# stat columns and are bolded in the DOCX.

# Full state names for readable row labels.
state_names <- c(
    AC = "Acre", AL = "Alagoas", AP = "Amapá", AM = "Amazonas",
    BA = "Bahia", CE = "Ceará", DF = "Distrito Federal",
    ES = "Espírito Santo", GO = "Goiás", MA = "Maranhão",
    MT = "Mato Grosso", MS = "Mato Grosso do Sul", MG = "Minas Gerais",
    PA = "Pará", PB = "Paraíba", PR = "Paraná", PE = "Pernambuco",
    PI = "Piauí", RJ = "Rio de Janeiro", RN = "Rio Grande do Norte",
    RS = "Rio Grande do Sul", RO = "Rondônia", RR = "Roraima",
    SC = "Santa Catarina", SP = "São Paulo", SE = "Sergipe",
    TO = "Tocantins"
)

fmt1 <- function(x) formatC(x, format = "f", digits = 1)

stat_cols <- c("mean_pm25", "q90_pm25", "days_yr_15", "days_yr_25", "days_yr_35",
               "pct_15", "pct_25", "pct_35")

# Format a summary block into the shared character-column layout. `df` must
# carry mean_pm25, q90_pm25, avg_days_above_*, and pct_above_* columns.
fmt_block <- function(df, region_labels) {
    tibble::tibble(
        region     = region_labels,
        mean_pm25  = fmt1(df$mean_pm25),
        q90_pm25   = fmt1(df$q90_pm25),
        days_yr_15 = fmt1(df$avg_days_above_15),
        days_yr_25 = fmt1(df$avg_days_above_25),
        days_yr_35 = fmt1(df$avg_days_above_35),
        pct_15     = fmt1(df$pct_above_15),
        pct_25     = fmt1(df$pct_above_25),
        pct_35     = fmt1(df$pct_above_35)
    )
}

# Section-header row: label in column 1, empty stat columns.
header_row <- function(label) {
    tibble::tibble(region = label,
        !!!setNames(rep(list(""), length(stat_cols)), stat_cols))
}

# Per-state share of municipality-years with >=1 day above each threshold
# (the per-state analogue of `exceedance_summary`).
state_exceed_pct <- municip_year %>%
    group_by(abbrev_state) %>%
    summarise(
        pct_above_15 = 100 * mean(days_above_15 > 0, na.rm = TRUE),
        pct_above_25 = 100 * mean(days_above_25 > 0, na.rm = TRUE),
        pct_above_35 = 100 * mean(days_above_35 > 0, na.rm = TRUE),
        .groups = "drop"
    )

# Overall block: national_summary + national/arc/rest exceedance percentages.
overall_data <- national_summary %>%
    left_join(
        exceedance_summary %>%
            transmute(stratum,
                      pct_above_15 = pct_municip_years_any_above_15,
                      pct_above_25 = pct_municip_years_any_above_25,
                      pct_above_35 = pct_municip_years_any_above_35),
        by = "stratum"
    )

# State block: state_summary + per-state exceedance percentages.
state_data <- state_summary %>%
    left_join(state_exceed_pct, by = "abbrev_state")

overall_block <- fmt_block(
    overall_data,
    dplyr::recode(overall_data$stratum,
        national             = "National",
        arc_of_deforestation = "Arc of deforestation",
        rest_of_country      = "Rest of country")
)

state_block <- fmt_block(
    state_data,
    paste0(state_names[state_data$abbrev_state],
           " (", state_data$abbrev_state, ")")
)

tableS1 <- dplyr::bind_rows(
    header_row("Overall"),
    overall_block,
    header_row("By state"),
    state_block
)

# ==============================================================================
# 10. Write Table S1 (CSV + RDS + DOCX)
# ==============================================================================
out_dir <- file.path(TABLES, "manuscript", "TableS1")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

out_csv <- file.path(out_dir, "TableS1_PM25_summary_by_state.csv")
write.csv(tableS1, out_csv, row.names = FALSE, fileEncoding = "UTF-8")

out_rds <- file.path(out_dir, "TableS1_PM25_summary_by_state.rds")
saveRDS(tableS1, out_rds)

# ---- DOCX (flextable + officer) ----
# Section headers are the rows whose stat columns are all empty strings.
header_rows <- which(rowSums(tableS1[, stat_cols] == "") == length(stat_cols))

ft <- flextable::flextable(tableS1) |>
    flextable::set_header_labels(
        region     = "Region",
        mean_pm25  = "Mean PM2.5 (µg/m³)",
        q90_pm25   = "90th pctile PM2.5 (µg/m³)",
        days_yr_15 = "Days/yr > 15 µg/m³",
        days_yr_25 = "Days/yr > 25 µg/m³",
        days_yr_35 = "Days/yr > 35 µg/m³",
        pct_15     = "% muni-years > 15 µg/m³",
        pct_25     = "% muni-years > 25 µg/m³",
        pct_35     = "% muni-years > 35 µg/m³") |>
    flextable::bold(i = header_rows, j = 1, part = "body") |>
    flextable::bold(part = "header") |>
    flextable::align(j = 1, align = "left",   part = "all") |>
    flextable::align(j = -1, align = "right", part = "all") |>
    flextable::align(i = header_rows, j = -1, align = "left", part = "body") |>
    flextable::padding(padding.top = 1, padding.bottom = 1, part = "all") |>
    flextable::fontsize(size = 8, part = "all") |>
    flextable::font(fontname = "Times New Roman", part = "all") |>
    flextable::border_remove() |>
    flextable::hline_top(border = officer::fp_border(width = 1.2),
                         part = "header") |>
    flextable::hline_bottom(border = officer::fp_border(width = 1.2),
                            part = "header") |>
    flextable::hline_bottom(border = officer::fp_border(width = 1.2),
                            part = "body") |>
    flextable::autofit() |>
    # Stretch/shrink the autofit widths to exactly fill the landscape page so
    # all 9 columns and 32 rows sit on a single page.
    flextable::set_table_properties(layout = "autofit", width = 1)

out_docx <- file.path(out_dir, "TableS1_PM25_summary_by_state.docx")

# Full study window (monthly data span). Stated explicitly in manuscript
# titles/captions rather than the bare year span.
date_range_full <- "Jan 1, 2003 – Dec 31, 2023"

title <- paste0("Table S1. Wildfire-attributable PM2.5 summary statistics ",
                "by state, Brazil, ", date_range_full, ".")
caption <- paste0(
    "Summary statistics cover the study period ", date_range_full, ". ")
caption <- paste0(caption, paste(
    "Mean PM2.5 and 90th-percentile PM2.5 are computed per state as the mean",
    "across years of the annual state-level average and 90th-percentile",
    "wildfire-related PM2.5. Days per year exceeding each threshold are",
    "computed as the mean across municipalities within each state-year, then",
    "averaged across years. The 'Overall' block aggregates the same",
    "municipality-level quantities across all states (National), across the",
    "arc-of-deforestation states (Para, Mato Grosso, Rondonia, Acre,",
    "Amazonas, Tocantins), and across the remaining states",
    "(Rest of country). The last three",
    "columns give the percentage of municipality-years with at least one day",
    "above each threshold. States in the 'By state' block are sorted by",
    "90th-percentile PM2.5. Wildfire-attributable PM2.5 is from Hu et al. 2025",
    "(GFED4.1s)."))
title_fp   <- officer::fp_text(font.family = "Times New Roman",
                               font.size = 11, bold = TRUE)
caption_fp <- officer::fp_text(font.family = "Times New Roman",
                               font.size = 10)
title_par   <- officer::fpar(officer::ftext(title,   prop = title_fp))
caption_par <- officer::fpar(officer::ftext(caption, prop = caption_fp))

# Landscape: 9 columns is too wide for portrait.
landscape_section <- officer::prop_section(
    page_size    = officer::page_size(orient = "landscape"),
    page_margins = officer::page_mar(top = 0.4, bottom = 0.4,
                                     left = 0.4, right = 0.4,
                                     header = 0.1, footer = 0.1, gutter = 0))

doc <- officer::read_docx() |>
    officer::body_add_fpar(title_par) |>
    officer::body_add_fpar(caption_par) |>
    flextable::body_add_flextable(value = ft) |>
    officer::body_set_default_section(landscape_section)
print(doc, target = out_docx)

# ==============================================================================
# 11. Console report
# ==============================================================================
cat("\n✓ Table S1 (", year_range, ") written to:\n",
    "  ", out_csv,  "\n",
    "  ", out_rds,  "\n",
    "  ", out_docx, "\n", sep = "")
cat("\n✓ Supporting PM2.5 summary CSVs saved to:", output_dir, "\n")
cat("  - pm25_summary_state_", file_suffix, ".csv\n", sep = "")
cat("  - pm25_summary_national_", file_suffix, ".csv\n", sep = "")
cat("  - pm25_summary_municip_exceedance_", file_suffix, ".csv\n", sep = "")
cat("  - pm25_summary_monthly_", file_suffix, ".csv\n", sep = "")
cat("  - pm25_summary_monthly_state_", file_suffix, ".csv\n", sep = "")
print(tableS1, n = Inf, width = Inf)
