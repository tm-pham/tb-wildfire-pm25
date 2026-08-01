# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham, mui.k.pham@gmail.com
# Created: 2026-05-05
# Title: Table 1 — descriptive statistics by biome
# ---------------------------------------------------------------------------- #
# Coverage:
#   - Number of municipalities, n
#   - Total population, 2023 (and median per muni, IQR)
#   - Urban land share, % (median, IQR) — 2023
#   - Area, km² (median, IQR) — from geobr 2020 simplified geometry
#
# TB notifications (computed from the FULL SINAN notifications, not the
# analysis cohort; National includes unknown-municipality records, which
# cannot be assigned to a biome, so the biome columns sum to less than
# National):
#   - Total notified TB cases, full study period, n
#     · New (Caso Novo) and recurrent (relapse + re-entry after default),
#       n (% of total) — from SINAN TRATAMENTO
#   - Municipalities with ≥ 1 notified case, n (% of all 5,570 munis)
#   - TB cases in exposed muni-months: notifications occurring in a
#     municipality-month whose preceding 1-24 months contained >= 1
#     wildfire-PM2.5 day above 15 / 25 / 35 µg/m³, n (% of total) — the same
#     lagged-exposure window used to define "exposed" observations in the AF
#     G-computation; exposure window from the panel, monthly case counts from
#     full SINAN
#   - Mean annual notification rate per 100,000 (per-muni mean across years
#     → median + IQR across munis)
#   - GeneXpert coverage: % of muni-months with prop_geneXpert > 0
#     (median, IQR across munis) — from the panel
#
# Adjustment covariates (all 2003-2023):
#   - Monthly mean temperature, °C (median, IQR over muni-months)
#   - Monthly total precipitation, mm (median, IQR over muni-months)
#   - Monthly mean NO2, µg/m³ (median, IQR over muni-months)
#   - Annual agricultural land cover, % (per-muni mean over years
#     → median + IQR across munis)
#
# Columns: National | Amazônia | Cerrado | Caatinga | Mata Atlântica | Pampa
#          | Pantanal
# ============================================================================ #

# Use the GFED4.1s wildfire-related panel — the primary-exposure dataset
# for the main analyses. This sets REGRESSION_DATA to
# brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds in config.R.
Sys.setenv(PM25_SOURCE = "GFED_fire")

source(here::here("code", "config", "init.R"))

suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(sf)
    library(arrow)
})

# ==============================================================================
# 0. CONFIG
# ==============================================================================

ANALYSIS_YEARS  <- 2003:2023
POP_REF_YEAR    <- 2023
# Full study-period label — shown wherever the period is stated (title,
# caption, row labels). Month-start convention (DT_DIAG aggregated to the
# first of the month), matching the panel's monthly support.
STUDY_PERIOD    <- "Jan 1, 2003 - Dec 1, 2023"
BIOME_ORDER     <- c("Amazônia", "Cerrado", "Caatinga",
                     "Mata Atlântica", "Pampa", "Pantanal")

LULC_PARQUET <- file.path(DATA_RAW, "Brazil_land_use",
                          "Municipal_Time_Series_of_LULC_in_Proportion_Complete.parquet")
BIOME_LOOKUP <- file.path(DATA_PROCESSED, "biomes",
                          "municipality_biome_lookup.rds")
POP_DATA     <- file.path(DATA_PROCESSED, "population_data",
                          POPULATION_MUNICIP_DATA)

# ==============================================================================
# 1. LOAD INPUTS
# ==============================================================================

panel <- readRDS(file.path(DATA_PROCESSED, "panel_regression_data",
                           REGRESSION_DATA)) %>%
    dplyr::filter(year %in% ANALYSIS_YEARS)

biome_lookup <- readRDS(BIOME_LOOKUP) %>%
    dplyr::mutate(code_municip = as.numeric(code_municip))

panel <- panel %>%
    dplyr::mutate(code_municip = as.numeric(code_municip)) %>%
    dplyr::left_join(biome_lookup, by = "code_municip")

if (any(is.na(panel$biome)))
    warning(sum(is.na(panel$biome)),
            " panel rows missing biome — dropping from biome-specific stats")

# Standalone municipal population (covers munis even if dropped from the
# 2023 slice of the analysis panel).
pop_muni <- readRDS(POP_DATA) %>%
    dplyr::mutate(code_municip = as.numeric(code_municip))

# Municipality polygons → area (km²). Equal-area-ish: SIRGAS 2000 / Brazil
# Polyconic (EPSG:5880).
muni_sf <- readRDS(file.path(DATA_PROCESSED, "georeference",
                             "geobr_cache", "municipality_2020_simplified.rds"))
muni_area <- muni_sf %>%
    dplyr::mutate(area_km2 = as.numeric(sf::st_area(
        sf::st_transform(geom, 5880))) / 1e6) %>%
    sf::st_drop_geometry() %>%
    dplyr::transmute(code_municip = as.numeric(substr(as.character(code_muni),
                                                      1, 6)),
                     area_km2)

# Full SINAN TB notifications, classified by entry type, aggregated by
# DT_DIAG (date of diagnosis) and ID_MUNIC_2 (municipality of residence),
# without restricting to the analysis cohort, so the TB-burden rows describe
# the full notified burden rather than the modelled subset.
#
# NOTE: the panel itself keys on coalesce_municip(ID_MUNIC_2, ID_MUNICIP)
# because Sao Paulo stops populating ID_MUNIC_2 in 2013 (see
# code/functions/coalesce_municip.R). Using ID_MUNIC_2 alone here sends those
# records to the unknown-municipality bucket, so they appear in the National
# column but in no biome column.
#
# SINAN TRATAMENTO (tipo de entrada): 1 = Caso Novo (new); 2 =
# Recidiva (relapse) + 3 = Reingresso após abandono (re-entry after default)
# → recurrent; all other codes (transfer, post-mortem, unknown) stay in the
# total but are neither. Records with a missing municipality code are dropped;
# records with an unknown/invalid code (e.g. 0 or a state-only code) are kept
# and surface only in the National column (no biome can be assigned).
tb_raw <- readRDS(TB_DATA) %>%
    dplyr::transmute(
        code_municip = as.numeric(as.character(ID_MUNIC_2)),
        year         = as.integer(format(as.Date(DT_DIAG, format = "%Y-%m-%d"),
                                          "%Y")),
        # Month-start date for the muni-month exposure join below.
        date_month   = as.Date(format(as.Date(DT_DIAG, format = "%Y-%m-%d"),
                                       "%Y-%m-01")),
        case_type    = dplyr::case_when(
            as.character(TRATAMENTO) == "1"        ~ "new",
            as.character(TRATAMENTO) %in% c("2", "3") ~ "recurrent",
            TRUE                                   ~ "other")) %>%
    dplyr::filter(!is.na(code_municip), year %in% ANALYSIS_YEARS)

# Annual LULC: Farming = pasture + agriculture (Mapbiomas Coll. 10, see
# README). Per-muni mean across 2003-2023, then summarised across munis.
lulc_year <- arrow::read_parquet(LULC_PARQUET) %>%
    dplyr::filter(ano_obito %in% ANALYSIS_YEARS) %>%
    dplyr::transmute(code_municip = as.numeric(substr(as.character(geocode),
                                                      1, 6)),
                     year = ano_obito,
                     farming_pct = Farming_lag_0)

# ==============================================================================
# 2. PER-MUNI SUMMARIES
# ==============================================================================

# Set of munis included in the analysis (any year). Used as the denominator
# for "Number of municipalities" and as the join key for 2023 population —
# the panel's 2023 slice drops ~1,800 munis with missing covariates that
# year, but they are still in the analysis cohort.
muni_set <- panel %>%
    dplyr::distinct(code_municip, biome)

# 2023 population: pulled from the standalone population dataset so we don't
# inherit the panel's 2023 dropouts.
muni_pop_2023 <- pop_muni %>%
    dplyr::filter(year == POP_REF_YEAR) %>%
    dplyr::group_by(code_municip) %>%
    dplyr::summarise(pop_2023 = dplyr::first(population),
                     .groups  = "drop") %>%
    dplyr::semi_join(muni_set, by = "code_municip") %>%
    dplyr::left_join(muni_set, by = "code_municip")

# Urban land share: take the latest available year of urban_area_prop per
# muni so we don't lose the ~1,800 munis with no 2023 panel row.
muni_urban <- panel %>%
    dplyr::filter(!is.na(urban_area_prop)) %>%
    dplyr::group_by(code_municip, biome) %>%
    dplyr::arrange(dplyr::desc(year)) %>%
    dplyr::summarise(urban_share_pct = dplyr::first(urban_area_prop),
                     .groups = "drop")

# Per-municipality TB counts (total / new / recurrent) from the full SINAN
# notifications. Invalid-code "munis" get biome = NA via the lookup join, so
# they contribute only to the National column.
muni_tb_full <- tb_raw %>%
    dplyr::count(code_municip, case_type) %>%
    tidyr::pivot_wider(names_from = case_type, values_from = n,
                       values_fill = 0)
for (cc in c("new", "recurrent", "other"))
    if (!cc %in% names(muni_tb_full)) muni_tb_full[[cc]] <- 0L
muni_tb_full <- muni_tb_full %>%
    dplyr::mutate(total_cases_period = new + recurrent + other) %>%
    dplyr::left_join(biome_lookup, by = "code_municip")

# "Exposed muni-month" flag per municipality-month: TRUE if the preceding
# 1-24 months contained >= 1 wildfire-PM2.5 day above the threshold. This is
# the same lagged-exposure window the AF G-computation uses to define an
# "exposed" observation (a row whose distributed-lag exceedance profile is
# nonzero). Built positionally from days_above_* — equivalent to the panel's
# pm25_exceed{T}_dist_lag{1..24}mo columns, which are themselves constructed
# positionally via dplyr::lag(). The window uses whatever history is available
# in a municipality's first <24 months (matching the na.rm sum the AF uses).
# Munis without panel/PM2.5 coverage have no flagged rows -> not exposed.
MAXLAG <- 24L
panel_expo <- panel %>%
    dplyr::select(code_municip, date_month,
                  days_above_15, days_above_25, days_above_35) %>%
    dplyr::arrange(code_municip, date_month) %>%
    dplyr::group_by(code_municip) %>%
    dplyr::mutate(dplyr::across(
        c(days_above_15, days_above_25, days_above_35),
        ~ {
            prev <- dplyr::lag(dplyr::coalesce(.x, 0), n = 1L, default = 0)
            cum  <- cumsum(prev)
            # sum over the preceding 1-24 months (cum_t - cum_{t-24}); for the
            # first 24 months cum_{t-24} = 0, so it sums all available history.
            (cum - dplyr::lag(cum, n = MAXLAG, default = 0)) > 0
        },
        .names = "exposed_{.col}")) %>%
    dplyr::ungroup() %>%
    dplyr::transmute(code_municip,
                     # Normalise to a month-start Date so the key matches the
                     # SINAN side (built as %Y-%m-01) regardless of the panel's
                     # native date_month class (Date / POSIXct).
                     date_month = as.Date(format(date_month, "%Y-%m-01")),
                     exposed_above_15 = exposed_days_above_15,
                     exposed_above_25 = exposed_days_above_25,
                     exposed_above_35 = exposed_days_above_35)

# Monthly TB case counts (full SINAN), then attribute each muni-month's cases
# to the exposed/unexposed bucket per threshold. Cases in muni-months absent
# from the panel (no PM2.5 coverage) or with an unknown municipality code get
# no flag -> counted as not exposed (denominator only).
tb_month <- tb_raw %>%
    dplyr::count(code_municip, date_month, name = "month_cases")

muni_expmonth_cases <- tb_month %>%
    dplyr::left_join(panel_expo, by = c("code_municip", "date_month")) %>%
    dplyr::mutate(dplyr::across(
        c(exposed_above_15, exposed_above_25, exposed_above_35),
        ~ dplyr::coalesce(.x, FALSE))) %>%
    dplyr::group_by(code_municip) %>%
    dplyr::summarise(
        cases_expmonth_15 = sum(month_cases[exposed_above_15]),
        cases_expmonth_25 = sum(month_cases[exposed_above_25]),
        cases_expmonth_35 = sum(month_cases[exposed_above_35]),
        .groups = "drop")

# TB-burden frame + exposed-muni-month case counts. total_cases_period is the
# per-stratum denominator for the new/recurrent split and the exposed-case
# counts.
muni_tb_aug <- muni_tb_full %>%
    dplyr::left_join(muni_expmonth_cases, by = "code_municip") %>%
    dplyr::mutate(dplyr::across(
        c(cases_expmonth_15, cases_expmonth_25, cases_expmonth_35),
        ~ dplyr::coalesce(.x, 0)))

# Geographic spread: every geocoded Brazilian municipality, flagged for
# whether it notified ≥ 1 case. Denominator = all municipalities in a biome
# (National = all 5,570), independent of the analytic cohort.
muni_universe <- biome_lookup %>%
    dplyr::left_join(dplyr::select(muni_tb_full, code_municip,
                                   total_cases_period),
                     by = "code_municip") %>%
    dplyr::mutate(total_cases_period = dplyr::coalesce(total_cases_period, 0),
                  has_case = total_cases_period > 0)

# Population per municipality-year (deduped) for the notification rate.
muni_pop_year <- pop_muni %>%
    dplyr::group_by(code_municip, year) %>%
    dplyr::summarise(population = dplyr::first(population), .groups = "drop")

# Mean annual notification rate per muni (full SINAN). Geocoded municipalities
# only; the muni × year grid is completed with zero-case years and joined to
# the standalone population series, then averaged across years per muni.
muni_rate <- tb_raw %>%
    dplyr::filter(code_municip %in% biome_lookup$code_municip) %>%
    dplyr::count(code_municip, year, name = "annual_cases") %>%
    tidyr::complete(code_municip = biome_lookup$code_municip,
                    year = ANALYSIS_YEARS,
                    fill = list(annual_cases = 0)) %>%
    dplyr::left_join(muni_pop_year, by = c("code_municip", "year")) %>%
    dplyr::mutate(annual_rate_per_100k =
                      ifelse(!is.na(population) & population > 0,
                             annual_cases / population * 1e5, NA_real_)) %>%
    dplyr::group_by(code_municip) %>%
    dplyr::summarise(mean_annual_rate = mean(annual_rate_per_100k,
                                             na.rm = TRUE),
                     .groups = "drop") %>%
    dplyr::left_join(biome_lookup, by = "code_municip")

# GeneXpert: % of muni-months with prop_geneXpert > 0.
muni_gx <- panel %>%
    dplyr::group_by(code_municip, biome) %>%
    dplyr::summarise(gx_coverage_pct = mean(!is.na(prop_geneXpert) &
                                             prop_geneXpert > 0,
                                            na.rm = TRUE) * 100,
                     .groups = "drop")

# Per-muni mean farming share across years.
muni_farming <- lulc_year %>%
    dplyr::group_by(code_municip) %>%
    dplyr::summarise(farming_pct_mean = mean(farming_pct, na.rm = TRUE),
                     .groups = "drop") %>%
    dplyr::left_join(biome_lookup, by = "code_municip")

# ==============================================================================
# 3. SUMMARISER (median + IQR string)
# ==============================================================================

fmt_num <- function(x, digits = 0) {
    formatC(x, format = "f", big.mark = ",", digits = digits)
}

med_iqr <- function(x, digits = 1) {
    x <- x[is.finite(x)]
    if (!length(x)) return(NA_character_)
    q <- stats::quantile(x, c(0.25, 0.5, 0.75), na.rm = TRUE,
                         names = FALSE, type = 7)
    sprintf("%s (%s-%s)",
            fmt_num(q[2], digits),
            fmt_num(q[1], digits),
            fmt_num(q[3], digits))
}

count_int <- function(x) fmt_num(sum(x, na.rm = TRUE), 0)

# "n (%)" where n = sum(num) and the percentage is n / sum(denom).
n_pct <- function(num, denom, digits = 1) {
    n   <- sum(num,   na.rm = TRUE)
    tot <- sum(denom, na.rm = TRUE)
    pct <- if (tot > 0) n / tot * 100 else NA_real_
    sprintf("%s (%s)", fmt_num(n, 0), fmt_num(pct, digits))
}

# Strata levels: National + biomes (filter to lookup-valid set per stratum).
strata <- c("National", BIOME_ORDER)

filter_stratum <- function(df, biome_col, stratum) {
    if (stratum == "National") df
    else df[df[[biome_col]] == stratum, , drop = FALSE]
}

build_row <- function(label, value_fn) {
    tibble::tibble(metric = label,
                   !!!setNames(lapply(strata, value_fn), strata))
}

# ==============================================================================
# 4. BUILD ROWS
# ==============================================================================

rows <- list()

# ---- Block 1: Coverage ----
rows[["b1_header"]] <- tibble::tibble(metric = "Coverage",
    !!!setNames(rep(list(""), length(strata)), strata))

rows[["n_muni"]] <- build_row(
    "Number of municipalities, n",
    function(s) {
        d <- filter_stratum(muni_set, "biome", s)
        fmt_num(dplyr::n_distinct(d$code_municip), 0)
    })

rows[["pop_total_2023"]] <- build_row(
    "Total population, 2023, n",
    function(s) {
        d <- filter_stratum(muni_pop_2023, "biome", s)
        fmt_num(sum(d$pop_2023, na.rm = TRUE), 0)
    })

rows[["pop_med_iqr"]] <- build_row(
    "  Population per municipality, 2023, median (IQR)",
    function(s) {
        d <- filter_stratum(muni_pop_2023, "biome", s)
        med_iqr(d$pop_2023, digits = 0)
    })

# Urban land share: area-weighted aggregate over munis (sum of muni urban
# area / sum of muni area). Uses each muni's most recent non-missing
# urban_area_prop (see muni_urban above) and the muni's polygon area.
muni_urban_area <- muni_urban %>%
    dplyr::left_join(muni_area, by = "code_municip")

rows[["urban_share"]] <- build_row(
    "Urban land share, %",
    function(s) {
        d <- filter_stratum(muni_urban_area, "biome", s)
        share <- sum(d$urban_share_pct * d$area_km2, na.rm = TRUE) /
                 sum(d$area_km2, na.rm = TRUE)
        fmt_num(share, 2)
    })

# Area: join muni_area to biome_lookup (limited to munis in the analysis).
muni_area_b <- muni_area %>%
    dplyr::semi_join(muni_set, by = "code_municip") %>%
    dplyr::left_join(biome_lookup, by = "code_municip")

rows[["area_km2"]] <- build_row(
    "Total area, km²",
    function(s) {
        d <- filter_stratum(muni_area_b, "biome", s)
        fmt_num(sum(d$area_km2, na.rm = TRUE), 0)
    })

# ---- Block 2: TB notifications ----
rows[["b2_header"]] <- tibble::tibble(metric = "TB notifications",
    !!!setNames(rep(list(""), length(strata)), strata))

rows[["tb_total"]] <- build_row(
    "Total notified TB cases, n",
    function(s) {
        d <- filter_stratum(muni_tb_full, "biome", s)
        fmt_num(sum(d$total_cases_period, na.rm = TRUE), 0)
    })

rows[["tb_new"]] <- build_row(
    "  New (Caso Novo), n (% of total)",
    function(s) {
        d <- filter_stratum(muni_tb_aug, "biome", s)
        n_pct(d$new, d$total_cases_period)
    })

rows[["tb_recurrent"]] <- build_row(
    "  Recurrent (relapse or re-entry after default), n (% of total)",
    function(s) {
        d <- filter_stratum(muni_tb_aug, "biome", s)
        n_pct(d$recurrent, d$total_cases_period)
    })

rows[["tb_muni_with_cases"]] <- build_row(
    "Municipalities with ≥ 1 notified case, n (% of all municipalities)",
    function(s) {
        d <- filter_stratum(muni_universe, "biome", s)
        n_with  <- sum(d$has_case, na.rm = TRUE)
        n_total <- nrow(d)
        pct     <- ifelse(n_total > 0, n_with / n_total * 100, NA_real_)
        sprintf("%s (%s)", fmt_num(n_with, 0), fmt_num(pct, 1))
    })

# TB cases occurring in exposed muni-months: notifications in a
# municipality-month whose preceding 1-24 months contained >= 1 wildfire-PM2.5
# day above each standard threshold (n and % of total cases).
expo_thresholds <- list(c(col = "cases_expmonth_15", value = "15"),
                        c(col = "cases_expmonth_25", value = "25"),
                        c(col = "cases_expmonth_35", value = "35"))
for (et in expo_thresholds) {
    case_col <- et[["col"]]
    rows[[paste0("tb_exposed_", et[["value"]])]] <- build_row(
        paste0("TB cases in exposed muni-months (wildfire PM2.5 > ",
               et[["value"]], " µg/m³ in preceding 1-24 months), n (% of total)"),
        local({
            cc <- case_col
            function(s) {
                d <- filter_stratum(muni_tb_aug, "biome", s)
                n_pct(d[[cc]], d$total_cases_period)
            }
        }))
}

rows[["tb_rate"]] <- build_row(
    "Mean annual notification rate per 100,000, median (IQR)",
    function(s) {
        d <- filter_stratum(muni_rate, "biome", s)
        med_iqr(d$mean_annual_rate, digits = 1)
    })

rows[["gx"]] <- build_row(
    "GeneXpert coverage, % of muni-months with access, median (IQR)",
    function(s) {
        d <- filter_stratum(muni_gx, "biome", s)
        med_iqr(d$gx_coverage_pct, digits = 1)
    })

# ---- Block 3: Adjustment covariates ----
rows[["b3_header"]] <- tibble::tibble(metric = "Adjustment covariates",
    !!!setNames(rep(list(""), length(strata)), strata))

rows[["temp"]] <- build_row(
    "Monthly mean temperature, °C, median (IQR)",
    function(s) {
        d <- filter_stratum(panel, "biome", s)
        med_iqr(d$avg_temp, digits = 1)
    })

rows[["precip"]] <- build_row(
    # `avg_precip` = monthly mean of daily-max precipitation (mm), as built in
    # the ERA5-Land climate preparation step. Reported here at that
    # aggregation rather than relabelled as a monthly total.
    "Monthly precipitation, mm (median, IQR)",
    function(s) {
        d <- filter_stratum(panel, "biome", s)
        med_iqr(d$avg_precip, digits = 2)
    })

rows[["no2"]] <- build_row(
    "Monthly mean NO2, µg/m³, median (IQR)",
    function(s) {
        d <- filter_stratum(panel, "biome", s)
        med_iqr(d$avg_no2, digits = 2)
    })

rows[["farming"]] <- build_row(
    "Annual agricultural land cover, % of municipal area, median (IQR)",
    function(s) {
        d <- filter_stratum(muni_farming, "biome", s)
        med_iqr(d$farming_pct_mean, digits = 1)
    })

table1 <- dplyr::bind_rows(rows)

# ==============================================================================
# 5. WRITE OUTPUTS
# ==============================================================================

out_dir <- file.path(TABLES, "manuscript", "Table1")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

out_csv <- file.path(out_dir, "Table1_descriptive_by_biome.csv")
write.csv(table1, out_csv, row.names = FALSE, fileEncoding = "UTF-8")

out_rds <- file.path(out_dir, "Table1_descriptive_by_biome.rds")
saveRDS(table1, out_rds)

# ---- DOCX (flextable + officer) ----
# Section headers are the rows whose stratum columns are all empty strings.
header_rows <- which(rowSums(table1[, strata] == "") == length(strata))

ft <- flextable::flextable(table1) |>
    flextable::set_header_labels(metric = "") |>
    flextable::bold(i = header_rows, j = 1, part = "body") |>
    flextable::bold(part = "header") |>
    flextable::align(j = 1, align = "left",   part = "all") |>
    flextable::align(j = -1, align = "right", part = "all") |>
    flextable::align(i = header_rows, j = -1, align = "left", part = "body") |>
    flextable::padding(padding.top = 2, padding.bottom = 2, part = "all") |>
    flextable::fontsize(size = 8, part = "all") |>
    flextable::font(fontname = "Times New Roman", part = "all") |>
    flextable::border_remove() |>
    flextable::hline_top(border = officer::fp_border(width = 1.2),
                         part = "header") |>
    flextable::hline_bottom(border = officer::fp_border(width = 1.2),
                            part = "header") |>
    flextable::hline_bottom(border = officer::fp_border(width = 1.2),
                            part = "body") |>
    # Fixed layout with explicit widths so the table always fits the landscape
    # text width (~10.2 in for Letter with 0.4 in margins). Long row labels
    # wrap within the first column rather than forcing the table off-page.
    flextable::set_table_properties(layout = "fixed") |>
    flextable::width(j = 1, width = 3.6) |>
    flextable::width(j = seq(2, ncol(table1)), width = 0.94)

out_docx <- file.path(out_dir, "Table1_descriptive_by_biome.docx")
title <- paste0("Table 1. Descriptive statistics by biome, Brazil, ",
                STUDY_PERIOD, ".")
caption <- paste0(
    "Coverage and adjustment-covariate statistics describe the analytic ",
    "cohort of municipalities with non-missing covariates over ", STUDY_PERIOD,
    "; TB notification statistics are computed from the full SINAN ",
    "notifications (all reporting municipalities). Counts and totals (number ",
    "of municipalities, total population in 2023, total area, total notified ",
    "TB cases) are biome-level aggregates. The National column of the TB ",
    "rows additionally includes notifications with an unknown or invalid ",
    "municipality code, which cannot be assigned to a biome; the biome ",
    "columns therefore sum to less than National. New cases are SINAN tipo ",
    "de entrada Caso Novo; recurrent cases are relapse (Recidiva) plus ",
    "re-entry after default (Reingresso após abandono); remaining entry ",
    "types (transfer, post-mortem, unknown) are included in the total but ",
    "shown as neither, so new and recurrent need not sum to 100%. ",
    "Municipalities with at least one notified case are expressed as a ",
    "percentage of all 5,570 Brazilian municipalities. Exposed-case counts ",
    "are notifications occurring in exposed muni-months, defined as ",
    "municipality-months whose preceding 1 to 24 months contained at least ",
    "one wildfire-PM2.5 day above the stated threshold - the same lagged ",
    "exposure window used to define exposed observations in the attributable-",
    "fraction analysis (exposure window from the analysis panel, monthly case ",
    "counts from full SINAN). Urban land share is the area-weighted ",
    "aggregate (total urban area divided by total municipal area), using ",
    "each municipality's most recent non-missing observation. ",
    "Per-municipality summaries - population in 2023, mean annual TB ",
    "notification rate per 100,000 (computed per municipality across years, ",
    "then summarised across municipalities), GeneXpert coverage (% of ",
    "muni-months with prop_geneXpert > 0), and mean agricultural land cover ",
    "- are reported as median (IQR) across municipalities within each ",
    "biome. Monthly mean temperature, monthly precipitation, and monthly ",
    "mean NO2 are summarised as median (IQR) across all muni-months in the ",
    "study period. TB notifications are from SINAN; wildfire-related ",
    "PM2.5 from Hu et al. 2025 (GFED4.1s); land cover from MapBiomas ",
    "Collection 10.")
landscape_section <- officer::prop_section(
    page_size    = officer::page_size(orient = "landscape"),
    page_margins = officer::page_mar(top = 0.4, bottom = 0.4,
                                     left = 0.4, right = 0.4,
                                     header = 0.1, footer = 0.1, gutter = 0))

title_fp   <- officer::fp_text(font.family = "Times New Roman",
                               font.size = 11, bold = TRUE)
caption_fp <- officer::fp_text(font.family = "Times New Roman",
                               font.size = 10)

title_par   <- officer::fpar(officer::ftext(title,   prop = title_fp))
caption_par <- officer::fpar(officer::ftext(caption, prop = caption_fp))

doc <- officer::read_docx() |>
    officer::body_add_fpar(title_par) |>
    officer::body_add_fpar(caption_par) |>
    flextable::body_add_flextable(value = ft) |>
    officer::body_set_default_section(landscape_section)
print(doc, target = out_docx)

cat("Table 1 written to:\n  ", out_csv, "\n  ", out_rds,
    "\n  ", out_docx, "\n", sep = "")
print(table1, n = Inf, width = Inf)
