# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-05-05
# Title: Table 1 — descriptive statistics by biome
# ---------------------------------------------------------------------------- #
# Coverage:
#   - Number of municipalities, n
#   - Total population, 2023 (and median per muni, IQR)
#   - Urban land share, % (median, IQR) — 2023
#   - Area, km² (median, IQR) — from geobr 2020 simplified geometry
#
# TB notifications (computed from ALL SINAN records meeting the analysis case
# definition -- new and relapse cases, TB_ENTRY_TYPES in config.R -- not just
# the modelled cohort; National includes records whose municipality code is
# not in the biome lookup, so the biome columns sum to less than National):
#   - Total TB cases (new + relapse), full study period, n
#     · New (Caso Novo) and recurrent (relapse, Recidiva), n (% of total)
#       — from SINAN TRATAMENTO
#     · Male / female / unknown sex, n (% of total) — from SINAN CS_SEXO
#   - Municipalities with ≥ 1 notified case, n (% of analytic-cohort munis)
#   - TB cases in exposed muni-months: notifications occurring in a
#     municipality-month whose preceding 1-24 months contained >= 1
#     wildfire-PM2.5 day above 15 / 25 / 35 µg/m³, n (% of total) — the same
#     lagged-exposure window used to define "exposed" observations in the PAF
#     G-computation; exposure window from the panel, monthly case counts from
#     SINAN (new + relapse)
#   - Mean annual notification rate per 100,000 (per-muni mean across years
#     → median + IQR across munis)
#   - GeneXpert coverage: % of study years with prop_geneXpert > 0 (annual variable)
#     (median, IQR across munis) — from the panel
#
# Period: everything is summarised over the outcome period Jan 2005 - Dec 2023
# (fitted months after the 24-month lag warm-up); 2003-2004 panel rows are
# used only as exposure history for the exposed-case flag.
#
# Adjustment covariates (all 2005-2023):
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

source(here::here("00_config/init.R"))

suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(sf)
    library(arrow)
})

# ==============================================================================
# 0. CONFIG
# ==============================================================================

# Two windows (decided 2026-11-13). The covariate/exposure data start Jan 2003
# (CAMS temperature/NO2 begin 2003), and the 24-month lag warm-up means the
# fitted outcome months are Jan 2005 - Dec 2023. Table 1 describes the
# outcome period; the 2003-2004 exposure months are used only as lag history
# for the exposed-case flag (so every counted case has a full 1-24 month
# exposure window).
OUTCOME_YEARS   <- 2005:2023
EXPOSURE_YEARS  <- 2003:2023
POP_REF_YEAR    <- 2023
# Period labels — shown wherever the period is stated (title, caption).
# Month-start convention (DT_DIAG aggregated to the first of the month),
# matching the panel's monthly support.
STUDY_PERIOD    <- "Jan 1, 2005 - Dec 31, 2023"
EXPOSURE_PERIOD <- "Jan 1, 2003 - Dec 31, 2023"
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

# panel_hist (2003+) carries the exposure lag history for the exposed-case
# flag; panel (outcome period, 2005+) feeds every other panel-based row.
panel_hist <- readRDS(file.path(DATA_PROCESSED, "panel_regression_data",
                                REGRESSION_DATA)) %>%
    dplyr::filter(year %in% EXPOSURE_YEARS)

biome_lookup <- readRDS(BIOME_LOOKUP) %>%
    dplyr::mutate(code_municip = as.numeric(code_municip))

# Analytic cohort: the municipalities that enter the fitted models. Applies
# the same clean_panel_data() restriction, with the same arguments, as
# run_spline_threshold_penalized.R (CLEAN_MODE = "full"), so that Table 1
# describes the model sample (5,544 municipalities) rather than every
# municipality with a panel row. The restriction drops municipalities with a
# median population below 1,000 or wildfire PM2.5 available for fewer than
# half of months. Every row of the table (municipality counts, population,
# TB cases, rates, exposure, covariates) is restricted to this cohort.
cohort_munis <- as.numeric(unique(clean_panel_data(
    data                = panel_hist,
    min_population      = 1000,
    max_zero_frac       = 1.0,
    min_pm25_coverage   = 0.5,
    max_lag             = 24,
    require_full_panel  = TRUE,
    analysis_start_year = 2003,
    verbose             = FALSE
)$data$code_municip))
cat(sprintf("Analytic cohort: %s of %s panel municipalities retained\n",
            format(length(cohort_munis), big.mark = ","),
            format(dplyr::n_distinct(panel_hist$code_municip), big.mark = ",")))
panel_hist   <- panel_hist %>%
    dplyr::filter(as.numeric(code_municip) %in% cohort_munis)
biome_lookup <- biome_lookup %>%
    dplyr::filter(code_municip %in% cohort_munis)

panel_hist <- panel_hist %>%
    dplyr::mutate(code_municip = as.numeric(code_municip)) %>%
    dplyr::left_join(biome_lookup, by = "code_municip")

panel <- panel_hist %>%
    dplyr::filter(year %in% OUTCOME_YEARS)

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

# SINAN TB records under the analysis case definition (TB_ENTRY_TYPES in
# config.R: TRATAMENTO 1 = Caso Novo (new), 2 = Recidiva (relapse)); re-entry
# after loss to follow-up, transfers, post-mortem diagnoses and unknown /
# invalid entry codes are excluded, exactly as in the panel build
# (00_tb_incidence_dt_diag.R). Aggregated to the municipality from DT_DIAG
# (date of diagnosis) and coalesce_municip(ID_MN_RESI, ID_MUNIC_2, ID_MUNICIP)
# -- the same basis the panel uses (residence at notification, else current
# residence, else municipality of notification) --
# and then restricted to the analytic-cohort municipalities (cohort_munis),
# so the TB-burden rows describe the new and relapse cases that enter the
# fitted models. Records with a missing municipality code, or a code outside
# the cohort (e.g. a state-only code), are dropped.
tb_raw <- readRDS(TB_DATA)
n_all_notif <- nrow(tb_raw)
tb_raw <- tb_raw[as.character(tb_raw$TRATAMENTO) %in% TB_ENTRY_TYPES, ]
cat(sprintf("Case definition (TRATAMENTO in %s): kept %s of %s notifications (%.1f%%)\n",
            paste(TB_ENTRY_TYPES, collapse = ","),
            format(nrow(tb_raw), big.mark = ","),
            format(n_all_notif, big.mark = ","),
            100 * nrow(tb_raw) / n_all_notif))
tb_raw <- tb_raw %>%
    dplyr::transmute(
        code_municip = coalesce_municip(ID_MN_RESI, ID_MUNIC_2, ID_MUNICIP),
        year         = as.integer(format(as.Date(DT_DIAG, format = "%Y-%m-%d"),
                                          "%Y")),
        # Month-start date for the muni-month exposure join below.
        date_month   = as.Date(format(as.Date(DT_DIAG, format = "%Y-%m-%d"),
                                       "%Y-%m-01")),
        case_type    = dplyr::if_else(as.character(TRATAMENTO) == "1",
                                      "new", "recurrent"),
        # SINAN CS_SEXO: M = male, F = female, I (ignorado) / blank = unknown.
        sex          = dplyr::case_when(
            toupper(trimws(as.character(CS_SEXO))) == "M" ~ "male",
            toupper(trimws(as.character(CS_SEXO))) == "F" ~ "female",
            TRUE                                         ~ "sex_unknown")) %>%
    dplyr::filter(!is.na(code_municip), year %in% OUTCOME_YEARS)
n_valid_code <- nrow(tb_raw)
tb_raw <- tb_raw %>%
    dplyr::filter(as.numeric(code_municip) %in% cohort_munis)
cat(sprintf("Records in analytic-cohort municipalities: %s of %s with a valid code\n",
            format(nrow(tb_raw), big.mark = ","),
            format(n_valid_code, big.mark = ",")))
cat(sprintf("Records with a valid municipality code, %d-%d: %s\n",
            min(OUTCOME_YEARS), max(OUTCOME_YEARS),
            format(nrow(tb_raw), big.mark = ",")))

# Annual LULC: Farming = pasture + agriculture (Mapbiomas Coll. 10, see
# README). Per-muni mean across 2005-2023, then summarised across munis.
lulc_year <- arrow::read_parquet(LULC_PARQUET) %>%
    dplyr::filter(ano_obito %in% OUTCOME_YEARS) %>%
    dplyr::transmute(code_municip = as.numeric(substr(as.character(geocode),
                                                      1, 6)),
                     year = ano_obito,
                     farming_pct = Farming_lag_0) %>%
    dplyr::filter(code_municip %in% cohort_munis)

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

# Per-municipality TB counts (total / new / recurrent) under the analysis
# case definition. Codes absent from the lookup get biome = NA via the join,
# so they contribute only to the National column.
muni_tb_full <- tb_raw %>%
    dplyr::count(code_municip, case_type) %>%
    tidyr::pivot_wider(names_from = case_type, values_from = n,
                       values_fill = 0)
for (cc in c("new", "recurrent"))
    if (!cc %in% names(muni_tb_full)) muni_tb_full[[cc]] <- 0L
muni_tb_full <- muni_tb_full %>%
    dplyr::mutate(total_cases_period = new + recurrent) %>%
    dplyr::left_join(biome_lookup, by = "code_municip")

# Per-municipality TB counts by sex (male / female / unknown); the three
# columns sum to total_cases_period.
muni_tb_sex <- tb_raw %>%
    dplyr::count(code_municip, sex) %>%
    tidyr::pivot_wider(names_from = sex, values_from = n, values_fill = 0)
for (cc in c("male", "female", "sex_unknown"))
    if (!cc %in% names(muni_tb_sex)) muni_tb_sex[[cc]] <- 0L

# "Exposed muni-month" flag per municipality-month: TRUE if the preceding
# 1-24 months contained >= 1 wildfire-PM2.5 day above the threshold. This is
# the same lagged-exposure window the PAF G-computation uses to define an
# "exposed" observation (a row whose distributed-lag exceedance profile is
# nonzero). Built positionally from days_above_* — equivalent to the panel's
# pm25_exceed{T}_dist_lag{1..24}mo columns, which are themselves constructed
# positionally via dplyr::lag(). Built on panel_hist (from Jan 2003), so every
# outcome month (Jan 2005 onward) has its full preceding 24 months; the
# partial-history 2003-2004 rows are computed but never matched to a case.
# Munis without panel/PM2.5 coverage have no flagged rows -> not exposed.
MAXLAG <- 24L
panel_expo <- panel_hist %>%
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

# Monthly TB case counts (new + relapse), then attribute each muni-month's cases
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
    dplyr::left_join(muni_tb_sex, by = "code_municip") %>%
    dplyr::mutate(dplyr::across(
        c(cases_expmonth_15, cases_expmonth_25, cases_expmonth_35,
          male, female, sex_unknown),
        ~ dplyr::coalesce(.x, 0)))

# Geographic spread: every geocoded Brazilian municipality, flagged for
# whether it notified ≥ 1 case. Denominator = all municipalities in a biome
# (National = the 5,544 analytic-cohort municipalities; biome_lookup is
# restricted to the cohort above).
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

# Mean annual notification rate per muni (new + relapse). Geocoded municipalities
# only; the muni × year grid is completed with zero-case years and joined to
# the standalone population series, then averaged across years per muni.
muni_rate <- tb_raw %>%
    dplyr::filter(code_municip %in% biome_lookup$code_municip) %>%
    dplyr::count(code_municip, year, name = "annual_cases") %>%
    tidyr::complete(code_municip = biome_lookup$code_municip,
                    year = OUTCOME_YEARS,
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

# GeneXpert: % of muni-months with prop_geneXpert > 0; prop_geneXpert is annual, so = % of study years.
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

# "n (%)" where n = sum(num) and the percentage is n / sum(denom). Nonzero
# percentages that would round to zero are shown as "<0.1" (at digits = 1).
n_pct <- function(num, denom, digits = 1) {
    n   <- sum(num,   na.rm = TRUE)
    tot <- sum(denom, na.rm = TRUE)
    pct <- if (tot > 0) n / tot * 100 else NA_real_
    min_pct <- 10^-digits
    pct_str <- if (!is.na(pct) && n > 0 && pct < min_pct)
        paste0("<", fmt_num(min_pct, digits))
    else fmt_num(pct, digits)
    sprintf("%s (%s)", fmt_num(n, 0), pct_str)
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
    "Proportion of urban land, %",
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
    "Total TB cases (new and relapse), n",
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
    "  Recurrent (relapse, Recidiva), n (% of total)",
    function(s) {
        d <- filter_stratum(muni_tb_aug, "biome", s)
        n_pct(d$recurrent, d$total_cases_period)
    })

sex_rows <- list(c(col = "male",        label = "Male"),
                 c(col = "female",      label = "Female"),
                 c(col = "sex_unknown", label = "Sex unknown"))
for (sr in sex_rows) {
    rows[[paste0("tb_", sr[["col"]])]] <- build_row(
        paste0("  ", sr[["label"]], ", n (% of total)"),
        local({
            cc <- sr[["col"]]
            function(s) {
                d <- filter_stratum(muni_tb_aug, "biome", s)
                n_pct(d[[cc]], d$total_cases_period)
            }
        }))
}

rows[["tb_muni_with_cases"]] <- build_row(
    "Municipalities with ≥ 1 notified case, n (% of analytic-sample municipalities)",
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
# The manuscript table shows the primary threshold (25 µg/m³) only; the 15 and
# 35 µg/m³ rows are written to a separate CSV for the supplement / text.
expo_thresholds <- list(c(col = "cases_expmonth_15", value = "15"),
                        c(col = "cases_expmonth_25", value = "25"),
                        c(col = "cases_expmonth_35", value = "35"))
TABLE_THRESHOLDS <- c("25")
for (et in expo_thresholds) {
    case_col <- et[["col"]]
    rows[[paste0("tb_exposed_", et[["value"]])]] <- build_row(
        paste0("TB cases in exposed municipality-months (wildfire PM2.5 > ",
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
    "GeneXpert coverage, % of study years with a GeneXpert-tested notification, median (IQR)",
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
    # `avg_precip` = monthly mean of daily-max precipitation (mm); see
    # 02_brazil_climate_data_prep.R. Reported here at that aggregation
    # rather than relabelled as a monthly total.
    "Monthly precipitation, mm (median, IQR)",
    function(s) {
        d <- filter_stratum(panel, "biome", s)
        med_iqr(d$avg_precip, digits = 2)
    })

rows[["no2"]] <- build_row(
    "Monthly mean NO\u2082, µg/m³, median (IQR)",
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

table1_all <- dplyr::bind_rows(rows)
drop_expo <- setdiff(sapply(expo_thresholds, `[[`, "value"), TABLE_THRESHOLDS)
table1 <- table1_all[!names(rows) %in% paste0("tb_exposed_", drop_expo), ]

# ==============================================================================
# 5. WRITE OUTPUTS
# ==============================================================================

out_dir <- file.path(TABLES, "manuscript", "Table1")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

out_csv <- file.path(out_dir, "Table1_descriptive_by_biome.csv")
write.csv(table1, out_csv, row.names = FALSE, fileEncoding = "UTF-8")

out_rds <- file.path(out_dir, "Table1_descriptive_by_biome.rds")
saveRDS(table1, out_rds)

out_csv_all <- file.path(out_dir, "Table1_descriptive_by_biome_all_thresholds.csv")
write.csv(table1_all, out_csv_all, row.names = FALSE, fileEncoding = "UTF-8")

# ---- DOCX (flextable + officer) ----
# Section headers are the rows whose stratum columns are all empty strings.
header_rows <- which(rowSums(table1[, strata] == "") == length(strata))

# Manuscript layout: portrait page, section-header rows shaded light grey and
# spanning the full width, sub-rows indented (leading spaces in the label),
# single rules above / below the column header and at the foot of the table.
ft <- flextable::flextable(table1) |>
    flextable::set_header_labels(metric = "") |>
    flextable::merge_h(i = header_rows, part = "body") |>
    flextable::bg(i = header_rows, bg = "#E7E6E6", part = "body") |>
    flextable::bold(i = header_rows, j = 1, part = "body") |>
    flextable::bold(part = "header") |>
    flextable::align(j = 1, align = "left",   part = "all") |>
    flextable::align(j = -1, align = "right", part = "all") |>
    flextable::align(j = -1, align = "center", part = "header") |>
    flextable::valign(valign = "center", part = "all") |>
    flextable::padding(padding.top = 2, padding.bottom = 2,
                       padding.left = 3, padding.right = 3, part = "all") |>
    flextable::fontsize(size = 8.5, part = "all") |>
    flextable::font(fontname = "Times New Roman", part = "all") |>
    flextable::border_remove() |>
    flextable::hline_top(border = officer::fp_border(width = 1.0),
                         part = "header") |>
    flextable::hline_bottom(border = officer::fp_border(width = 1.0),
                            part = "header") |>
    flextable::hline_bottom(border = officer::fp_border(width = 1.0),
                            part = "body") |>
    # Fixed layout with explicit widths so the table fits the portrait text
    # width (7.0 in for Letter with 0.75 in margins). Long row labels wrap
    # within the first column; the two columns carrying nine-digit population
    # totals (National, Mata Atlântica) get extra width so numbers never wrap.
    flextable::set_table_properties(layout = "fixed") |>
    flextable::width(j = 1, width = 2.0) |>
    flextable::width(j = seq(2, ncol(table1)), width = 0.68) |>
    flextable::width(j = which(names(table1) %in% c("National", "Mata Atlântica")),
                     width = 0.80)

out_docx <- file.path(out_dir, "Table1_descriptive_by_biome.docx")
title <- paste0("Table 1. Descriptive statistics of TB outcome and PM2.5 ",
                "exposure data in Brazil, ", STUDY_PERIOD, ".")
caption <- paste0(
    "Summary statistics describe the analytic cohort of municipalities with ",
    "non-missing covariates over the outcome period, ", STUDY_PERIOD, ". ",
    "Wildfire PM2.5 data from ", EXPOSURE_PERIOD, " are used, so that every ",
    "outcome month has a complete 24-month exposure history. TB cases comprise new ",
    "cases (SINAN type of entry new case) and recurrent cases (relapse); ",
    "re-entries after loss to follow-up, transfers, post-mortem diagnoses and ",
    "records with an unknown type of entry are excluded. Sex is as recorded ",
    "in SINAN (male, female, or unknown). Cases are assigned ",
    "to the municipality of residence where recorded, otherwise to the ",
    "municipality of notification. Column counts and totals (number of ",
    "municipalities, total population in 2023, total area, total TB cases) ",
    "are biome-level aggregates. The National column of the TB rows ",
    "additionally includes cases with a municipality code that cannot be ",
    "assigned to a biome; the biome columns therefore sum to less than ",
    "National. Municipalities with at least one notified case are expressed ",
    "as a percentage of all Brazilian municipalities. Exposed-case counts are ",
    "notifications occurring in exposed municipality-months, defined as ",
    "municipality-months whose preceding 1 to 24 months contained at least ",
    "one wildfire-PM2.5 day above the stated threshold. The proportion of urban land is ",
    "the area-weighted aggregate (total urban area divided by total ",
    "municipal area), using each municipality's most recent non-missing ",
    "observation. Per-municipality summaries, i.e., population in 2023, mean ",
    "annual TB notification rate per 100,000 (computed per municipality ",
    "across years, then summarized across municipalities), GeneXpert ",
    "coverage (% of study years in which at least one TB notification had a ",
    "GeneXpert result; prop_geneXpert is annual), and mean ",
    "agricultural land cover, are reported as median (IQR) across ",
    "municipalities within each biome. Monthly mean temperature, monthly ",
    "precipitation, and monthly mean NO2 are summarized as median (IQR) ",
    "across all municipality-months in the study period.")
page_section <- officer::prop_section(
    page_size    = officer::page_size(orient = "portrait"),
    page_margins = officer::page_mar(top = 0.75, bottom = 0.75,
                                     left = 0.75, right = 0.75,
                                     header = 0.4, footer = 0.4, gutter = 0))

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
    officer::body_set_default_section(page_section)
print(doc, target = out_docx)

cat("Table 1 written to:\n  ", out_csv, "\n  ", out_rds,
    "\n  ", out_csv_all, "\n  ", out_docx, "\n", sep = "")
print(table1, n = Inf, width = Inf)
