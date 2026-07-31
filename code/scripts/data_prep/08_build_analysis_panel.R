# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Build the municipality-month analysis panel
# ---------------------------------------------------------------------------- #
# Description:
# Joins the prepared inputs into the rectangular municipality-month panel the
# models are fitted on, and builds the distributed-lag columns.
#
# This is a lean build: it carries only the columns the manuscript analyses
# actually read. It deliberately omits the co-pollutant (CO, O3), humidity,
# AIDS-rate, exposure-lead, dose-metric and collapsed-lag families that the
# wider project panel also carries, along with the age-, sex- and
# HIV-stratified variants.
#
# Columns produced (about 165):
#   keys        code_municip, code_municip7, abbrev_state, date_month,
#               year, month
#   outcome     total_cases
#   offset      population, log_pop
#   fixed eff.  state_year, state_month
#   geography   lat, lon                     (Conley spatial-HAC SEs)
#   exposure    avg_pm25, days_above_{15,25,35}
#               pm25_exceed{15,25,35}_dist_lag{1..24}mo      -> 72 columns
#   climate     avg_temp, avg_precip
#               avg_temp_mean_lag{1..24}mo                   -> 24 columns
#               avg_precip_mean_lag{1..24}mo                 -> 24 columns
#   co-pollut.  avg_no2, no2_days_above_25
#               no2_exceed25_dist_lag{1..24}mo               -> 24 columns
#   covariates  prop_geneXpert, urban_area_prop
#
# The *_dist_lag{k}mo columns are the individual lag-k values that the
# penalized spline DLM projects onto its lag basis. The avg_*_mean_lag{k}mo
# climate columns are rolling means over lags 1..k, matching the specification
# the manuscript models were fitted with.
#
# Run 01-07 first. Set PM25_SOURCE before sourcing if not using the default.
#
# Output: {DATA_PROCESSED}/panel_regression_data/
#           brazil_tb_pm25_{PM25_SOURCE}_collapsed_analysis_data.rds
# ============================================================================ #

source(here::here("code", "config", "init.R"))

MAX_LAG        <- PRIMARY_LAG_MONTHS      # 24
PM25_THRESHOLDS <- c(15, 25, 35)
NO2_THRESHOLD  <- 25

OUT_DIR <- file.path(DATA_PROCESSED, "panel_regression_data")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 1. LOAD PREPARED INPUTS
# ==============================================================================

cat("Loading prepared inputs...\n")

tb_municip <- readRDS(file.path(DATA_PROCESSED, "TB_data",
    "Brazil_TB_diagnoses_municip_monthly_2001_2024.rds"))

pop_municip <- readRDS(file.path(DATA_PROCESSED, "population_data",
    POPULATION_MUNICIP_DATA))

temp_monthly <- readRDS(file.path(DATA_PROCESSED, "temperature",
    "Brazil_temp_data_municip_monthly.rds"))

precip_monthly <- readRDS(file.path(DATA_PROCESSED, "precipitation",
    "Brazil_precip_data_municip_monthly.rds"))

no2_monthly <- readRDS(file.path(DATA_PROCESSED, "NO2",
    "Brazil_no2_data_municip_monthly.rds"))

genexpert <- readRDS(file.path(DATA_PROCESSED, "diagnostic_test",
    "TB_data_prop_geneXpert_per_muni_year.rds"))

urban <- readRDS(file.path(DATA_PROCESSED, "Brazil_land_use",
    "Brazil_land_use_urban_area_proportion_municip_yearly.rds"))

# --- PM2.5 exposure ----------------------------------------------------------
# Renamed to the days_above_{threshold} schema the lag builder keys on.
if (PM25_SOURCE == "GFED_fire") {
    pm25_raw <- readRDS(file.path(DATA_PROCESSED, "GFED_pm25",
        "fire_pm25_monthly_municipality.rds"))
    pm25_monthly <- pm25_raw %>%
        mutate(
            code_municip7 = as.numeric(code_muni),
            code_municip  = as.numeric(substr(as.character(code_muni), 1, 6)),
            date_month    = as.Date(paste0(year_month, "-01"))
        ) %>%
        rename(
            avg_pm25      = fire_pm25_month_mean,
            days_above_15 = fire_exceed_15,
            days_above_25 = fire_exceed_25,
            days_above_35 = fire_exceed_35
        ) %>%
        dplyr::select(code_municip, code_municip7, date_month,
                      avg_pm25, days_above_15, days_above_25, days_above_35)
} else {
    stop("This lean build covers PM25_SOURCE = 'GFED_fire' only. ",
         "The QFED and total-PM2.5 variants use the same schema; point ",
         "pm25_monthly at the corresponding file to reuse this script.",
         call. = FALSE)
}

# ==============================================================================
# 2. JOIN
# ==============================================================================

cat("Joining...\n")

# Municipalities present in every required source. Anything missing from one of
# them cannot contribute a complete panel row.
common_municip <- Reduce(intersect, list(
    unique(tb_municip$code_municip),
    unique(pm25_monthly$code_municip),
    unique(temp_monthly$code_municip),
    unique(pop_municip$code_municip)
))
cat("  Municipalities common to all sources:", length(common_municip), "\n")

# Static municipality -> state lookup. Taking abbrev_state from a monthly
# source instead would stamp NA on any municipality-month that source does not
# cover, and later joins would then treat abbrev_state as a key.
muni_state <- pop_municip %>% distinct(code_municip, abbrev_state)

panel <- tb_municip %>%
    filter(
        code_municip %in% common_municip,
        date_month >= DATA_START_DATE,
        date_month <= DATA_END_DATE
    ) %>%
    mutate(
        year  = lubridate::year(date_month),
        month = lubridate::month(date_month)
    ) %>%
    left_join(muni_state, by = "code_municip") %>%
    left_join(pm25_monthly, by = c("code_municip", "date_month")) %>%
    left_join(
        temp_monthly %>% dplyr::select(code_municip, date_month, avg_temp),
        by = c("code_municip", "date_month")
    ) %>%
    left_join(
        precip_monthly %>% dplyr::select(code_municip, date_month, avg_precip),
        by = c("code_municip", "date_month")
    ) %>%
    left_join(
        no2_monthly %>% dplyr::select(code_municip, date_month,
                                      avg_no2, no2_days_above_25),
        by = c("code_municip", "date_month")
    ) %>%
    left_join(
        pop_municip %>% dplyr::select(code_municip, year, population),
        by = c("code_municip", "year")
    ) %>%
    left_join(
        genexpert %>% dplyr::select(code_municip, year, prop_geneXpert),
        by = c("code_municip", "year")
    ) %>%
    left_join(
        urban %>%
            filter(land_use_type == "Urban_Area_lag_0") %>%
            dplyr::select(code_municip, year, urban_area_prop = proportion),
        by = c("code_municip", "year")
    ) %>%
    mutate(
        log_pop     = log(population),
        state_year  = interaction(abbrev_state, year,  drop = TRUE),
        state_month = interaction(abbrev_state, month, drop = TRUE)
    )

cat(sprintf("  Panel: %s rows\n", format(nrow(panel), big.mark = ",")))

# ==============================================================================
# 3. MUNICIPALITY CENTROIDS
# ==============================================================================
# lat/lon drive the Conley spatial-HAC variance, which aggregates scores by
# unique location rather than by row.

cat("Adding municipality centroids...\n")

munis <- geobr::read_municipality(year = 2010, showProgress = FALSE) %>%
    sf::st_transform(crs = 5880)

centroids <- munis %>%
    sf::st_centroid() %>%
    sf::st_transform(crs = 4326) %>%
    sf::st_coordinates() %>%
    as.data.frame()
names(centroids) <- c("lon", "lat")
centroids$code_municip7 <- as.numeric(munis$code_muni)

panel <- left_join(panel, centroids, by = "code_municip7")

# ==============================================================================
# 4. DISTRIBUTED LAGS
# ==============================================================================
# get_lag_matrix() requires rows for the same municipality to be contiguous and
# in date order; it stamps NA at municipality boundaries rather than letting
# values leak across them.

panel <- panel %>% arrange(code_municip, date_month)

cat("Building PM2.5 exceedance lags...\n")
panel <- create_exceedance_lags(
    panel,
    type       = "PM2.5",
    var_name   = "days_above_",
    thresholds = PM25_THRESHOLDS,
    lag_months = MAX_LAG,
    mode       = "distributed"
)

cat("Building NO2 exceedance lags...\n")
panel <- create_exceedance_lags(
    panel,
    type       = "NO2",
    var_name   = "no2_days_above_",
    thresholds = NO2_THRESHOLD,
    lag_months = MAX_LAG,
    mode       = "distributed"
)

cat("Building climate rolling-mean lags...\n")
for (L in seq_len(MAX_LAG)) {
    panel <- create_mean_lag(panel, "avg_temp",   L)
    panel <- create_mean_lag(panel, "avg_precip", L)
}

# ==============================================================================
# 5. TRIM TO THE LEAN COLUMN SET
# ==============================================================================

keep_cols <- c(
    "code_municip", "code_municip7", "abbrev_state", "date_month",
    "year", "month",
    "total_cases", "population", "log_pop",
    "state_year", "state_month",
    "lat", "lon",
    "avg_pm25", paste0("days_above_", PM25_THRESHOLDS),
    "avg_temp", "avg_precip",
    "avg_no2", "no2_days_above_25",
    "prop_geneXpert", "urban_area_prop",
    as.vector(outer(PM25_THRESHOLDS, seq_len(MAX_LAG),
                    function(t, k) paste0("pm25_exceed", t, "_dist_lag", k, "mo"))),
    paste0("no2_exceed", NO2_THRESHOLD, "_dist_lag", seq_len(MAX_LAG), "mo"),
    paste0("avg_temp_mean_lag",   seq_len(MAX_LAG), "mo"),
    paste0("avg_precip_mean_lag", seq_len(MAX_LAG), "mo")
)

missing_cols <- setdiff(keep_cols, names(panel))
if (length(missing_cols) > 0) {
    stop("Expected columns were not built: ",
         paste(head(missing_cols, 10), collapse = ", "), call. = FALSE)
}

panel <- panel %>% dplyr::select(dplyr::all_of(keep_cols))

# ==============================================================================
# 6. SAVE
# ==============================================================================

out_file <- file.path(OUT_DIR, REGRESSION_DATA)
saveRDS(panel, out_file)

cat("\n==============================================================\n")
cat(sprintf("Rows:           %s\n", format(nrow(panel), big.mark = ",")))
cat(sprintf("Columns:        %d\n", ncol(panel)))
cat(sprintf("Municipalities: %d\n", dplyr::n_distinct(panel$code_municip)))
cat(sprintf("Date range:     %s to %s\n",
            min(panel$date_month, na.rm = TRUE),
            max(panel$date_month, na.rm = TRUE)))
cat(sprintf("Saved: %s\n", out_file))
cat("==============================================================\n")
