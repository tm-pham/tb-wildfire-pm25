# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Date: Nov 2025
# Title: Create data set for Panel regression
# Description:
# Builds the municipality-month analysis panel. Merges TB notifications,
# population, PM2.5 (source set by PM25_SOURCE), co-pollutants, climate,
# urban land use, state AIDS rates and GeneXpert coverage, then adds the
# exposure lag and lead variables defined in config.R and municipality
# centroids (lat/lon for Conley SEs).
# ============================================================================ #
remove(list = ls())

# Initial setup ----------------------------------------------------------------
source(here::here("00_config/init.R"))

PM25_SOURCE <- Sys.getenv("PM25_SOURCE")

# ==============================================================================
# LOAD DATA
# ==============================================================================
cat("📊 Loading processed datasets...\n")
# Brazil population data (per year)
load(paste0(DATA_PROCESSED, "/population_data/brazil_municip_population_2001_2025.RData")) # pop_municip_long

# Brazil monthly TB data per municipality
tb_cases_municip_monthly <- readRDS(paste0(DATA_PROCESSED, "/TB_data/Brazil_TB_diagnoses_municip_monthly_2001_2024.rds")) # tb_cases_municip_monthly

# Brazil temperature per municipality per month
load(paste0(DATA_PROCESSED, "/temperature/Brazil_temp_data_municip_monthly.RData")) # temp_municip_monthly

# Brazil relative humidity per municipality per month
hum_municip_monthly <- readRDS(paste0(DATA_PROCESSED, "/relative_humidity/Brazil_hum_data_municip_monthly.rds"))

# Brazil urban area per municipality per year
load(paste0(DATA_PROCESSED, "/Brazil_land_use/Brazil_land_use_urban_area_proportion_municip_yearly.RData")) # urban_area_municip_yearly

# Brazil precipitation per municipality per month
precip_municip_monthly <- readRDS(paste0(DATA_PROCESSED, "/precipitation/Brazil_precip_data_municip_monthly.rds"))

# Brazil NO2 per municipality per month
no2_municip_monthly <- readRDS(paste0(DATA_PROCESSED, "/NO2/Brazil_no2_data_municip_monthly.rds"))

# Brazil CO per municipality per month
co_municip_monthly <- readRDS(paste0(DATA_PROCESSED, "/CO/Brazil_co_data_municip_monthly.rds"))

# Brazil O3 per municipality per month
go3_municip_monthly <- readRDS(paste0(DATA_PROCESSED, "/O3/Brazil_go3_data_municip_monthly.rds"))

# AIDS rates per state per year
aids_state_data <- readRDS(paste0(DATA_PROCESSED, AIDS_RATE_DATA))

# GeneXpert coverage per municipality per year
geneXpert_data <- readRDS(paste0(DATA_PROCESSED, GENEXPERT_DATA))

# PM2.5 data for the chosen source
cat("📊 Loading PM2.5 data source:", PM25_SOURCE, "\n")
if (PM25_SOURCE == "wildfire") {
  pm25_munic_monthly <- readRDS(paste0(DATA_PROCESSED, "/pm25/pm25_wildfire_municip_monthly.rds"))
} else if (PM25_SOURCE == "total") {
  pm25_munic_monthly <- readRDS(paste0(DATA_PROCESSED, "/pm25/general/pm25_municip_monthly.rds"))
} else if (PM25_SOURCE == "GFED_fire") {
  # GFED wildfire-related PM2.5, renamed to the wildfire/total column names
  gfed_raw <- readRDS(file.path(DATA_PROCESSED, "GFED_pm25/fire_pm25_monthly_municipality.rds"))
  pm25_munic_monthly <- gfed_raw %>%
    mutate(
      code_municip7 = as.numeric(code_muni),
      code_municip  = as.numeric(substr(as.character(code_muni), 1, 6)),
      date_month    = as.Date(paste0(year_month, "-01"))
    ) %>%
    rename(
      avg_pm25      = fire_pm25_month_mean,
      q90_pm25      = fire_pm25_month_q90,
      sd_pm25       = fire_pm25_month_sd,
      days_above_15 = fire_exceed_15,
      days_above_25 = fire_exceed_25,
      days_above_35 = fire_exceed_35
    ) %>%
    select(
      code_municip, code_municip7, date_month, year, month,
      avg_pm25, q90_pm25, sd_pm25,
      days_above_15, days_above_25, days_above_35
    )
  rm(gfed_raw)
} else {
  stop("PM25_SOURCE must be 'wildfire', 'total', or 'GFED_fire'")
}

# ==============================================================================
# DATA PREPARATION

# Merge all data ---------------------------------------------------------------
# Municipalities present in all core datasets
common_municip <- Reduce(intersect, list(
  unique(tb_cases_municip_monthly$code_municip),
  unique(pm25_munic_monthly$code_municip),
  unique(temp_municip_monthly$code_municip),
  unique(pop_municip_long$code_municip)
))
cat("✓ Data loaded\n")
cat("  Common municipalities:", length(common_municip), "\n\n")


# ------------------------------------------------------------------------------
# Merge datasets (without lags yet)
# ------------------------------------------------------------------------------
cat("🔗 Merging datasets...\n")

# Fixed municipality -> state lookup, so every row has abbrev_state even
# where the monthly climate or pollution data are missing. Otherwise the
# first join would set NA and later natural joins would key on it.
muni_state_lookup <- pop_municip_long %>%
  distinct(code_municip, abbrev_state)

df <- tb_cases_municip_monthly %>%
  filter(
    year(date_month) >= year(DATA_START_DATE),
    year(date_month) <= year(DATA_END_DATE),
    code_municip %in% common_municip
  ) %>%
  mutate(
    year = year(date_month),
    month = month(date_month)
  ) %>%
  left_join(muni_state_lookup, by = "code_municip") %>%
  # Meteorological and pollution data
  left_join(pm25_munic_monthly) %>%
  left_join(no2_municip_monthly) %>%
  left_join(co_municip_monthly) %>%
  left_join(go3_municip_monthly) %>%
  left_join(temp_municip_monthly) %>%
  left_join(hum_municip_monthly) %>%
  left_join(precip_municip_monthly) %>%
  # Population data
  left_join(pop_municip_long %>% select(code_municip, year, population)) %>%
  # Urban area proportion
  left_join(
    urban_area_municip_yearly %>%
      filter(land_use_type == "Urban_Area_lag_0") %>%
      select(code_municip, year, proportion),
  ) %>%
  rename(urban_area_prop = proportion) %>%
  mutate(
    log_pop = log(population),
    state_year = interaction(abbrev_state, year, drop = TRUE),
    state_month = interaction(abbrev_state, month, drop = TRUE)
  ) %>%
  # AIDS rates
  left_join(
    aids_state_data %>%
      select(abbrev_state, year, aids_rate_per_100k),
    by = c("abbrev_state", "year")
  ) %>%
  # GeneXpert proportion data
  left_join(
    geneXpert_data %>%
      select(code_municip, year, prop_geneXpert),
    by = c("code_municip", "year")
  )

cat("✓ Base dataset merged:", format(nrow(df), big.mark = ","), "rows\n\n")
cat("Column names in the final dataset:\n")
print(colnames(df))

# ------------------------------------------------------------------------------
# Lag and lead variables (specs in config.R)
# ------------------------------------------------------------------------------
cat("⏰ Creating lagged exposure variables...\n")

df <- df %>%
  arrange(code_municip, date_month) %>%
  group_by(code_municip) %>%
  # -- Past exposure: exceedance lags --
  add_exceedance_lags_all(pollutant_specs, mode = MODE) %>%
  add_exceedance_lags_all(pollutant_specs_distributed, mode = "distributed") %>%
  # -- Past exposure: dose metrics & collapsed lags --
  add_dose_metrics_all(dose_specs, metrics = c("mean", "q90")) %>%
  add_collapsed_lags_all(collapsed_lag_vars, collapsed_lag_specs) %>%
  # -- Future exposure (negative-control exposure): exceedance leads --
  add_exceedance_lags_all(pollutant_specs_leads, mode = "lead") %>%
  add_exceedance_lags_all(pollutant_specs_leads, mode = "distributed_lead") %>%
  # -- Future exposure (negative-control exposure): dose metric leads --
  add_dose_metrics_all(dose_specs_leads,
    metrics = c("mean", "q90"),
    direction = "lead"
  ) %>%
  ungroup()

cat("✓ All lagged variables created\n\n")


# ------------------------------------------------------------------------------
# Verify lag creation
# ------------------------------------------------------------------------------
verify_lags(df)

# ==============================================================================
# Data quality checks
# ==============================================================================
cat("🔍 Running data quality checks...\n")

# Check for missing values in key variables
key_vars <- c(
  OUTCOME_VAR,
  "population",
  "avg_temp",
  paste0("pm25_exceed", PRIMARY_PM25_THRESHOLD, "_lag", PRIMARY_LAG_MONTHS, "mo"),
  paste0("pm25_exceed", PRIMARY_PM25_THRESHOLD, "_lag", PRIMARY_LAG_MONTHS, "mo"),
  paste0("pm25_exceed", PRIMARY_PM25_THRESHOLD, "_lag", PRIMARY_LAG_MONTHS, "mo"),
  "temp_lag1", "temp_lag2", "temp_lag3"
)

# Only check variables that exist
key_vars_present <- key_vars[key_vars %in% names(df)]

missing_summary <- df %>%
  select(all_of(key_vars_present)) %>%
  summarise(across(everything(), ~ sum(is.na(.)))) %>%
  pivot_longer(everything(), names_to = "variable", values_to = "n_missing") %>%
  filter(n_missing > 0) %>%
  arrange(desc(n_missing)) %>%
  mutate(
    pct_missing = n_missing / nrow(df) * 100,
    pct_missing = round(pct_missing, 4)
  )

if (nrow(missing_summary) > 0) {
  cat("⚠ Missing values detected:\n")
  print(missing_summary, n = Inf)
  cat("\n")
} else {
  cat("✓ No missing values in key variables\n\n")
}

# Summary statistics
cat("📊 Dataset summary:\n")
cat(
  "  Date range:",
  as.character(min(df$date_month, na.rm = TRUE)), "to",
  as.character(max(df$date_month, na.rm = TRUE)), "\n"
)
cat("  Municipalities:", n_distinct(df$code_municip), "\n")
cat("  States:", n_distinct(df$abbrev_state), "\n")
cat("  Total observations:", format(nrow(df), big.mark = ","), "\n")
cat("  Total variables:", ncol(df), "\n\n")

# Check for any municipalities with very few observations
municip_counts <- df %>%
  group_by(code_municip) %>%
  summarise(n_obs = n(), .groups = "drop") %>%
  arrange(n_obs)

cat("  Min observations per municipality:", min(municip_counts$n_obs), "\n")
cat("  Max observations per municipality:", max(municip_counts$n_obs), "\n")
cat("  Median observations per municipality:", median(municip_counts$n_obs), "\n\n")

if (min(municip_counts$n_obs) < 12) {
  cat("⚠ Warning: Some municipalities have fewer than 12 observations\n")
  cat("  This may cause issues with 12-month lags\n")
  print(municip_counts %>% filter(n_obs < 12))
  cat("\n")
}

# Add latitude and longitude ---------------------------------------------------
cat("📍 Adding municipality centroids (lat/lon)...\n")
munis <- geobr::read_municipality(year = 2010) |>
  sf::st_transform(crs = 5880) # SIRGAS 2000 / Brazil Polyconic

centroids <- munis |>
  sf::st_centroid() |>
  sf::st_transform(crs = 4326) |> # back to WGS84 for lat/lon
  sf::st_coordinates() |>
  as.data.frame()

centroids$code_municip7 <- munis$code_muni
names(centroids) <- c("lon", "lat", "code_municip7")

df <- left_join(df, centroids, by = "code_municip7")

# ------------------------------------------------------------------------------
# Save
# ------------------------------------------------------------------------------
cat("💾 Saving analysis dataset...\n")
if (MODE == "pdl") suffix <- paste0(MODE, PDL_DEGREE) else suffix <- MODE
output_file <- file.path(
  DATA_PROCESSED,
  "panel_regression_data",
  paste0("brazil_tb_pm25_", PM25_SOURCE, "_", suffix, "_analysis_data_fast.rds")
)
saveRDS(df, output_file)
cat("✓ Saved:", format(nrow(df), big.mark = ","), "rows to", basename(output_file), "\n\n")

cat("================================================================================\n")
cat("✓ ANALYSIS DATASET READY\n")
cat("================================================================================\n\n")
