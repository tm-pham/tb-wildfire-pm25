# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2025-11-14
# Title: Configuration file
# ---------------------------------------------------------------------------- #
# Description:
# Global settings, paths, constants, outcome variable name, cluster variable
# ============================================================================ #
# Project paths ----------------------------------------------------------------
# CHPC jobs set TB_PROJECT_ROOT (code + input data, home) and TB_OUTPUT_ROOT
# (results, scratch); locally both default to the Mac project folder.
PROJECT_ROOT <- Sys.getenv("TB_PROJECT_ROOT", normalizePath(file.path(here::here(), "..")))
OUTPUT_ROOT <- Sys.getenv("TB_OUTPUT_ROOT", PROJECT_ROOT)
DATA_RAW <- file.path(PROJECT_ROOT, "data/raw")
DATA_PROCESSED <- file.path(PROJECT_ROOT, "data/processed")
RESULTS <- file.path(OUTPUT_ROOT, "results")
OUTPUT <- file.path(OUTPUT_ROOT, "output")
FIGURES <- file.path(OUTPUT_ROOT, "output/figures")
TABLES <- file.path(OUTPUT_ROOT, "output/tables")
PANEL_RESULTS <- file.path(OUTPUT_ROOT, "output/models/panel_regression")
PANEL_SUMMARIES <- file.path(OUTPUT_ROOT, "output/summaries/panel_regression")

setwd(PROJECT_ROOT)

# Data set names ---------------------------------------------------------------
TB_DATA <- file.path(DATA_RAW, "TB_data/TB_2001_2024.rds")
TB_suffix <- "2001_2024"

# TB case definition: SINAN type of entry (TRATAMENTO) codes counted in the
# outcome -- new and relapse cases (WHO "new and relapse" notifications).
#   Included:     1 = new case, 2 = relapse
#   Excluded: 3 = re-entry after loss to follow-up (resumed treatment of an
#                 episode already notified; timing reflects return to care)
#             4 = unknown entry type
#             5 = transfer (second notification of a patient already notified;
#                 carries the original diagnosis date -> double count)
#             6 = post-mortem diagnosis (coded only from SINAN v5, ~2013 on;
#                 death-triggered record)
#             0 / 9 = invalid codes
TB_ENTRY_TYPES <- c("1", "2")

# Created in 02_data_processing/02_create_panel_regression_TB_pm25_data.R
# REGRESSION_DATA <- "brazil_tb_pm25_wildfire_analysis_data.rds"
# REGRESSION_DATA <- "brazil_tb_pm25_wildfire_collapsed_analysis_data.rds"


# PM2.5 data source selection (now done in 02_prepare_panel_TB_pm25_data.R and 02_create_panel_both_pm25_sources.R)
# Options: "wildfire", "total", or "GFED_fire"
# Set via: Sys.setenv(PM25_SOURCE = "total") before sourcing, or will default to "wildfire"
PM25_SOURCE <- Sys.getenv("PM25_SOURCE", unset = "GFED_fire")

if (PM25_SOURCE == "wildfire") {
  REGRESSION_DATA <- "brazil_tb_pm25_wildfire_collapsed_analysis_data.rds"
} else if (PM25_SOURCE == "total") {
  REGRESSION_DATA <- "brazil_tb_pm25_total_collapsed_analysis_data.rds"
} else if (PM25_SOURCE == "GFED_fire") {
  REGRESSION_DATA <- "brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds"
} else {
  stop("Invalid PM25_SOURCE. Choose 'wildfire', 'total', or 'GFED_fire'.")
}


# Population data files
POPULATION_STATE_DATA <- "brazil_states_population_2001_2025.rds"
POPULATION_MUNICIP_DATA <- "brazil_municip_population_2001_2025.rds"

# AIDS rates
AIDS_RATE_DATA <- "/aids/Brazil_state_aids_rate_yearly.rds"

# GeneXpert data from TB data
GENEXPERT_DATA <- "/diagnostic_test/TB_data_prop_geneXpert_per_muni_year.rds"

# Variable definitions ---------------------------------------------------------
POLLUTANT_VARS <- c("pm25", "no2", "go3", "co")
CLIMATE_VARS <- c("temp", "precip") 
                  # "humidity")

STANDARD_THRESHOLDS <- list(
  pm25 = c(15, 25, 35), # WHO guideline, interim targets
  no2 = c(10, 25, 40), # WHO 24-hour, annual guidelines
  go3 = c(80, 100, 120), # WHO 8-hour guideline, EU standard
  co = c(4, 10) # WHO 24-hour guideline (mg/m³)
)

# MODE for lags ----------------------------------------------------------------
# Can choose from c("collapsed", "distributed", "pdl")
# MODE <- "pdl"
MODE <- "collapsed"
PDL_DEGREE <- 3 # Degree of polynomial for PDL mode


# Analysis parameters ----------------------------------------------------------
PRIMARY_LAG_MONTHS <- 12 # Based on TB incubation period
PRIMARY_PM25_THRESHOLD <- 25 # μg/m³ (WHO interim target)
PRIMARY_NO2_THRESHOLD <- 25 # μg/m³  (WHO 2021 24-hour guideline)
PRIMARY_CO_THRESHOLD <- 4

# Maximum lag months to consider for meteorological variables
MAX_PM25_LAG_MONTHS <- MAX_TEMP_LAG_MONTHS <- MAX_HUM_LAG_MONTHS <- MAX_PRECIP_LAG_MONTHS <- 24

# Sensitivity analysis parameters ----------------------------------------------
# PM2.5 lag months and thresholds for sensitivity analyses
PM25_LAG_MONTHS <- c(3, 6, 9, 12, 15, 18, 24)
TEST_PM25_THRESHOLDS <- c(15, 25, 35)

# NO2 lag months and thresholds
NO2_LAG_MONTHS <- c(3, 6, 9, 12, 15, 18, 24)
TEST_NO2_THRESHOLDS <- c(10, 25, 40)

# CO lag months and thresholds
CO_LAG_MONTHS <- c(3, 6, 9, 12, 15, 18, 24)
TEST_CO_THRESHOLDS <- c(4, 10)

# GO3 lag months and thresholds
GO3_LAG_MONTHS <- c(3, 6, 9, 12, 15, 18, 24)
TEST_GO3_THRESHOLDS <- c(60, 80, 100, 120)

# Specifications for pollutants -------------------------------------------------
pollutant_specs <- list(
  PM25 = list(
    type = "PM2.5", var_name = "days_above_",
    thresholds = TEST_PM25_THRESHOLDS, lag_months = PM25_LAG_MONTHS
  ),
  NO2 = list(
    type = "NO2", var_name = "no2_days_above_",
    thresholds = TEST_NO2_THRESHOLDS, lag_months = NO2_LAG_MONTHS
  ),
  CO = list(
    type = "CO", var_name = "co_days_above_",
    thresholds = TEST_CO_THRESHOLDS, lag_months = CO_LAG_MONTHS
  ),
  GO3 = list(
    type = "GO3", var_name = "go3_days_above_",
    thresholds = c(60, 80, 100, 120), lag_months = GO3_LAG_MONTHS
  )
)

pollutant_specs_distributed <- list(
  PM25 = list(
    type = "PM2.5", var_name = "days_above_",
    thresholds = TEST_PM25_THRESHOLDS, lag_months = 1:MAX_PM25_LAG_MONTHS
  ),
  NO2 = list(
    type = "NO2", var_name = "no2_days_above_",
    thresholds = TEST_NO2_THRESHOLDS, lag_months = 1:MAX_PM25_LAG_MONTHS
  ),
  CO = list(
    type = "CO", var_name = "co_days_above_",
    thresholds = TEST_CO_THRESHOLDS, lag_months = 1:MAX_PM25_LAG_MONTHS
  ),
  GO3 = list(
    type = "GO3", var_name = "go3_days_above_",
    thresholds = c(60, 80, 100, 120), lag_months = 1:MAX_PM25_LAG_MONTHS
  )
)

# Lead (future) exposure specs — for negative exposure sensitivity analysis
# Uses same thresholds as main specs; lead windows match collapsed lag windows
pollutant_specs_leads <- list(
  PM25 = list(
    type = "PM2.5", var_name = "days_above_",
    thresholds = TEST_PM25_THRESHOLDS, lag_months = c(3, 6, 9, 12, 15, 18, 24)
  )
)

# Lead (future) dose metric specs — for negative exposure sensitivity analysis
dose_specs_leads <- list(
  PM25      = list(var = "avg_pm25", lag_periods = c(3, 6, 9, 12, 15, 18, 24))
  # PM25_q90  = list(var = "q90_pm25", lag_periods = c(3, 6, 9, 12, 15, 18, 24))
  # PM25_sd   = list(var = "sd_pm25", lag_periods = c(3, 6, 9, 12, 15, 18))
)

# Continuous exposure variable specifications ----------------------------------
dose_specs <- list(
  PM25 = list(var = "avg_pm25", lag_periods = seq(1, 24, by = 1)),
  PM25_q90 = list(var = "q90_pm25", lag_periods = seq(1, 24, by = 1)),
  # PM25_sd = list(var = "sd_pm25", lag_periods = seq(1, 24, by = 1)),
  NO2 = list(var = "avg_no2", lag_periods = seq(1, 24, by = 1)),
  CO = list(var = "avg_co", lag_periods = seq(1, 24, by = 1)),
  GO3 = list(var = "avg_go3", lag_periods = seq(1, 24, by = 1)),
  TEMP = list(var = "avg_temp", lag_periods = seq(1, 24, by = 1)),
  # HUM = list(var = "avg_hum", lag_periods = seq(1, 24, by = 1)),
  PRECIP = list(var = "avg_precip", lag_periods = seq(1, 24, by = 1))
)

# Collapsed lag specifications -------------------------------------------------
# Define lag ranges and metrics to apply over those ranges
# Each specification creates variables like: {var}_{metric}_lag{start}_{end}mo
# Example: max_pm25_mean_lag1_3mo (mean of PM2.5 over lags 1-3)
collapsed_lag_specs <- list(
  list(lag_start = 1, lag_end = 3, metrics = c("mean", "q90")),
  list(lag_start = 4, lag_end = 6, metrics = c("mean", "q90")),
  list(lag_start = 7, lag_end = 9, metrics = c("mean", "q90")),
  list(lag_start = 10, lag_end = 12, metrics = c("mean", "q90")),
  list(lag_start = 13, lag_end = 15, metrics = c("mean", "q90")),
  list(lag_start = 16, lag_end = 18, metrics = c("mean", "q90")),
  list(lag_start = 19, lag_end = 24, metrics = c("mean", "q90")),
  list(lag_start = 1, lag_end = 6, metrics = c("mean", "q90")),
  list(lag_start = 1, lag_end = 9, metrics = c("mean", "q90")),
  list(lag_start = 1, lag_end = 12, metrics = c("mean", "q90")),
  list(lag_start = 1, lag_end = 15, metrics = c("mean", "q90")),
  list(lag_start = 1, lag_end = 18, metrics = c("mean", "q90")), 
  list(lag_start = 1, lag_end = 24, metrics = c("mean", "q90"))
)

# Variables to apply collapsed lags to
collapsed_lag_vars <- c(
  "avg_pm25",
  "q90_pm25",
  # "sd_pm25",
  "avg_no2", "avg_co", "avg_go3",
  "avg_temp", "avg_precip" #, "avg_hum"
)

# Regression model parameters ---------------------------------------------------
# Date range for regression analysis
START_DATE <- as.Date("2003-01-01")
END_DATE <- as.Date("2023-12-31")

# Date range for analysis data used in data processing scripts
DATA_START_DATE <- as.Date("2003-01-01")
DATA_END_DATE <- as.Date("2024-12-31")

# Statistical parameters
ALPHA <- 0.05
N_BOOTSTRAP <- 1000
RANDOM_SEED <- 12345

# Outcome variable
OUTCOME_VAR <- "total_cases"

# Fixed effects specification
FE_SPEC <- "code_municip + state_year + state_month"

# Clustering
CLUSTER_VAR <- "code_municip"

# Time variable for Newey-West
TIME_VAR <- "year_month"

# Temperature variable
TEMP_VAR <- ""

# Precipitation variable
PRECIP_VAR <- " + splines::ns(precip_lag12, df = 3)"

# NO2 variable
NO2_VAR <- ""

# CO variable
CO_VAR <- ""

# Additional covariates
ADDITIONAL_COVARIATES <- c(" + prop_geneXpert")


# Output settings --------------------------------------------------------------
# Output settings
FIGURE_DPI <- 300
FIGURE_WIDTH <- 8
FIGURE_HEIGHT <- 6

# Color palette for plots ------------------------------------------------------
COLOR_PRIMARY <- "#D12E6CFF"
COLOR_SECONDARY <- "#F4BCB9FF"
COLOR_TERCILES <- c("#2BAA92FF", "#2F191BFF", "#D32934FF")
COLOR_NEUTRAL <- "#5E5E5EFF" # neutral dark gray
COLOR_HIGHLIGHT <- "#2BAA92FF" # teal-green accent
