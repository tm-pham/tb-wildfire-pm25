# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Date: Oct 2025
# Title: Create wildfire PM2.5 datasets for further analysis
# Data provided by Weeberb
# ============================================================================ #
remove(list = ls())

# Intial setup -----------------------------------------------------------------
source(here::here("00_config/init.R"))

# ------------------------------------------------------------------------------
# Load daily PM2.5 wildfire data (from 2003 to 2023) in Parquet format
# Folder: <project root>/data/raw/PM25_WILDFIRE_MUNICIPALITIES

# R script: aggregate_wildfire_pm25_to_states.R
# Aggregates municipality-level daily wildfire PM2.5 to state means.
data_dir <- "data/raw/PM25_WILDFIRE_MUNICIPALITIES"

# All yearly parquet files
files <- list.files(
  data_dir,
  pattern = "^WILDFIRE_PM25_MUN_\\d{4}\\.parquet$",
  full.names = TRUE
)

stopifnot(length(files) > 0)

# Stream all files as one dataset (fast + memory efficient)
ds <- open_dataset(files, format = "parquet")

# (Optional) sanity check that required columns exist
required_cols <- c("abbrev_state","name_state","date","PM25_wildfire")
missing_cols <- setdiff(required_cols, names(ds))
if (length(missing_cols)) {
  stop(sprintf("Missing expected columns in data: %s", paste(missing_cols, collapse=", ")))
}

# ------------------------------------------------------------------------------
# CREATE SUMMARIES 
# ------------------------------------------------------------------------------
# MUNICIPALITY-LEVEL SUMMARIES -------------------------------------------------
# DAILY mean PM2.5 by municipality
# The resulting dataset will have the following columns:
# date: Date in the format: YYYY-MM-DD
# abbrev_state: State abbreviation
# name_state: Full State name
# code_municip7: Municipality code (7 digits, new version)
# name_municip: Full Municipality name
# mean_pm25: Mean PM2.5 from wildfires
# code_municip: Municipality code (6 digits, old version)
# This could take a while (since it's a large dataset)
pm25_wildfire_municip_daily <-  ds %>%
  group_by(date, abbrev_state, name_state, code_muni, name_muni) %>%
  summarise(mean_pm25 = mean(PM25_wildfire, na.rm = TRUE)) %>%
  arrange(date, code_muni) %>%
  rename(code_municip7 = code_muni, 
         name_municip = name_muni) %>%
  collect() %>% 
  mutate(code_municip = as.numeric(str_sub(code_municip7, 1, 6)))
save(pm25_wildfire_municip_daily, file = paste0(DATA_PROCESSED, "/pm25/pm25_wildfire_municip_daily.RData"))
saveRDS(pm25_wildfire_municip_daily, file = paste0(DATA_PROCESSED, "/pm25/pm25_wildfire_municip_daily.rds"))

# ------------------------------------------------------------------------------
# Weekly min, avg, max PM2.5 by municipality
pm25_wildfire_municip_weekly <- ds %>%
  collect() %>% 
  mutate(year = year(date), 
         week = isoweek(date), 
         date_week = format(as.Date(date, format = "%Y-%m-%d") - wday(as.Date(date, format = "%Y-%m-%d")) + 1, "%Y-%m-%d")) %>%
  group_by(year, week, date_week, abbrev_state, name_state, code_muni, name_muni) %>%
  collect() %>% 
  summarise(
    min_pm25 = min(PM25_wildfire, na.rm = TRUE),
    avg_pm25 = mean(PM25_wildfire, na.rm = TRUE),
    median_pm25 = median(PM25_wildfire, na.rm = TRUE),
    q90_pm25 = quantile(PM25_wildfire, 0.9, na.rm = TRUE),
    q95_pm25 = quantile(PM25_wildfire, 0.95, na.rm = TRUE),
    max_pm25 = max(PM25_wildfire, na.rm = TRUE), 
    sd_pm25 = sd(PM25_wildfire, na.rm = TRUE),
    # Number of days for which PM2.5 exceeds threshold
    days_above_35 = sum(PM25_wildfire > 35, na.rm = TRUE), 
    days_above_25 = sum(PM25_wildfire > 25, na.rm = TRUE),
    days_above_15 = sum(PM25_wildfire > 15, na.rm = TRUE)
  ) %>%
  arrange(year, week, code_muni) %>%
  mutate(code_municip = as.numeric(str_sub(code_muni, 1, 6)), 
         date_week = as.Date(date_week, format = "%Y-%m-%d")) %>% 
  rename(code_municip7 = code_muni)
# Save as RDS
saveRDS(pm25_wildfire_municip_weekly, file = paste0(DATA_PROCESSED, "/pm25/pm25_wildfire_municip_weekly.rds"))

# ------------------------------------------------------------------------------
# MONTHLY min, avg, max PM2.5 by municipality
pm25_wildfire_municip_monthly <- ds %>%
  mutate(year = year(date), 
         date_month = format(as.Date(date, format = "%Y-%m-%d"), "%Y-%m-01")) %>%
  group_by(year, date_month, abbrev_state, name_state, code_muni, name_muni) %>%
  collect() %>% 
  summarise(
    min_pm25 = min(PM25_wildfire, na.rm = TRUE),
    avg_pm25 = mean(PM25_wildfire, na.rm = TRUE),
    median_pm25 = median(PM25_wildfire, na.rm = TRUE),
    q90_pm25 = quantile(PM25_wildfire, 0.9, na.rm = TRUE),
    q95_pm25 = quantile(PM25_wildfire, 0.95, na.rm = TRUE),
    max_pm25 = max(PM25_wildfire, na.rm = TRUE), 
    sd_pm25 = sd(PM25_wildfire, na.rm = TRUE),
    # Number of days for which PM2.5 exceeds threshold
    days_above_35 = sum(PM25_wildfire > 35, na.rm = TRUE), 
    days_above_25 = sum(PM25_wildfire > 25, na.rm = TRUE),
    days_above_15 = sum(PM25_wildfire > 15, na.rm = TRUE)
  ) %>%
  arrange(year, date_month, code_muni) %>%
  mutate(code_municip = as.numeric(str_sub(code_muni, 1, 6)), 
         date_month = as.Date(date_month, format = "%Y-%m-%d")) %>% 
  rename(code_municip7 = code_muni)
# Save as RDS
saveRDS(pm25_wildfire_municip_monthly, file = paste0(DATA_PROCESSED, "/pm25/pm25_wildfire_municip_monthly.rds"))

# STATE-LEVEL SUMMARIES --------------------------------------------------------
# YEARLY mean PM2.5 by state
pm25_wildfire_state_yearly <- ds %>%
  collect() %>% 
  mutate(year = year(date)) %>%  
  group_by(year, abbrev_state, name_state) %>%
  summarise(min_pm25 = min(PM25_wildfire, na.rm = TRUE),
            avg_pm25 = mean(PM25_wildfire, na.rm = TRUE),
            median_pm25 = median(PM25_wildfire, na.rm = TRUE),
            q90_pm25 = quantile(PM25_wildfire, 0.9, na.rm = TRUE),
            q95_pm25 = quantile(PM25_wildfire, 0.95, na.rm = TRUE),
            max_pm25 = max(PM25_wildfire, na.rm = TRUE), 
            sd_pm25 = sd(PM25_wildfire, na.rm = TRUE)) %>%
  arrange(year, abbrev_state, name_state) %>%
  collect() %>% 
  mutate(abbrev_state = factor(abbrev_state, levels = abbrev_states),
         name_state = factor(name_state, levels = name_states))

write_csv(pm25_wildfire_state_yearly, paste0(DATA_PROCESSED, "/pm25/pm25_wildfire_state_yearly.csv"))
saveRDS(pm25_wildfire_state_yearly, file = paste0(DATA_PROCESSED, "/pm25/pm25_wildfire_state_yearly.rds"))

# Monthly mean PM2.5 by state
pm25_wildfire_state_monthly <- ds %>%
  mutate(year = year(date), 
         date_month = floor_date(date, unit = "month"), 
         month = month(date)) %>%
  group_by(year, month, date_month, abbrev_state, name_state) %>%
  collect() %>% 
  summarise(min_pm25 = min(PM25_wildfire, na.rm = TRUE),
            avg_pm25 = mean(PM25_wildfire, na.rm = TRUE),
            median_pm25 = median(PM25_wildfire, na.rm = TRUE),
            q90_pm25 = quantile(PM25_wildfire, 0.9, na.rm = TRUE),
            q95_pm25 = quantile(PM25_wildfire, 0.95, na.rm = TRUE),
            max_pm25 = max(PM25_wildfire, na.rm = TRUE), 
            sd_pm25 = sd(PM25_wildfire, na.rm = TRUE)) %>%
  arrange(year, month, date_month, abbrev_state, name_state) %>%
  mutate(abbrev_state = factor(abbrev_state, levels = abbrev_states),
         name_state = factor(name_state, levels = name_states))
write_csv(pm25_wildfire_state_monthly, paste0(DATA_PROCESSED, "/pm25/pm25_wildfire_state_monthly.csv"))
saveRDS(pm25_wildfire_state_monthly, file = paste0(DATA_PROCESSED, "/pm25/pm25_wildfire_state_monthly.rds"))
