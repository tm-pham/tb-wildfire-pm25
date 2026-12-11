# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Date: Nov 2025
# Title: Data preparation for climate variables
# Description: This script prepares temperature data for analysis by cleaning,
#              transforming, and merging datasets.
# ============================================================================ #
# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

# Load data --------------------------------------------------------------------
# Define data directory for temperature (and other climate variables)
data_dir <- paste0(DATA_RAW, "/CAMS_MUNICIPALITIES/")

# All yearly parquet files
files <- list.files(
  data_dir,
  pattern = "^CAMS_daily_\\d{4}\\.parquet$",
  full.names = TRUE
)

stopifnot(length(files) > 0)

# Stream all files as one dataset (fast + memory efficient)
ds <- open_dataset(files, format = "parquet")
print(ds)


# ==============================================================================
# TEMPERATURE
# ==============================================================================
# Select relevant columns and collect data for temperature
temp_data <- ds %>%
  select(CD_MUN, NM_MUN, SIGLA_UF, date, temp) %>%
  collect() %>%
  mutate(
    date = as.Date(date),
    year = year(date),
    month = month(date),
    date_month = as.Date(format(date, "%Y-%m-01")),
    day = day(date)
  ) %>%
  mutate(SIGLA_UF = factor(SIGLA_UF, levels = state_table$abbrev_state))
save(temp_data, file = "../data/climate/temperature/Brazil_temp_data_raw.RData")

# Min, Avg, Max temperate per municipality per month
temp_municip_monthly <- temp_data %>%
  group_by(CD_MUN, NM_MUN, SIGLA_UF, year, date_month) %>%
  summarise(
    min_temp = min(temp, na.rm = TRUE),
    avg_temp = mean(temp, na.rm = TRUE),
    max_temp = max(temp, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  mutate(
    code_municip = as.numeric(str_sub(CD_MUN, 1, 6)),
    CD_MUN = as.numeric(CD_MUN)
  ) %>%
  rename(
    name_municip = NM_MUN,
    abbrev_state = SIGLA_UF
  )
save(temp_municip_monthly, file = "../data/climate/temperature/Brazil_temp_data_municip_monthly.RData")

# Min, Avg, Max temperate per state per month
temp_state_monthly <- temp_data %>%
  group_by(SIGLA_UF, year, date_month) %>%
  summarise(
    min_temp = min(temp, na.rm = TRUE),
    avg_temp = mean(temp, na.rm = TRUE),
    max_temp = max(temp, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  rename(abbrev_state = SIGLA_UF)
save(temp_state_monthly, file = "../data/climate/temperature/Brazil_temp_data_state_monthly.RData")

# ==============================================================================
# Precipitation data preparation
# ==============================================================================
data_dir <- paste0(DATA_RAW, "/ERA5_MUNICIPALITIES/")

# All yearly parquet files
files <- list.files(
  data_dir,
  pattern = "^ERA5_daily_\\d{4}\\.parquet$",
  full.names = TRUE
)

stopifnot(length(files) > 0)

# Stream all files as one dataset (fast + memory efficient)
ds_eras <- open_dataset(files, format = "parquet")
print(ds_eras)

precip_data <- ds_eras %>%
  select(CD_MUN, NM_MUN, SIGLA_UF, valid_time, precip_mm_mean, precip_mm_min, precip_mm_max) %>%
  collect() %>%
  mutate(
    date = as.Date(valid_time),
    year = year(valid_time),
    month = month(valid_time),
    date_month = as.Date(format(valid_time, "%Y-%m-01")),
  ) %>%
  mutate(SIGLA_UF = factor(SIGLA_UF, levels = abbrev_states)) %>%
  rename(
    code_municip7 = CD_MUN,
    abbrev_state = SIGLA_UF
  )
saveRDS(precip_data, file = paste0(DATA_RAW, "/precipitation/Brazil_precip_data_raw.rds"))

# Min, Avg, Max precipitation per municipality per month
precip_municip_monthly <- precip_data %>%
  group_by(code_municip7, abbrev_state, year, date_month) %>%
  summarise(
    min_precip = min(precip_mm_max, na.rm = TRUE),
    avg_precip = mean(precip_mm_max, na.rm = TRUE),
    max_precip = max(precip_mm_max, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  mutate(code_municip = as.numeric(str_sub(code_municip7, 1, 6)))
saveRDS(precip_municip_monthly, file = paste0(DATA_PROCESSED, "/precipitation/Brazil_precip_data_municip_monthly.rds"))

# ==============================================================================
# RELATIVE HUMIDITY
# ==============================================================================
hum_data <- ds %>%
  select(CD_MUN, NM_MUN, SIGLA_UF, date, rh) %>%
  collect() %>%
  mutate(
    date = as.Date(date),
    year = year(date),
    month = month(date),
    date_month = as.Date(format(date, "%Y-%m-01")),
    day = day(date)
  ) %>%
  mutate(SIGLA_UF = factor(SIGLA_UF, levels = abbrev_states))
save(hum_data, file = "../data/raw/relative_humidity/Brazil_hum_data_raw.RData")
saveRDS(hum_data, file = "../data/raw/relative_humidity/Brazil_hum_data_raw.rds")

# Min, Avg, Max relative humidity per municipality per month
hum_municip_monthly <- hum_data %>%
  group_by(CD_MUN, NM_MUN, SIGLA_UF, year, date_month) %>%
  summarise(
    min_hum = min(rh, na.rm = TRUE),
    avg_hum = mean(rh, na.rm = TRUE),
    max_hum = max(rh, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  mutate(
    code_municip = as.numeric(str_sub(CD_MUN, 1, 6)),
    CD_MUN = as.numeric(CD_MUN)
  ) %>%
  rename(
    name_municip = NM_MUN,
    abbrev_state = SIGLA_UF
  )
save(hum_municip_monthly, file = "../data/processed/relative_humidity/Brazil_hum_data_municip_monthly.RData")
saveRDS(hum_municip_monthly, file = "../data/processed/relative_humidity/Brazil_hum_data_municip_monthly.rds")

# ==============================================================================
# Nitrofen Dioxide (NO2) data preparation
# ==============================================================================
no2_data <- ds %>%
  select(CD_MUN, NM_MUN, SIGLA_UF, date, no2) %>%
  collect() %>%
  mutate(
    date = as.Date(date),
    year = year(date),
    month = month(date),
    date_month = as.Date(format(date, "%Y-%m-01")),
    day = day(date)
  ) %>%
  mutate(SIGLA_UF = factor(SIGLA_UF, levels = abbrev_states))
saveRDS(no2_data, file = paste0(DATA_RAW, "/NO2/Brazil_no2_data_raw.rds"))

# NO2 monthly summaries per municipality
no2_municip_monthly <- no2_data %>%
  group_by(CD_MUN, SIGLA_UF, year, date_month) %>%
  summarise(
    min_no2 = min(no2, na.rm = TRUE),
    avg_no2 = mean(no2, na.rm = TRUE),
    max_no2 = max(no2, na.rm = TRUE),
    no2_days_above_10 = sum(no2 > 10, na.rm = TRUE),
    no2_days_above_25 = sum(no2 > 25, na.rm = TRUE),
    no2_days_above_40 = sum(no2 > 40, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  mutate(
    code_municip = as.numeric(str_sub(CD_MUN, 1, 6)),
    CD_MUN = as.numeric(CD_MUN)
  ) %>%
  rename(
    code_municip7 = CD_MUN,
    abbrev_state = SIGLA_UF
  )
saveRDS(no2_municip_monthly, file = paste0(DATA_PROCESSED, "/NO2/Brazil_no2_data_municip_monthly.rds"))

# NO2 monthly summaries per state
no2_state_monthly <- no2_data %>%
  group_by(SIGLA_UF, year, date_month) %>%
  summarise(
    min_no2 = min(no2, na.rm = TRUE),
    avg_no2 = mean(no2, na.rm = TRUE),
    max_no2 = max(no2, na.rm = TRUE),
    no2_days_above_10 = sum(no2 > 10, na.rm = TRUE),
    no2_days_above_25 = sum(no2 > 25, na.rm = TRUE),
    no2_days_above_40 = sum(no2 > 40, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  rename(abbrev_state = SIGLA_UF)
saveRDS(no2_state_monthly, file = paste0(DATA_PROCESSED, "/NO2/Brazil_no2_data_state_monthly.rds"))

# NO2 yearly summaries per state (for faster GIF creation)
no2_state_yearly <- no2_data %>%
  group_by(SIGLA_UF, year) %>%
  summarise(
    min_no2 = min(no2, na.rm = TRUE),
    avg_no2 = mean(no2, na.rm = TRUE),
    max_no2 = max(no2, na.rm = TRUE),
    no2_days_above_10 = sum(no2 > 10, na.rm = TRUE),
    no2_days_above_25 = sum(no2 > 25, na.rm = TRUE),
    no2_days_above_40 = sum(no2 > 40, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  rename(abbrev_state = SIGLA_UF) %>%
  # Create a date column for the middle of each year for visualization
  mutate(date_year = as.Date(paste0(year, "-07-01")))
saveRDS(no2_state_yearly, file = paste0(DATA_PROCESSED, "/NO2/Brazil_no2_data_state_yearly.rds"))

# NO2 yearly summaries per municipality (for faster GIF creation)
no2_municip_yearly <- no2_data %>%
  group_by(CD_MUN, NM_MUN, SIGLA_UF, year) %>%
  summarise(
    min_no2 = min(no2, na.rm = TRUE),
    avg_no2 = mean(no2, na.rm = TRUE),
    max_no2 = max(no2, na.rm = TRUE),
    no2_days_above_10 = sum(no2 > 10, na.rm = TRUE),
    no2_days_above_25 = sum(no2 > 25, na.rm = TRUE),
    no2_days_above_40 = sum(no2 > 40, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  mutate(
    code_municip = as.numeric(str_sub(CD_MUN, 1, 6)),
    CD_MUN = as.numeric(CD_MUN),
    # Create a date column for the middle of each year for visualization
    date_year = as.Date(paste0(year, "-07-01"))
  ) %>%
  rename(
    code_municip7 = CD_MUN,
    name_municip = NM_MUN,
    abbrev_state = SIGLA_UF
  )
saveRDS(no2_municip_yearly, file = paste0(DATA_PROCESSED, "/NO2/Brazil_no2_data_municip_yearly.rds"))

# ==============================================================================
# Carbon Monoxide (CO) data preparation
# ==============================================================================
co_data <- ds %>%
  select(CD_MUN, NM_MUN, SIGLA_UF, date, co) %>%
  collect() %>%
  mutate(
    date = as.Date(date),
    year = year(date),
    month = month(date),
    date_month = as.Date(format(date, "%Y-%m-01")),
    day = day(date)
  ) %>%
  mutate(SIGLA_UF = factor(SIGLA_UF, levels = abbrev_states))
saveRDS(co_data, file = paste0(DATA_RAW, "/CO/Brazil_co_data_raw.rds"))

# CO monthly summaries per municipality
co_municip_monthly <- co_data %>%
  group_by(CD_MUN, SIGLA_UF, year, date_month) %>%
  summarise(
    min_co = min(co, na.rm = TRUE),
    avg_co = mean(co, na.rm = TRUE),
    max_co = max(co, na.rm = TRUE),
    co_days_above_4 = sum(co > 4, na.rm = TRUE),
    co_days_above_10 = sum(co > 10, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  mutate(
    code_municip = as.numeric(str_sub(CD_MUN, 1, 6)),
    CD_MUN = as.numeric(CD_MUN)
  ) %>%
  rename(
    code_municip7 = CD_MUN,
    abbrev_state = SIGLA_UF
  )
saveRDS(co_municip_monthly, file = paste0(DATA_PROCESSED, "/CO/Brazil_co_data_municip_monthly.rds"))

# ==============================================================================
# Ozone (O3) data preparation
# ==============================================================================
go3_data <- ds %>%
  select(CD_MUN, NM_MUN, SIGLA_UF, date, go3) %>%
  collect() %>%
  mutate(
    date = as.Date(date),
    year = year(date),
    month = month(date),
    date_month = as.Date(format(date, "%Y-%m-01")),
    day = day(date)
  ) %>%
  mutate(SIGLA_UF = factor(SIGLA_UF, levels = abbrev_states))
saveRDS(go3_data, file = paste0(DATA_RAW, "/O3/Brazil_go3_gasPhaseO3_data_raw.rds"))

go3_municip_monthly <- go3_data %>%
  group_by(CD_MUN, SIGLA_UF, year, date_month) %>%
  summarise(
    min_go3 = min(go3, na.rm = TRUE),
    avg_go3 = mean(go3, na.rm = TRUE),
    max_go3 = max(go3, na.rm = TRUE),
    sd_go3 = sd(go3, na.rm = TRUE), 
    q90_go3 = quantile(go3, 0.9, na.rm = TRUE),
    q95_go3 = quantile(go3, 0.95, na.rm = TRUE),
    go3_days_above_60 = sum(go3 > 60, na.rm = TRUE),
    go3_days_above_80 = sum(go3 > 80, na.rm = TRUE),
    go3_days_above_100 = sum(go3 > 100, na.rm = TRUE),
    go3_days_above_120 = sum(go3 > 120, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  mutate(
    code_municip = as.numeric(str_sub(CD_MUN, 1, 6)),
    CD_MUN = as.numeric(CD_MUN)
  ) %>%
  rename(
    code_municip7 = CD_MUN,
    abbrev_state = SIGLA_UF
  )
saveRDS(go3_municip_monthly, file = paste0(DATA_PROCESSED, "/O3/Brazil_go3_data_municip_monthly.rds"))

# End of script ----------------------------------------------------------------
