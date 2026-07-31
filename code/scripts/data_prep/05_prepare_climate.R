# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Municipality-month temperature, precipitation and NO2
# ---------------------------------------------------------------------------- #
# Description:
# Aggregates the municipality-level daily climate and air-quality series to
# municipality-month. Only the three variables the manuscript models use are
# built here: temperature and precipitation (Stage B adjustment) and NO2
# (Stage C co-pollutant adjustment, and the NO2 row of Table 1).
#
# The upstream daily files are already municipality-level: the grid-to-polygon
# zonal extraction is done outside R when the reanalysis is downloaded, so this
# script is a temporal aggregation only.
#
# Data sources: ERA5-Land (temperature, precipitation) and CAMS EAC4 (NO2).
#
# Input:  {DATA_RAW}/CAMS_MUNICIPALITIES/CAMS_daily_{YEAR}.parquet
#           columns CD_MUN, NM_MUN, SIGLA_UF, date, temp, no2
#         {DATA_RAW}/ERA5_MUNICIPALITIES/ERA5_daily_{YEAR}.parquet
#           columns CD_MUN, NM_MUN, SIGLA_UF, valid_time, precip_mm_max
#
# Output: {DATA_PROCESSED}/temperature/Brazil_temp_data_municip_monthly.rds
#         {DATA_PROCESSED}/precipitation/Brazil_precip_data_municip_monthly.rds
#         {DATA_PROCESSED}/NO2/Brazil_no2_data_municip_monthly.rds
# ============================================================================ #

source(here::here("code", "config", "init.R"))

CAMS_DIR <- file.path(DATA_RAW, "CAMS_MUNICIPALITIES")
ERA5_DIR <- file.path(DATA_RAW, "ERA5_MUNICIPALITIES")

for (d in c("temperature", "precipitation", "NO2")) {
    dir.create(file.path(DATA_PROCESSED, d), recursive = TRUE,
               showWarnings = FALSE)
}

# --- Temperature and NO2 (CAMS) ----------------------------------------------

cams_files <- list.files(CAMS_DIR, pattern = "^CAMS_daily_\\d{4}\\.parquet$",
                         full.names = TRUE)
stopifnot(length(cams_files) > 0)

ds_cams <- arrow::open_dataset(cams_files, format = "parquet")

cat("Aggregating temperature...\n")
temp_municip_monthly <- ds_cams %>%
    dplyr::select(CD_MUN, NM_MUN, SIGLA_UF, date, temp) %>%
    dplyr::collect() %>%
    mutate(
        date       = as.Date(date),
        year       = lubridate::year(date),
        date_month = as.Date(format(date, "%Y-%m-01"))
    ) %>%
    group_by(CD_MUN, NM_MUN, SIGLA_UF, year, date_month) %>%
    summarise(
        min_temp = min(temp, na.rm = TRUE),
        avg_temp = mean(temp, na.rm = TRUE),
        max_temp = max(temp, na.rm = TRUE),
        .groups  = "drop"
    ) %>%
    mutate(
        code_municip  = as.numeric(stringr::str_sub(CD_MUN, 1, 6)),
        code_municip7 = as.numeric(CD_MUN)
    ) %>%
    rename(name_municip = NM_MUN, abbrev_state = SIGLA_UF) %>%
    dplyr::select(code_municip, code_municip7, name_municip, abbrev_state,
                  year, date_month, min_temp, avg_temp, max_temp)

saveRDS(temp_municip_monthly,
        file.path(DATA_PROCESSED, "temperature",
                  "Brazil_temp_data_municip_monthly.rds"))

cat("Aggregating NO2...\n")
# Exceedance-day counts mirror the PM2.5 construction so Stage C uses the same
# exposure form. 25 ug/m3 is the WHO 2021 24-hour guideline.
no2_municip_monthly <- ds_cams %>%
    dplyr::select(CD_MUN, SIGLA_UF, date, no2) %>%
    dplyr::collect() %>%
    mutate(
        date       = as.Date(date),
        year       = lubridate::year(date),
        date_month = as.Date(format(date, "%Y-%m-01"))
    ) %>%
    group_by(CD_MUN, SIGLA_UF, year, date_month) %>%
    summarise(
        avg_no2           = mean(no2, na.rm = TRUE),
        no2_days_above_25 = sum(no2 > 25, na.rm = TRUE),
        no2_days_above_40 = sum(no2 > 40, na.rm = TRUE),
        .groups           = "drop"
    ) %>%
    mutate(
        code_municip  = as.numeric(stringr::str_sub(CD_MUN, 1, 6)),
        code_municip7 = as.numeric(CD_MUN)
    ) %>%
    rename(abbrev_state = SIGLA_UF) %>%
    dplyr::select(code_municip, code_municip7, abbrev_state, year, date_month,
                  avg_no2, no2_days_above_25, no2_days_above_40)

saveRDS(no2_municip_monthly,
        file.path(DATA_PROCESSED, "NO2", "Brazil_no2_data_municip_monthly.rds"))

# --- Precipitation (ERA5-Land) -----------------------------------------------

era5_files <- list.files(ERA5_DIR, pattern = "^ERA5_daily_\\d{4}\\.parquet$",
                         full.names = TRUE)
stopifnot(length(era5_files) > 0)

cat("Aggregating precipitation...\n")
# avg_precip is the monthly mean of the daily maximum, matching the upstream
# ERA5 aggregation. It is reported at that definition rather than relabelled
# as a monthly total.
precip_municip_monthly <- arrow::open_dataset(era5_files, format = "parquet") %>%
    dplyr::select(CD_MUN, SIGLA_UF, valid_time, precip_mm_max) %>%
    dplyr::collect() %>%
    mutate(
        year       = lubridate::year(valid_time),
        date_month = as.Date(format(valid_time, "%Y-%m-01"))
    ) %>%
    group_by(CD_MUN, SIGLA_UF, year, date_month) %>%
    summarise(
        min_precip = min(precip_mm_max, na.rm = TRUE),
        avg_precip = mean(precip_mm_max, na.rm = TRUE),
        max_precip = max(precip_mm_max, na.rm = TRUE),
        .groups    = "drop"
    ) %>%
    mutate(
        code_municip  = as.numeric(stringr::str_sub(CD_MUN, 1, 6)),
        code_municip7 = as.numeric(CD_MUN)
    ) %>%
    rename(abbrev_state = SIGLA_UF) %>%
    dplyr::select(code_municip, code_municip7, abbrev_state, year, date_month,
                  min_precip, avg_precip, max_precip)

saveRDS(precip_municip_monthly,
        file.path(DATA_PROCESSED, "precipitation",
                  "Brazil_precip_data_municip_monthly.rds"))

cat(sprintf("\nTemperature rows:   %s\n",
            format(nrow(temp_municip_monthly), big.mark = ",")))
cat(sprintf("NO2 rows:           %s\n",
            format(nrow(no2_municip_monthly), big.mark = ",")))
cat(sprintf("Precipitation rows: %s\n",
            format(nrow(precip_municip_monthly), big.mark = ",")))
