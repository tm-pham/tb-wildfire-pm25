# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Municipality-level wildfire-related PM2.5 from the GFED4.1s product
# ---------------------------------------------------------------------------- #
# Description:
# Reads the Brazil-cropped daily fire-sourced PM2.5 NetCDF grids (0.25 degree),
# computes area-weighted zonal means per municipality with exactextractr, and
# aggregates to municipality-month, including the exceedance-day counts that
# define the exposure.
#
# The daily area-weighted mean is the municipality's daily value; an
# "exceedance day" is a day whose municipality mean exceeds the threshold.
#
# Data source: Hu et al. 2025, Earth Syst. Sci. Data,
#   https://doi.org/10.5194/essd-17-3741-2025
#   GFED4.1s product: https://doi.org/10.5281/zenodo.15493914
#
# Input:  {DATA_RAW}/GFED_fire_sourced_PM2.5/Brazil/brazil_firepm25_{YEAR}.nc
# Output: {DATA_PROCESSED}/GFED_pm25/fire_pm25_monthly_municipality.rds
#         (and the daily table as parquet)
#
# Runtime is on the order of an hour and is dominated by exact_extract over
# 5,570 polygons x ~365 daily layers x 24 years.
#
# Dependencies: terra, sf, geobr, exactextractr, data.table, arrow
# ============================================================================ #

source(here::here("code", "config", "init.R"))

suppressPackageStartupMessages({
    library(terra)
    library(exactextractr)
})

NC_DIR     <- file.path(DATA_RAW, "GFED_fire_sourced_PM2.5", "Brazil")
OUTPUT_DIR <- file.path(DATA_PROCESSED, "GFED_pm25")
START_YEAR <- 2000
END_YEAR   <- 2023
MUNI_YEAR  <- 2010   # census year for municipality boundaries

THRESHOLDS <- c(15, 25, 35)   # ug/m3

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(NC_DIR))

# --- 1. Municipality boundaries ----------------------------------------------

cat("Loading municipality boundaries (year =", MUNI_YEAR, ")...\n")
munis <- geobr::read_municipality(year = MUNI_YEAR, simplified = FALSE,
                                  showProgress = FALSE)
munis <- sf::st_transform(munis, crs = 4326)   # match the NetCDF grid
cat("  Municipalities loaded:", nrow(munis), "\n\n")

# --- 2. One year at a time ---------------------------------------------------

process_year <- function(year, munis, nc_dir) {
    nc_file <- file.path(nc_dir, sprintf("brazil_firepm25_%d.nc", year))
    if (!file.exists(nc_file)) {
        warning("File not found: ", nc_file)
        return(NULL)
    }

    cat(sprintf("[%d] Reading %s... ", year, basename(nc_file)))
    r <- rast(nc_file)
    n_layers <- nlyr(r)

    # The time axis is stored as a string, so rebuild it from the year.
    dates <- seq(as.Date(paste0(year, "-01-01")), by = "day",
                 length.out = n_layers)
    time(r) <- dates

    expected_days <- as.integer(as.Date(paste0(year, "-12-31")) -
                                as.Date(paste0(year, "-01-01")) + 1)
    if (n_layers != expected_days) {
        warning(sprintf("[%d] Expected %d layers but found %d",
                        year, expected_days, n_layers))
    }

    cat(sprintf("%d daily layers. Extracting... ", n_layers))

    # Area-weighted mean over the grid cells intersecting each municipality.
    daily_mean <- exact_extract(r, munis, fun = "mean", progress = FALSE)

    dt_mean <- data.table::as.data.table(daily_mean)
    dt_mean[, code_muni := munis$code_muni]

    mean_long <- data.table::melt(
        dt_mean, id.vars = "code_muni",
        variable.name = "layer", value.name = "fire_pm25_mean"
    )
    # Column names are "mean.lyr.1" or "mean.V1" depending on the terra version.
    mean_long[, layer_idx := as.integer(gsub("^[a-z]+\\.(lyr\\.|V)", "",
                                             as.character(layer)))]
    mean_long[, date := dates[layer_idx]]

    cat("done\n")
    mean_long[, .(code_muni, date, fire_pm25_mean)]
}

cat("================================================================\n")
cat("Extracting GFED fire PM2.5 per municipality\n")
cat("================================================================\n\n")

all_daily <- data.table::rbindlist(
    lapply(START_YEAR:END_YEAR, process_year, munis = munis, nc_dir = NC_DIR),
    use.names = TRUE
)

cat(sprintf("\nDaily: %s rows, %d municipalities, %d dates\n",
            format(nrow(all_daily), big.mark = ","),
            data.table::uniqueN(all_daily$code_muni),
            data.table::uniqueN(all_daily$date)))

# --- 3. Monthly aggregation --------------------------------------------------

cat("\nAggregating to municipality-month...\n")

all_daily[, year_month := format(date, "%Y-%m")]

monthly <- all_daily[, {
    pm <- fire_pm25_mean
    valid <- !is.na(pm)
    pm_valid <- pm[valid]
    .(
        fire_pm25_month_mean = mean(pm_valid),
        fire_pm25_month_q90  = as.numeric(quantile(pm_valid, 0.90)),
        fire_pm25_month_sd   = sd(pm_valid),
        fire_exceed_15 = sum(pm_valid > THRESHOLDS[1]),
        fire_exceed_25 = sum(pm_valid > THRESHOLDS[2]),
        fire_exceed_35 = sum(pm_valid > THRESHOLDS[3]),
        n_days       = sum(valid),
        n_days_month = .N
    )
}, by = .(code_muni, year_month)]

monthly[, `:=`(
    year  = as.integer(substr(year_month, 1, 4)),
    month = as.integer(substr(year_month, 6, 7))
)]

cat(sprintf("Monthly: %s rows\n", format(nrow(monthly), big.mark = ",")))

# --- 4. Save -----------------------------------------------------------------

arrow::write_parquet(all_daily,
    file.path(OUTPUT_DIR, "fire_pm25_daily_municipality.parquet"))
saveRDS(monthly, file.path(OUTPUT_DIR, "fire_pm25_monthly_municipality.rds"))

# Same monthly numbers under the days_above_{threshold} naming, with the state
# labels attached. This is what Figure 2 panel A reads; the panel build reads
# the file above.
state_lookup <- munis %>%
    sf::st_drop_geometry() %>%
    dplyr::select(code_muni, abbrev_state, name_state) %>%
    dplyr::mutate(code_muni = as.numeric(code_muni))

pm25_gfed_municip_monthly <- monthly %>%
    dplyr::mutate(
        code_municip7 = as.numeric(code_muni),
        date_month    = as.Date(paste0(year_month, "-01"))
    ) %>%
    dplyr::left_join(state_lookup, by = c("code_muni" = "code_muni")) %>%
    dplyr::transmute(
        abbrev_state, name_state, code_municip7, date_month, year, month,
        avg_pm25      = fire_pm25_month_mean,
        q90_pm25      = fire_pm25_month_q90,
        sd_pm25       = fire_pm25_month_sd,
        days_above_15 = fire_exceed_15,
        days_above_25 = fire_exceed_25,
        days_above_35 = fire_exceed_35,
        n_days, n_days_month
    ) %>%
    dplyr::arrange(year, date_month, code_municip7)

saveRDS(pm25_gfed_municip_monthly,
        file.path(OUTPUT_DIR, "pm25_gfed_municip_monthly.rds"))

cat("\nSaved to", OUTPUT_DIR, "\n")
cat(sprintf("  Mean monthly fire PM2.5: %.3f ug/m3\n",
            mean(monthly$fire_pm25_month_mean, na.rm = TRUE)))
cat(sprintf("  Municipality-months with >=1 day above 25: %.2f%%\n",
            100 * mean(monthly$fire_exceed_25 > 0, na.rm = TRUE)))
