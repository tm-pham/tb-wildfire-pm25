# ==============================================================================
# Project: TB air pollution
# Title: Extract municipality-level fire PM2.5 from QFED NetCDF
# Description:
#   Reads Brazil-cropped QFED fire PM2.5 NetCDF files (daily, assumed 0.25°),
#   computes area-weighted zonal statistics per municipality, and produces:
#     1. Daily dataset:  code_muni × date with mean, min, max PM2.5
#     2. Monthly dataset: code_muni × year-month with mean, q90, q95,
#        exceedance days, and other summary statistics
#
# This is the QFED counterpart of 02_extract_muni_gfed_fire_pm25.R. The output
# column names are identical so that downstream panel-creation and plotting
# scripts need only swap the input directory.
#
# Input:  brazil_qfed_firepm25_{YEAR}.nc (from extract_brazil_qfed_pm25.sh)
#         — or whatever naming scheme ends up in the Brazil/ subfolder.
# Output: fire_pm25_daily_municipality.parquet
#         fire_pm25_monthly_municipality.parquet
#         fire_pm25_monthly_municipality.rds
#
# Dependencies: terra, sf, geobr, exactextractr, data.table, arrow
# ==============================================================================

library(terra)
library(sf)
library(geobr)
library(exactextractr)
library(data.table)
library(arrow)

# --- Configuration -----------------------------------------------------------

NC_DIR <- file.path(normalizePath(file.path(here::here(), "..")), "data/raw/QFED_fire_sourced_PM2.5/Brazil")
OUTPUT_DIR <- file.path(normalizePath(file.path(here::here(), "..")), "data/processed/QFED_pm25")
START_YEAR <- 2001
END_YEAR <- 2023
MUNI_YEAR <- 2010 # Census year for municipality boundaries

# Filename pattern — {YEAR} is replaced with each calendar year.
# Adjust to match the files actually produced by the shell script / unzip.
NC_FILENAME_PATTERN <- "brazil_qfed_firepm25_{YEAR}.nc"

# Exceedance thresholds (µg/m³) — fire-source PM2.5
THRESHOLDS <- c(15, 25, 35)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# --- 1. Load municipality shapefile ------------------------------------------

cat("Loading municipality boundaries (year =", MUNI_YEAR, ")...\n")
munis <- read_municipality(year = MUNI_YEAR, simplified = FALSE, showProgress = FALSE)
munis <- st_transform(munis, crs = 4326) # WGS84 to match NetCDF

cat("  Municipalities loaded:", nrow(munis), "\n\n")

# --- 2. Helper: process one year ---------------------------------------------

process_year <- function(year, munis, nc_dir) {
  nc_file <- file.path(nc_dir, sub("\\{YEAR\\}", year, NC_FILENAME_PATTERN))

  if (!file.exists(nc_file)) {
    warning("File not found: ", nc_file)
    return(NULL)
  }

  cat(sprintf("[%d] Reading %s... ", year, basename(nc_file)))
  t0 <- Sys.time()

  r <- rast(nc_file)
  n_layers <- nlyr(r)

  # Reconstruct dates (time axis in GFED/QFED fire PM2.5 is stored as string,
  # so we rebuild from layer count).
  dates <- seq(as.Date(paste0(year, "-01-01")), by = "day", length.out = n_layers)
  time(r) <- dates

  # Sanity check: layer count should match days in year
  expected_days <- as.integer(as.Date(paste0(year, "-12-31")) -
    as.Date(paste0(year, "-01-01")) + 1)
  if (n_layers != expected_days) {
    warning(sprintf("[%d] Expected %d layers but found %d", year, expected_days, n_layers))
  }

  cat(sprintf("%d daily layers. Extracting... ", n_layers))

  # --- Area-weighted extraction per municipality ---
  daily_mean <- exact_extract(r, munis, fun = "mean", progress = FALSE)
  daily_min  <- exact_extract(r, munis, fun = "min",  progress = FALSE)
  daily_max  <- exact_extract(r, munis, fun = "max",  progress = FALSE)

  cat("done. Converting to data.table... ")

  dt_mean <- as.data.table(daily_mean)
  dt_min  <- as.data.table(daily_min)
  dt_max  <- as.data.table(daily_max)

  dt_mean[, code_muni := munis$code_muni]
  dt_min[,  code_muni := munis$code_muni]
  dt_max[,  code_muni := munis$code_muni]

  mean_long <- melt(dt_mean,
    id.vars = "code_muni",
    variable.name = "layer", value.name = "fire_pm25_mean"
  )
  min_long <- melt(dt_min,
    id.vars = "code_muni",
    variable.name = "layer", value.name = "fire_pm25_min"
  )
  max_long <- melt(dt_max,
    id.vars = "code_muni",
    variable.name = "layer", value.name = "fire_pm25_max"
  )

  # Layer index = factor position. Robust to whatever exact_extract names the
  # columns (lyr.1, V1, pm25_1, ...). exact_extract preserves layer order, so
  # the factor level is the layer number.
  mean_long[, layer_idx := as.integer(layer)]
  min_long[,  layer_idx := as.integer(layer)]
  max_long[,  layer_idx := as.integer(layer)]

  daily <- merge(
    mean_long[, .(code_muni, layer_idx, fire_pm25_mean)],
    min_long[,  .(code_muni, layer_idx, fire_pm25_min)],
    by = c("code_muni", "layer_idx")
  )
  daily <- merge(
    daily,
    max_long[, .(code_muni, layer_idx, fire_pm25_max)],
    by = c("code_muni", "layer_idx")
  )

  daily[, date := dates[layer_idx]]
  daily[, layer_idx := NULL]

  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  cat(sprintf("done (%.1f min)\n", elapsed))

  daily
}

# --- 3. Process all years ----------------------------------------------------

cat("================================================================\n")
cat("Processing QFED fire PM2.5 for municipalities\n")
cat("================================================================\n\n")

all_daily <- rbindlist(
  lapply(START_YEAR:END_YEAR, process_year, munis = munis, nc_dir = NC_DIR),
  use.names = TRUE
)

if (nrow(all_daily) == 0) {
  stop("No daily data was extracted. Check NC_DIR and NC_FILENAME_PATTERN.")
}

cat(sprintf(
  "\nDaily dataset: %s rows, %d municipalities, %d dates\n",
  format(nrow(all_daily), big.mark = ","),
  uniqueN(all_daily$code_muni),
  uniqueN(all_daily$date)
))

# --- 4. Compute monthly aggregates -------------------------------------------

cat("\nAggregating to monthly statistics...\n")

all_daily[, year_month := format(date, "%Y-%m")]

monthly <- all_daily[,
  {
    pm <- fire_pm25_mean # use area-weighted mean as the daily value
    valid <- !is.na(pm)
    pm_valid <- pm[valid]

    .(
      fire_pm25_month_mean = mean(pm_valid),
      fire_pm25_month_min  = min(pm_valid),
      fire_pm25_month_max  = max(pm_valid),
      fire_pm25_month_q90  = as.numeric(quantile(pm_valid, 0.90)),
      fire_pm25_month_q95  = as.numeric(quantile(pm_valid, 0.95)),
      fire_pm25_month_sd   = sd(pm_valid),

      fire_exceed_15 = sum(pm_valid > 15L, na.rm = TRUE),
      fire_exceed_25 = sum(pm_valid > 25L, na.rm = TRUE),
      fire_exceed_35 = sum(pm_valid > 35L, na.rm = TRUE),

      n_days       = sum(valid),
      n_days_month = .N
    )
  },
  by = .(code_muni, year_month)
]

monthly[, `:=`(
  year  = as.integer(substr(year_month, 1, 4)),
  month = as.integer(substr(year_month, 6, 7))
)]

cat(sprintf("Monthly dataset: %s rows\n", format(nrow(monthly), big.mark = ",")))

# --- 5. Save outputs ---------------------------------------------------------

cat("\nSaving outputs...\n")

daily_path <- file.path(OUTPUT_DIR, "fire_pm25_daily_municipality.parquet")
write_parquet(all_daily, daily_path)
cat(
  "  Daily:   ", daily_path,
  sprintf("(%.1f MB)\n", file.size(daily_path) / 1e6)
)

monthly_path <- file.path(OUTPUT_DIR, "fire_pm25_monthly_municipality.parquet")
write_parquet(monthly, monthly_path)
cat(
  "  Monthly: ", monthly_path,
  sprintf("(%.1f MB)\n", file.size(monthly_path) / 1e6)
)

saveRDS(monthly, file.path(OUTPUT_DIR, "fire_pm25_monthly_municipality.rds"))

cat("\n================================================================\n")
cat("Complete!\n")
cat("================================================================\n")

# --- 6. Quick sanity checks --------------------------------------------------

cat("\n--- Sanity Checks ---\n")

cat("\nMonthly summary (all municipalities, all years):\n")
print(monthly[, .(
  mean         = round(mean(fire_pm25_month_mean, na.rm = TRUE), 3),
  median       = round(median(fire_pm25_month_mean, na.rm = TRUE), 3),
  q95          = round(quantile(fire_pm25_month_mean, 0.95, na.rm = TRUE), 3),
  max          = round(max(fire_pm25_month_max, na.rm = TRUE), 2),
  pct_exceed35 = round(mean(fire_exceed_35 > 0, na.rm = TRUE) * 100, 2)
)])

cat("\nTop 10 municipality-months by mean fire PM2.5:\n")
print(head(monthly[
  order(-fire_pm25_month_mean),
  .(
    code_muni, year_month, fire_pm25_month_mean,
    fire_pm25_month_max, fire_exceed_35
  )
], 10))

cat("\nYear-level means:\n")
print(monthly[, .(
  mean_fire_pm25 = round(mean(fire_pm25_month_mean, na.rm = TRUE), 3),
  mean_exceed35  = round(mean(fire_exceed_35, na.rm = TRUE), 3)
), by = year][order(year)])
