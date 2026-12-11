# ==============================================================================
# Project: TB air pollution
# Title: Extract municipality-level SPEI drought index from CSIC SPEIbase NetCDF
# Description:
#   Reads the global 0.5-degree monthly SPEI NetCDFs (CSIC SPEIbase v2.11),
#   crops to Brazil, computes coverage-weighted zonal means per municipality,
#   and produces a municipality x year-month panel of SPEI-03 and SPEI-12.
#
#   SPEI (Standardised Precipitation-Evapotranspiration Index) is a z-scored,
#   multi-scale drought index. Negative = drier than the 1901-2020 climatology
#   (drought); positive = wetter. The "03" / "12" suffix is the accumulation
#   timescale in months (3 = short-term/agricultural drought; 12 = hydrological
#   drought, ~annual). The value at month t already integrates the prior n
#   months of water balance, so NO further within-month aggregation is needed.
#
# Input:  data/raw/SPEI_drought_index/spei03.nc, spei12.nc
#         (global, lon 720 x lat 360, monthly, var "spei", _FillValue 1e30,
#          Jan 1901 - Dec 2024 = 1488 layers; downloaded from
#          https://spei.csic.es/spei_database_2_11)
# Output: data/processed/SPEI/spei_municip_monthly.{rds,parquet}
#
# Dependencies: terra, sf, geobr, exactextractr, data.table, arrow
# This is a standalone geospatial preprocessing step (mirrors
# 02_extract_muni_gfed_fire_pm25.R); it does NOT source init.R.
# ==============================================================================

library(terra)
library(sf)
library(geobr)
library(exactextractr)
library(data.table)
library(arrow)

# --- Configuration -----------------------------------------------------------

PROJECT_ROOT <- normalizePath(file.path(here::here(), ".."))
NC_DIR     <- file.path(PROJECT_ROOT, "data/raw/SPEI_drought_index")
OUTPUT_DIR <- file.path(PROJECT_ROOT, "data/processed/SPEI")

# SPEI timescales to extract: file suffix -> output column name
SPEI_SCALES <- c(spei03 = "spei03", spei12 = "spei12")

# CSIC SPEIbase v2.11 time axis: monthly, starting Jan 1901.
SPEI_START   <- as.Date("1901-01-01")
MUNI_YEAR    <- 2010   # municipality boundary vintage (matches GFED/climate pipeline)
# Generous Brazil bounding box (lon/lat, WGS84) for the initial crop.
BRAZIL_EXT   <- terra::ext(-75, -33, -35, 7)
SPEI_FILL    <- 1e30   # NetCDF _FillValue (defensive; terra usually applies it)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# --- 1. Municipality boundaries ----------------------------------------------
# Prefer the project-local saved polygons; geobr's multi-file downloader is
# flaky (it resumes a corrupted session-temp partial and one failed per-state
# file nukes the whole call -> NULL -> "File cached locally seems to be
# corrupted"). The local .rds is the full-resolution 2010 set used everywhere
# else in the pipeline. Falls back to geobr if the file is absent.

MUNI_CACHE <- file.path(PROJECT_ROOT, "data/processed/georeference/geobr_cache",
                        sprintf("municipality_%d.rds", MUNI_YEAR))

cat("Loading municipality boundaries (year =", MUNI_YEAR, ")...\n")
if (file.exists(MUNI_CACHE)) {
  cat("  Using project-local cache:", MUNI_CACHE, "\n")
  munis <- readRDS(MUNI_CACHE)
} else {
  cat("  Local cache not found; downloading via geobr...\n")
  munis <- read_municipality(year = MUNI_YEAR, simplified = FALSE, showProgress = FALSE)
  if (is.null(munis) || !inherits(munis, "sf") || nrow(munis) < 5000) {
    stop("geobr::read_municipality() returned an invalid/NULL object (likely a ",
         "corrupted download). Fetch the per-state 2010 gpkg files directly and ",
         "save the combined sf to:\n  ", MUNI_CACHE)
  }
  dir.create(dirname(MUNI_CACHE), recursive = TRUE, showWarnings = FALSE)
  saveRDS(munis, MUNI_CACHE)  # persist for future runs
}

# Drop the two RS lagoon polygons (Lagoa dos Patos 4300001, Lagoa Mirim 4300002):
# IBGE non-municipality water bodies that geobr ships in the municipality layer.
# Both 7-digit codes truncate to the 6-digit 430000, which would COLLIDE in the
# project's 6-digit code_municip key (two rows per month). They carry no TB cases
# or population, so the regression panel excludes 430000 regardless.
NON_MUNI_CODES <- c(4300001, 4300002)
n_lagoon <- sum(as.numeric(munis$code_muni) %in% NON_MUNI_CODES)
munis <- munis[!as.numeric(munis$code_muni) %in% NON_MUNI_CODES, ]
if (n_lagoon > 0) {
  cat("  Dropped", n_lagoon, "non-municipality water-body polygons (RS lagoons)\n")
}

munis <- st_transform(munis, crs = 4326) # WGS84 to match the SPEI grid
cat("  Municipalities loaded:", nrow(munis), "\n\n")

# --- 2. Helper: extract one SPEI timescale to a long data.table --------------

extract_spei_scale <- function(nc_stub, value_col, munis) {
  nc_file <- file.path(NC_DIR, paste0(nc_stub, ".nc"))
  if (!file.exists(nc_file)) stop("File not found: ", nc_file)

  cat(sprintf("[%s] Reading %s ...\n", value_col, basename(nc_file)))
  r <- rast(nc_file, subds = "spei")           # pick the gridded SPEI variable
  r <- crop(r, BRAZIL_EXT)                      # drop the rest of the globe

  n_layers <- nlyr(r)
  cat(sprintf("  %d monthly layers after crop\n", n_layers))

  # Defensive: ensure the _FillValue is treated as NA even if terra missed it.
  # (Valid SPEI is a z-score in roughly [-4, 4]; anything huge is fill.)
  NAflag(r) <- SPEI_FILL

  # Reconstruct the monthly date axis from a fixed origin. Robust regardless of
  # whether terra parsed the CF "days since 1900-1-1" axis.
  dates <- seq(SPEI_START, by = "month", length.out = n_layers)
  if (n_layers != 1488L) {
    warning(sprintf("[%s] expected 1488 monthly layers, found %d; date axis ends %s",
                    value_col, n_layers, as.character(max(dates))))
  }

  # Coverage-weighted municipality means. exact_extract ignores NA (ocean) cells
  # in the weighted mean, so coastal munis resolve to their overlapping land
  # cells; a muni overlapping ONLY ocean returns NaN (logged below).
  cat("  Extracting coverage-weighted municipality means...\n")
  m <- exact_extract(r, munis, fun = "mean", progress = FALSE)
  m <- as.matrix(m)                             # n_munis x n_layers, in layer order
  storage.mode(m) <- "double"
  m[!is.finite(m)] <- NA_real_                  # NaN (all-ocean) / Inf -> NA

  # Wide muni x month matrix -> long (code_muni, layer_idx, value).
  dt <- as.data.table(m)
  setnames(dt, paste0("L", seq_len(ncol(dt))))
  dt[, code_muni := munis$code_muni]
  long <- melt(dt, id.vars = "code_muni",
               variable.name = "layer", value.name = value_col)
  long[, layer_idx := as.integer(sub("^L", "", layer))]
  long[, date_month := dates[layer_idx]]
  long[, c("layer", "layer_idx") := NULL]

  n_na <- sum(is.na(long[[value_col]]))
  cat(sprintf("  %s: %s muni-months, %s NA (%.2f%%, coastal/ocean cells)\n\n",
              value_col, format(nrow(long), big.mark = ","),
              format(n_na, big.mark = ","), 100 * n_na / nrow(long)))
  long
}

# --- 3. Extract all timescales and merge -------------------------------------

cat("================================================================\n")
cat("Extracting SPEI drought index for municipalities\n")
cat("================================================================\n\n")

scale_tables <- Map(extract_spei_scale,
                    nc_stub = names(SPEI_SCALES),
                    value_col = unname(SPEI_SCALES),
                    MoreArgs = list(munis = munis))

spei <- Reduce(function(a, b) merge(a, b, by = c("code_muni", "date_month"),
                                    all = TRUE),
               scale_tables)

# Restrict to the analysis-relevant span (TB data start + lag warm-up to end).
# Lags are computed downstream on whatever span this file carries, so keep a
# generous window: 2000-01 onward fully covers a 24-month warm-up before 2003.
spei <- spei[date_month >= as.Date("2000-01-01")]

# --- 4. Final schema (match the project's municipality keying) ---------------

spei[, `:=`(
  code_municip7 = as.numeric(code_muni),
  code_municip  = as.numeric(substr(as.character(code_muni), 1, 6)),
  year          = as.integer(format(date_month, "%Y")),
  month         = as.integer(format(date_month, "%m"))
)]
setcolorder(spei, c("code_municip", "code_municip7", "date_month", "year",
                    "month", unname(SPEI_SCALES)))
spei[, code_muni := NULL]
setorder(spei, code_municip, date_month)

# --- 5. Save -----------------------------------------------------------------

cat("Saving outputs...\n")
rds_path     <- file.path(OUTPUT_DIR, "spei_municip_monthly.rds")
parquet_path <- file.path(OUTPUT_DIR, "spei_municip_monthly.parquet")
saveRDS(spei, rds_path)
write_parquet(spei, parquet_path)
cat("  RDS:    ", rds_path, "\n")
cat("  Parquet:", parquet_path, sprintf("(%.1f MB)\n", file.size(parquet_path) / 1e6))

# --- 6. Sanity checks --------------------------------------------------------

cat("\n--- Sanity checks ---\n")
cat(sprintf("Rows: %s | Municipalities: %s | Months: %s to %s\n",
            format(nrow(spei), big.mark = ","),
            format(uniqueN(spei$code_municip), big.mark = ","),
            as.character(min(spei$date_month)), as.character(max(spei$date_month))))

cat("\nSPEI distribution (should be roughly z-scored, ~[-3.5, 3.5]):\n")
print(spei[, .(
  spei03_mean = round(mean(spei03, na.rm = TRUE), 3),
  spei03_sd   = round(sd(spei03,   na.rm = TRUE), 3),
  spei12_mean = round(mean(spei12, na.rm = TRUE), 3),
  spei12_sd   = round(sd(spei12,   na.rm = TRUE), 3)
)])

# Known-drought face validity: the broad 2014-2016 SE-Brazil drought should show
# clearly negative national-mean SPEI-12. (2010's drought was a regional, mid-year
# Amazon event, so its ANNUAL national mean can be ~0 or positive -- printed for
# context, not as a strict expectation.)
cat("\nNational mean SPEI-12 by year (2014-2016 expected negative):\n")
print(spei[year %in% c(2010, 2014, 2015, 2016),
           .(spei12 = round(mean(spei12, na.rm = TRUE), 3)), by = year][order(year)])

cat("\n================================================================\n")
cat("Complete!\n")
cat("================================================================\n")
