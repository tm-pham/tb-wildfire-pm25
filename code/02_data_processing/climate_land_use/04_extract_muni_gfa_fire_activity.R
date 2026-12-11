# ==============================================================================
# Project: TB air pollution
# Title: Municipality-month local fire activity from the Global Fire Atlas
# Description:
#   Builds a municipality x month panel of LOCAL fire activity (burned area and
#   fire counts) to separate smoke exposure from the non-smoke consequences of
#   fire in the municipality itself (Reviewer 3, comment 1; Editor).
#
#   Source: Global Fire Atlas (GFA, Andela et al. 2019, Earth Syst. Sci. Data
#   11, 529-552, https://doi.org/10.5194/essd-11-529-2019), v20240409 ignition
#   points derived from the MODIS MCD64A1 burned-area product (500 m). Each row
#   is one fire with its ignition location, start date, final size (km2), and
#   dominant MODIS land cover. Fires are assigned to the municipality containing
#   the ignition point and to the month of the start date; the whole fire size is
#   attributed there. Fires smaller than one MODIS pixel (~0.21 km2) are not
#   detected, so small agricultural burns are under-counted.
#
#   Year files overlap at their edges (a fire starting in Dec 2014 may sit in the
#   2015 file) but contain no duplicate fires, so all files are pooled and
#   aggregated by start month. Only months with complete coverage are kept:
#   2002-02 is short (its January-starting neighbours sit in a 2001 file that
#   does not exist) and the v20240409 2024 file stops in 2024-02, so the panel
#   runs 2002-03 to 2023-12 (enough for 1-24 month lags from 2005-01, the first
#   month the PM2.5 lags are complete).
#
# Input:  data/raw/SHP_ignitions/GFA_v20240409_ignitions_<YEAR>.dbf (2002-2024)
#         data/processed/georeference/geobr_cache/municipality_2020_simplified.rds
# Output: data/processed/fire_activity/gfa_fire_municip_monthly.{rds,parquet}
#   code_municip (6-digit), date_month, n_fires, burned_km2,
#   burned_km2_{forest,savanna_grass,cropland,other}, muni_area_km2, burned_pct
#
# Only the .dbf attribute table is read (lat/lon are columns), which is ~10x
# faster than reading the point shapefiles. Standalone preprocessing step
# (mirrors 03_extract_muni_spei_drought.R); it does NOT source init.R.
# ==============================================================================

library(sf)
library(data.table)
library(arrow)

# --- Configuration -----------------------------------------------------------

PROJECT_ROOT <- normalizePath(file.path(here::here(), ".."))
GFA_DIR    <- file.path(PROJECT_ROOT, "data/raw/SHP_ignitions")
MUNI_PATH  <- file.path(PROJECT_ROOT, "data/processed/georeference/geobr_cache",
                        "municipality_2020_simplified.rds")
OUTPUT_DIR <- file.path(PROJECT_ROOT, "data/processed/fire_activity")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

YEARS       <- 2002:2024
VALID_START <- as.Date("2002-03-01")   # first month with complete coverage
VALID_END   <- as.Date("2023-12-01")   # last month with complete coverage
BRAZIL_BBOX <- list(lon = c(-74.5, -34), lat = c(-34.5, 5.5))

# MODIS IGBP land-cover classes -> four groups
lc_group <- function(lc) {
  fifelse(grepl("forest", lc, ignore.case = TRUE), "forest",
  fifelse(lc %in% c("Savannas", "Woody savannas", "Grasslands",
                    "Open shrublands", "Closed shrublands"), "savanna_grass",
  fifelse(grepl("^Cropland", lc), "cropland", "other")))
}

# --- Municipality polygons ---------------------------------------------------

muni <- readRDS(MUNI_PATH)
muni <- st_make_valid(st_transform(muni, 4326))
muni$code_municip <- as.integer(muni$code_muni %/% 10)   # 7 -> 6 digit
muni$muni_area_km2 <- as.numeric(st_area(st_transform(muni, 5880))) / 1e6
muni <- muni[, c("code_municip", "muni_area_km2")]
cat(sprintf("Municipalities: %d\n", nrow(muni)))

# --- Read, filter to Brazil, assign to municipality --------------------------

fires <- rbindlist(lapply(YEARS, function(y) {
  f <- file.path(GFA_DIR, sprintf("GFA_v20240409_ignitions_%d.dbf", y))
  x <- as.data.table(foreign::read.dbf(f, as.is = TRUE))
  x <- x[lon > BRAZIL_BBOX$lon[1] & lon < BRAZIL_BBOX$lon[2] &
         lat > BRAZIL_BBOX$lat[1] & lat < BRAZIL_BBOX$lat[2],
         .(lat, lon, size, start_date, landcover)]
  pts <- st_as_sf(x, coords = c("lon", "lat"), crs = 4326)
  idx <- st_intersects(pts, muni)
  x[, code_municip := muni$code_municip[vapply(idx, function(i) if (length(i)) i[1] else NA_integer_, 1L)]]
  cat(sprintf("  %d: %s fires in bbox, %s inside a municipality\n", y,
              format(nrow(x), big.mark = ","), format(sum(!is.na(x$code_municip)), big.mark = ",")))
  x[!is.na(code_municip)]
}))

fires[, date_month := as.Date(paste0(substr(start_date, 1, 7), "-01"))]
fires[, lc := lc_group(landcover)]

# --- Aggregate to municipality x month ---------------------------------------

agg <- fires[, .(
  n_fires                = .N,
  burned_km2             = sum(size),
  burned_km2_forest      = sum(size[lc == "forest"]),
  burned_km2_savanna_grass = sum(size[lc == "savanna_grass"]),
  burned_km2_cropland    = sum(size[lc == "cropland"]),
  burned_km2_other       = sum(size[lc == "other"])
), by = .(code_municip, date_month)]

# Full grid over the complete-coverage window (months with no fire = 0).
grid <- CJ(code_municip = muni$code_municip,
           date_month = seq(VALID_START, VALID_END, by = "month"))
out <- merge(grid, agg, by = c("code_municip", "date_month"), all.x = TRUE)
num_cols <- setdiff(names(agg), c("code_municip", "date_month"))
for (col in num_cols) set(out, which(is.na(out[[col]])), col, 0)
out <- merge(out, st_drop_geometry(muni), by = "code_municip", all.x = TRUE)
out[, burned_pct := 100 * burned_km2 / muni_area_km2]
setorder(out, code_municip, date_month)

# --- Quality checks ----------------------------------------------------------

cat("\n--- Quality checks ---\n")
stopifnot(!anyDuplicated(out, by = c("code_municip", "date_month")))
cat(sprintf("Rows: %s | months: %d | municipalities: %d\n",
            format(nrow(out), big.mark = ","), uniqueN(out$date_month), uniqueN(out$code_municip)))
cat(sprintf("Muni-months with any fire: %.1f%%\n", 100 * mean(out$n_fires > 0)))
yr <- out[, .(burned_km2 = sum(burned_km2), n_fires = sum(n_fires)), by = .(year = year(date_month))]
print(yr)
cat(sprintf("Share of burned area by land cover: forest %.1f%%, savanna/grass %.1f%%, cropland %.1f%%, other %.1f%%\n",
            100 * sum(out$burned_km2_forest) / sum(out$burned_km2),
            100 * sum(out$burned_km2_savanna_grass) / sum(out$burned_km2),
            100 * sum(out$burned_km2_cropland) / sum(out$burned_km2),
            100 * sum(out$burned_km2_other) / sum(out$burned_km2)))

# --- Save --------------------------------------------------------------------

saveRDS(out, file.path(OUTPUT_DIR, "gfa_fire_municip_monthly.rds"))
write_parquet(out, file.path(OUTPUT_DIR, "gfa_fire_municip_monthly.parquet"))
cat(sprintf("\nSaved to %s\n", OUTPUT_DIR))
