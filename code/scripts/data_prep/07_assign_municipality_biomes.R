# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Assign each municipality to its majority-overlap biome
# ---------------------------------------------------------------------------- #
# Description:
# Computes the area of overlap between every municipality polygon and every
# biome polygon, and assigns each municipality to the biome covering the
# largest share of its area.
#
# "Sistema Costeiro" is dropped before intersecting so coastal municipalities
# fall into their adjacent terrestrial biome rather than into a marine class.
#
# Geometries come from geobr; no raw download is needed beyond that.
#
# Output: {DATA_PROCESSED}/biomes/municipality_biome_lookup.rds  (committed)
# ============================================================================ #

source(here::here("code", "config", "init.R"))

OUT_DIR <- file.path(DATA_PROCESSED, "biomes")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

BIOME_YEAR <- 2019
MUNI_YEAR  <- 2010

cat("Loading geometries...\n")
biomes <- geobr::read_biomes(year = BIOME_YEAR, simplified = FALSE,
                             showProgress = FALSE) %>%
    filter(name_biome != "Sistema Costeiro")

munis <- geobr::read_municipality(year = MUNI_YEAR, simplified = FALSE,
                                  showProgress = FALSE)

# Equal-area projection so the overlap comparison is in real area units.
biomes <- sf::st_transform(biomes, crs = 5880)
munis  <- sf::st_transform(munis,  crs = 5880)

biomes <- sf::st_make_valid(biomes)
munis  <- sf::st_make_valid(munis)

cat("Intersecting", nrow(munis), "municipalities with", nrow(biomes),
    "biomes...\n")
overlap <- sf::st_intersection(
    munis[, "code_muni"],
    biomes[, "name_biome"]
)
overlap$overlap_area <- as.numeric(sf::st_area(overlap))

# code_muni from geobr is 7-digit; the analysis panel keys on 6.
lookup <- overlap %>%
    sf::st_drop_geometry() %>%
    group_by(code_muni) %>%
    slice_max(overlap_area, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(
        code_municip = as.numeric(floor(code_muni / 10)),
        biome        = name_biome
    )

saveRDS(lookup, file.path(OUT_DIR, "municipality_biome_lookup.rds"))

cat(sprintf("\n%d municipalities assigned\n", nrow(lookup)))
print(lookup %>% count(biome, sort = TRUE))
