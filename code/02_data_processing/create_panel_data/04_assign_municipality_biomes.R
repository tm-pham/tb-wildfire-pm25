# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Assign each municipality to its majority-overlap biome
# ------------------------------------------------------------------------------
# Description:
# Uses geobr::read_biomes() and geobr::read_municipality() to compute the
# area overlap between every municipality polygon and every biome polygon.
# Each municipality is assigned to the biome covering the largest share of
# its area. "Sistema Costeiro" is dropped before the intersection so coastal
# municipalities fall into their adjacent terrestrial biome.
#
# Output:
#   {DATA_PROCESSED}/biomes/
#   +-- municipality_biome_lookup.rds
#   +-- municipality_biome_map.pdf
#   +-- biome_assignment_diagnostics.txt
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================

source(here::here("00_config/init.R"))

suppressPackageStartupMessages({
    library(geobr)
    library(sf)
    library(dplyr)
    library(ggplot2)
})

out_dir <- file.path(DATA_PROCESSED, "biomes")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, "municipality_biome_lookup.rds")

# Skip if already exists
if (file.exists(out_file)) {
    cat(sprintf("Output already exists: %s\nDelete it to regenerate. Exiting.\n",
        out_file))
    q(save = "no")
}

cat("==============================================================\n")
cat("ASSIGN MUNICIPALITIES TO BIOMES (majority-area overlap)\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. LOAD GEOMETRIES
# ==============================================================================

cat("Loading biome polygons (geobr, 2019)...\n")
biomes <- geobr::read_biomes(year = 2019, showProgress = FALSE) %>%
    filter(name_biome != "Sistema Costeiro")
cat(sprintf("  %d biome polygons: %s\n",
    nrow(biomes), paste(biomes$name_biome, collapse = ", ")))

cat("Loading municipality polygons (geobr, 2020)...\n")
munis <- geobr::read_municipality(year = 2020, showProgress = FALSE)
cat(sprintf("  %d municipality polygons\n", nrow(munis)))

# Ensure matching CRS
biomes <- st_transform(biomes, st_crs(munis))

# Disable s2 spherical geometry — the biome polygons have degenerate edges
# (duplicate vertices) that cause s2 to reject them. Planar GEOS operations
# handle these fine. Re-enable after the intersection.
sf::sf_use_s2(FALSE)

# Repair any invalid geometries (self-intersections, ring issues)
biomes <- st_make_valid(biomes)
munis  <- st_make_valid(munis)


# ==============================================================================
# 2. COMPUTE AREA OVERLAP AND ASSIGN MAJORITY BIOME
# ==============================================================================

cat("\nComputing municipality x biome polygon intersections...\n")
cat("  (this takes 2-5 minutes)\n")
t0 <- Sys.time()

# st_intersection produces one row per (muni, biome) fragment
overlap <- st_intersection(munis, biomes)
overlap$overlap_area <- as.numeric(st_area(overlap))

cat(sprintf("  done in %.1f min (%d intersection fragments)\n",
    as.numeric(difftime(Sys.time(), t0, units = "mins")),
    nrow(overlap)))

# Per municipality, pick the biome with the largest overlap area.
# code_muni from geobr is 7-digit; the analysis panel uses 6-digit.
lookup <- overlap %>%
    st_drop_geometry() %>%
    group_by(code_muni) %>%
    slice_max(overlap_area, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(
        code_municip = as.numeric(floor(code_muni / 10)),
        biome        = name_biome
    )

cat(sprintf("  %d municipalities assigned to a biome\n", nrow(lookup)))


# ==============================================================================
# 3. DIAGNOSTICS
# ==============================================================================

diag_lines <- character()
add <- function(...) {
    line <- sprintf(...)
    diag_lines <<- c(diag_lines, line)
    cat(line, "\n")
}

add("\n=== Municipality count per biome ===")
biome_counts <- lookup %>% count(biome, sort = TRUE)
for (i in seq_len(nrow(biome_counts))) {
    add("  %-20s : %5d (%.1f%%)",
        biome_counts$biome[i], biome_counts$n[i],
        100 * biome_counts$n[i] / nrow(lookup))
}

# Check for munis in the panel that have no biome
panel_munis <- unique(readRDS(file.path(DATA_PROCESSED, "panel_regression_data",
    REGRESSION_DATA))$code_municip)
missing <- setdiff(panel_munis, lookup$code_municip)
add("\n=== Panel coverage ===")
add("  Panel municipalities       : %d", length(panel_munis))
add("  With biome assignment      : %d", sum(panel_munis %in% lookup$code_municip))
add("  Missing biome (unmatched)  : %d", length(missing))
if (length(missing) > 0 && length(missing) <= 20) {
    add("  Missing codes: %s", paste(missing, collapse = ", "))
}

writeLines(diag_lines, file.path(out_dir, "biome_assignment_diagnostics.txt"))


# ==============================================================================
# 4. CHOROPLETH MAP
# ==============================================================================

cat("\nDrawing biome assignment map...\n")

# BIOME_COLORS is loaded from 00_config/biome_palette.R via init.R.

# Join biome back onto muni geometries for plotting
munis_biome <- munis %>%
    mutate(code_municip = as.numeric(floor(code_muni / 10))) %>%
    left_join(lookup, by = "code_municip")

p <- ggplot(munis_biome) +
    geom_sf(aes(fill = biome), color = NA, linewidth = 0) +
    geom_sf(data = biomes, fill = NA, color = "grey30", linewidth = 0.3) +
    scale_fill_manual(values = BIOME_COLORS, name = "Biome", na.value = "grey90") +
    labs(title = "Municipality biome assignment (majority-area overlap)") +
    theme_void(base_size = 12) +
    theme(
        plot.title      = element_text(face = "bold", hjust = 0.5, size = 14),
        legend.position = "right",
        legend.title    = element_text(face = "bold", size = 10),
        legend.text     = element_text(size = 9)
    )

ggsave(file.path(out_dir, "municipality_biome_map.pdf"),
    p, width = 9, height = 9, dpi = 200)
ggsave(file.path(out_dir, "municipality_biome_map.png"),
    p, width = 9, height = 9, dpi = 200)


# ==============================================================================
# 5. SAVE
# ==============================================================================

cat(sprintf("\nSaving: %s\n", basename(out_file)))
saveRDS(lookup, out_file)

cat(sprintf("  %d rows x %d cols\n", nrow(lookup), ncol(lookup)))
cat("\n==============================================================\n")
cat("DONE: municipality biome lookup cached.\n")
cat("==============================================================\n")
