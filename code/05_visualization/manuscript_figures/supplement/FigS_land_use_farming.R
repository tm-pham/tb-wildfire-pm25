# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-05-19
# Title: Supplementary Figure S4 - Land use (farming) proportion and
#        year-over-year change across Brazilian municipalities
# ---------------------------------------------------------------------------- #
# Description:
# Farming land-use proportion (MapBiomas Collection 10, Level 1 "Farming") for
# the analytic sample of Brazilian municipalities. Four panels:
#   (A) Choropleth map of the average farming proportion per municipality.
#   (B) Choropleth map of the average annual change (delta, percentage points)
#       per municipality, on a symmetric diverging palette.
#   (C) Time series of the mean farming proportion per IBGE biome.
#   (D) Time series of the mean annual change per IBGE biome.
# ============================================================================ #

source(here::here("00_config/init.R"))

suppressPackageStartupMessages({
    library(sf)
    library(geobr)
    library(patchwork)
    library(arrow)
})

# ==============================================================================
# 0. CONFIG
# ==============================================================================
PM25_SOURCE <- "GFED_fire"

panel_file <- file.path(
    DATA_PROCESSED, "panel_regression_data",
    "brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds"
)

land_use_file <- file.path(
    DATA_RAW, "Brazil_land_use",
    "Municipal_Time_Series_of_LULC_in_Proportion_Complete.parquet"
)

YEAR_START <- 2003
YEAR_END   <- 2023

# ==============================================================================
# 1. ANALYTIC SAMPLE + BIOME LOOKUP
# ==============================================================================
panel_df <- readRDS(panel_file)
analytic_codes <- unique(as.numeric(panel_df$code_municip))

biome_lookup <- readRDS(file.path(
    DATA_PROCESSED, "biomes", "municipality_biome_lookup.rds"
)) %>%
    mutate(
        code_municip = as.numeric(code_municip),
        biome        = factor(biome, levels = BIOME_LEVELS)
    )

# ==============================================================================
# 2. LOAD MAPBIOMAS FARMING DATA, RESTRICT TO ANALYTIC SAMPLE
# ==============================================================================
cat("Loading MapBiomas land use data...\n")
land_use_raw <- arrow::read_parquet(land_use_file)

farming <- land_use_raw %>%
    select(geocode, ano_obito, Farming_lag_0) %>%
    rename(
        year         = ano_obito,
        farming_prop = Farming_lag_0
    ) %>%
    mutate(
        geocode      = as.numeric(geocode),
        code_municip = as.numeric(substr(as.character(geocode), 1, 6))
    ) %>%
    filter(!is.na(farming_prop),
           year >= YEAR_START, year <= YEAR_END,
           code_municip %in% analytic_codes) %>%
    left_join(biome_lookup, by = "code_municip") %>%
    filter(!is.na(biome))

n_munis <- length(unique(farming$code_municip))
year_range <- paste(range(farming$year), collapse = "–")
cat(sprintf("Analytic-sample municipalities with farming data: %d | Years: %s\n",
            n_munis, year_range))

# ==============================================================================
# 3. AGGREGATIONS
# ==============================================================================
# --- Municipality-level averages (over the study period) ---
farming_municip_avg <- farming %>%
    group_by(code_municip) %>%
    summarise(
        avg_farming = mean(farming_prop, na.rm = TRUE),
        .groups = "drop"
    )

# --- Year-over-year delta per municipality ---
farming_delta <- farming %>%
    arrange(code_municip, year) %>%
    group_by(code_municip) %>%
    mutate(delta = farming_prop - dplyr::lag(farming_prop)) %>%
    ungroup() %>%
    filter(!is.na(delta))

farming_delta_municip_avg <- farming_delta %>%
    group_by(code_municip) %>%
    summarise(
        avg_delta = mean(delta, na.rm = TRUE),
        .groups = "drop"
    )

# --- Biome-level yearly aggregates ---
farming_biome_yr <- farming %>%
    group_by(biome, year) %>%
    summarise(
        mean_farming = mean(farming_prop, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    mutate(biome = factor(biome, levels = BIOME_LEVELS))

farming_delta_biome_yr <- farming_delta %>%
    filter(!is.na(biome)) %>%
    group_by(biome, year) %>%
    summarise(
        mean_delta = mean(delta, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    mutate(biome = factor(biome, levels = BIOME_LEVELS))

# ==============================================================================
# 4. GEOMETRIES
# ==============================================================================
cat("Loading shapefiles...\n")
munis_sf <- cached_geobr_layer(
    name = "municipality_2020_simplified",
    geobr_call = function(cache) {
        geobr::read_municipality(year = 2020, showProgress = FALSE,
                                 cache = cache)
    },
    urls_fallback = paste0(
        GEOBR_RELEASE_BASE, "/",
        GEOBR_STATE_CODES, "municipality_2020_simplified.gpkg")
) %>%
    mutate(code_municip = as.numeric(substr(as.character(code_muni), 1, 6)))

states_sf <- cached_geobr_layer(
    name = "state_2020",
    geobr_call = function(cache) {
        geobr::read_state(year = 2020, showProgress = FALSE, cache = cache)
    },
    urls_fallback = paste0(GEOBR_RELEASE_BASE, "/state_2020.gpkg")
)

states_sf <- sf::st_transform(states_sf, sf::st_crs(munis_sf))
prev_s2 <- sf::sf_use_s2()
sf::sf_use_s2(FALSE)
munis_sf  <- sf::st_make_valid(munis_sf)
states_sf <- sf::st_make_valid(states_sf)
sf::sf_use_s2(prev_s2)

# ==============================================================================
# 5. MAP PANELS
# ==============================================================================
FARMING_PALETTE <- c("#F7FCF5", "#E5F5E0", "#C7E9C0", "#A1D99B",
                     "#74C476", "#41AB5D", "#238B45", "#006D2C", "#00441B")

DELTA_PALETTE <- c("#8B0000", "#D7301F", "#FC8D59", "#FEE08B",
                   "#FFFFBF",
                   "#D9EF8B", "#A6D96A", "#66BD63", "#1A9850", "#006837")

theme_map <- function() {
    theme_void(base_size = 15) +
        theme(
            plot.tag          = element_text(face = "bold", size = 20),
            plot.tag.position = c(0, 1),
            legend.position   = "right",
            legend.key.height = unit(1.3, "cm"),
            legend.key.width  = unit(0.5, "cm"),
            legend.title      = element_text(size = 13),
            legend.text       = element_text(size = 12),
            plot.background   = element_rect(fill = "white", color = NA),
            plot.margin       = margin(14, 6, 4, 6)
        )
}

# --- (A) Average farming proportion map ---
map_municip <- munis_sf %>%
    left_join(farming_municip_avg, by = "code_municip")

p_map_avg <- ggplot() +
    geom_sf(data = map_municip, aes(fill = avg_farming),
            color = NA, linewidth = 0) +
    geom_sf(data = states_sf, fill = NA, color = "grey30", linewidth = 0.3) +
    scale_fill_gradientn(
        colours  = FARMING_PALETTE,
        name     = "Farming %",
        na.value = "grey90",
        limits   = c(0, 100)
    ) +
    coord_sf(xlim = c(-78, -28.85), ylim = c(-33.75, 5.27), expand = FALSE) +
    labs(tag = "A") +
    theme_map()

# --- (B) Average annual delta map ---
map_delta <- munis_sf %>%
    left_join(farming_delta_municip_avg, by = "code_municip")

delta_lim <- max(abs(farming_delta_municip_avg$avg_delta), na.rm = TRUE)

p_map_delta <- ggplot() +
    geom_sf(data = map_delta, aes(fill = avg_delta),
            color = NA, linewidth = 0) +
    geom_sf(data = states_sf, fill = NA, color = "grey30", linewidth = 0.3) +
    scale_fill_gradientn(
        colours  = DELTA_PALETTE,
        name     = "Avg. annual\nchange (pp)",
        na.value = "grey90",
        limits   = c(-delta_lim, delta_lim)
    ) +
    coord_sf(xlim = c(-78, -28.85), ylim = c(-33.75, 5.27), expand = FALSE) +
    labs(tag = "B") +
    theme_map()

# ==============================================================================
# 6. BIOME TIME-SERIES PANELS
# ==============================================================================
year_breaks <- c(2005, 2014, 2023)

theme_ts <- function() {
    theme_classic(base_size = 16) +
        theme(
            panel.grid        = element_blank(),
            axis.line         = element_line(colour = "black"),
            axis.title        = element_text(size = 16),
            axis.text         = element_text(size = 14),
            strip.background  = element_blank(),
            strip.text        = element_text(face = "bold", size = 15),
            plot.tag          = element_text(face = "bold", size = 20),
            plot.tag.position = c(0, 1),
            plot.margin       = margin(14, 6, 4, 6)
        )
}

# --- (C) Farming proportion per biome ---
p_biome_farming <- ggplot(farming_biome_yr,
                          aes(x = year, y = mean_farming, fill = biome)) +
    geom_col(color = "black", linewidth = 0.25, show.legend = FALSE) +
    facet_wrap(~ biome, ncol = 3) +
    scale_fill_manual(values = BIOME_COLORS, drop = FALSE) +
    scale_x_continuous(breaks = year_breaks) +
    labs(tag = "C", x = NULL, y = "Mean farming proportion (%)") +
    theme_ts()

# --- (D) Annual delta per biome ---
p_biome_delta <- ggplot(farming_delta_biome_yr,
                        aes(x = year, y = mean_delta, fill = biome)) +
    geom_hline(yintercept = 0, linetype = "dashed",
               color = "grey50", linewidth = 0.3) +
    geom_col(color = "black", linewidth = 0.25, show.legend = FALSE) +
    facet_wrap(~ biome, ncol = 3) +
    scale_fill_manual(values = BIOME_COLORS, drop = FALSE) +
    scale_x_continuous(breaks = year_breaks) +
    labs(tag = "D", x = NULL, y = "Mean annual change (pp)") +
    theme_ts()

# ==============================================================================
# 7. COMPOSITE
# ==============================================================================
map_row <- p_map_avg + p_map_delta + plot_layout(ncol = 2)
ts_row  <- p_biome_farming + p_biome_delta + plot_layout(ncol = 2)

composite <- map_row / ts_row +
    plot_layout(heights = c(1.3, 1))

# ==============================================================================
# 8. SAVE FIGURE + UNDERLYING DATA + CAPTION
# ==============================================================================
base_name <- "FigS_land_use_farming"

output_dir <- file.path(FIGURES, "manuscript", "Supplementary", base_name)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(
    plot     = composite,
    filename = file.path(output_dir, paste0(base_name, ".png")),
    width    = 17, height = 12, dpi = FIGURE_DPI, bg = "white"
)
cat("Figure saved to:",
    file.path(output_dir, paste0(base_name, ".png")), "\n")

write.csv(farming_municip_avg,
          file.path(output_dir, paste0(base_name, "_municip_avg.csv")),
          row.names = FALSE)
write.csv(farming_delta_municip_avg,
          file.path(output_dir, paste0(base_name, "_municip_delta_avg.csv")),
          row.names = FALSE)
write.csv(farming_biome_yr,
          file.path(output_dir, paste0(base_name, "_biome_yearly.csv")),
          row.names = FALSE)
write.csv(farming_delta_biome_yr,
          file.path(output_dir, paste0(base_name, "_biome_delta_yearly.csv")),
          row.names = FALSE)

caption <- paste0(
"Figure S4. Farming land-use proportion and year-over-year change across the ",
"analytic sample of Brazilian municipalities, ",
YEAR_START, "-", YEAR_END, ".\n\n",

"(A) Choropleth of the average farming proportion (percent of municipal area ",
"classified as MapBiomas Level 1 'Farming') per municipality, averaged across ",
"all years in the study period. Greys indicate municipalities outside the ",
"analytic sample or with no farming observations.\n\n",

"(B) Choropleth of the average annual change (delta, percentage points) in ",
"farming proportion per municipality. The diverging palette is symmetric ",
"about zero; reds indicate average annual losses, greens indicate average ",
"annual gains.\n\n",

"(C) Mean farming proportion over time, one small multiple per IBGE biome ",
"(Amazonia, Cerrado, Caatinga, Mata Atlantica, Pampa, Pantanal). Each series ",
"is the unweighted spatial mean across municipalities in that biome; panel ",
"colour matches the biome palette used elsewhere in the manuscript.\n\n",

"(D) Mean annual change in farming proportion (percentage points) over time, ",
"one small multiple per IBGE biome. The dashed grey line marks zero ",
"(no year-over-year change).\n\n",

"Data source: MapBiomas Brazil Collection 10, Level 1 'Farming' class, ",
"municipality-year proportions. ",
sprintf("Analytic sample (n = %d municipalities) is ", n_munis),
"defined as in Figure S1.\n"
)

caption_file <- file.path(output_dir, paste0(base_name, "_caption.txt"))
writeLines(caption, caption_file, useBytes = TRUE)
cat("Caption saved to:", caption_file, "\n")
