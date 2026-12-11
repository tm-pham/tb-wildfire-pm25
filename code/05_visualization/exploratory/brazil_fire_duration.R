# =============================================================================
# Distribution of Wildfire Duration in Brazil per Year
# Data source: Global Fire Atlas (Andela et al., 2019; updated 2024)
#   - Zenodo: https://zenodo.org/records/11400062
#   - Original: https://doi.org/10.5194/essd-11-529-2019
# =============================================================================

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

# --- 0. Libraries -----------------------------------------------------------
library(sf)
library(dplyr)
library(ggplot2)
library(lubridate)

# --- 1. Download & read ignition shapefiles ----------------------------------
# The Global Fire Atlas ignition shapefiles are ~2 GB compressed.
# Download SHP_ignitions.zip from Zenodo:
#   https://zenodo.org/records/11400062
# Unzip to a local directory and set the path below.

data_dir <- paste0(DATA_RAW, "/SHP_ignitions")   # <-- EDIT THIS

# Each year has its own shapefile, e.g.
#   GFA_v20240409_ignitions_2003.shp ... GFA_v20240409_ignitions_2023.shp
# Attributes include: lat, lon, size, duration, start_date, end_date, etc.

years <- 2003:2022  # full fire seasons; 2023-2024 are incomplete

fires <- lapply(years, function(yr) {
  shp_file <- file.path(data_dir,
    paste0("GFA_v20240409_ignitions_", yr, ".shp"))
  if (!file.exists(shp_file)) {
    message("File not found: ", shp_file)
    return(NULL)
  }
  message("Reading ", yr, "...")
  sf::st_read(shp_file, quiet = TRUE)
}) |> bind_rows()

# --- 2. Filter to Brazil ----------------------------------------------------
# Brazil bounding box: lat ~ [-33.75, 5.27], lon ~ [-73.99, -34.79]
# For a precise filter, use a Brazil boundary shapefile (e.g. from GADM or
# rnaturalearth). Here we use the bounding box as a first approximation.

brazil <- fires |>
  filter(lat >= -33.75, lat <= 5.27,
         lon >= -73.99, lon <= -34.79)

# More precise alternative using rnaturalearth:
# library(rnaturalearth)
# br_boundary <- ne_countries(country = "Brazil", returnclass = "sf")
# brazil <- fires |>
#   st_as_sf(coords = c("lon", "lat"), crs = 4326) |>
#   st_filter(br_boundary)

# --- 3. Extract year from start_date ----------------------------------------
brazil <- brazil |>
  mutate(year = year(ymd(start_date)))

summary(brazil %>% filter(duration > 2) %>% select(duration))
quantile(brazil$duration, probs = c(0.25, 0.5, 0.75, 0.9, 0.95, 0.99))

# --- 4. Plot: violin + boxplot of fire duration per year ---------------------
p <- ggplot(brazil, aes(x = factor(year), y = duration)) +
  geom_violin(
    fill = "#E8573880", colour = "#E85738",
    scale = "width", width = 0.8, trim = TRUE
  ) +
  geom_boxplot(
    width = 0.15, fill = "white", colour = "grey30",
    outlier.size = 0.3, outlier.alpha = 0.3
  ) +
  scale_y_continuous(
    # trans = "log10",
    breaks = c(1, 2, 5, 10, 20, 50, 100),
    labels = c("1", "2", "5", "10", "20", "50", "100")
  ) +
  labs(
    title = "Distribution of Wildfire Duration in Brazil by Year",
    subtitle = paste0(
      "Global Fire Atlas (Andela et al., 2019; updated 2024) | ",
      "MODIS MCD64A1 Collection 6.1"
    ),
    x = "Year",
    y = "Fire duration (days)",
    caption = paste0(
      "Data: https://zenodo.org/records/11400062\n",
      "Fires \u2265 21 ha (~1 MODIS pixel) within Brazil bounding box"
    )
  ) +
  theme_project(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(colour = "grey40", size = 9),
    plot.caption = element_text(colour = "grey50", size = 7,
                                hjust = 0, lineheight = 1.2),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.minor = element_blank()
  )
print(p)

# --- 5. Save -----------------------------------------------------------------
ggsave("brazil_fire_duration_by_year.png", p,
       width = 12, height = 6, dpi = 300)
ggsave("brazil_fire_duration_by_year.pdf", p,
       width = 12, height = 6)

message("Done! Plots saved.")


# =============================================================================
# OPTIONAL: Ridge plot alternative (requires ggridges)
# =============================================================================
# library(ggridges)
#
# p_ridge <- ggplot(brazil, aes(x = duration, y = factor(year),
#                                fill = stat(x))) +
#   geom_density_ridges_gradient(
#     scale = 2, rel_min_height = 0.01,
#     quantile_lines = TRUE, quantiles = 2
#   ) +
#   scale_fill_viridis_c(name = "Duration\n(days)", option = "C") +
#   scale_x_continuous(
#     trans = "log10",
#     breaks = c(1, 2, 5, 10, 20, 50, 100)
#   ) +
#   labs(
#     title = "Distribution of Wildfire Duration in Brazil by Year",
#     subtitle = "Global Fire Atlas (Andela et al., 2019; updated 2024)",
#     x = "Fire duration (days, log scale)",
#     y = "Year"
#   ) +
#   theme_project(base_size = 12)
#
# ggsave("brazil_fire_duration_ridges.png", p_ridge,
#        width = 10, height = 10, dpi = 300)
