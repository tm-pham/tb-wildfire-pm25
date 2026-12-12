# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-05-19
# Title: Supplementary Figure S2 - Municipalities ever exposed to a high-
#        exposure day, by PM2.5 threshold
# ---------------------------------------------------------------------------- #
# Description:
# Three-panel map of Brazil. For each PM2.5 threshold (15, 25, 35 µg/m³),
# municipalities are coloured if they had at least one day with wildfire-
# related PM2.5 above the threshold during the study period (2003-2023).
# The in-panel threshold label is kept (the caption refers to "the indicated
# threshold"); it is plain, not bold.
# State boundaries are drawn slightly thicker than municipality boundaries.
# ============================================================================ #

source(here::here("00_config/init.R"))

suppressPackageStartupMessages({
    library(sf)
    library(geobr)
    library(patchwork)
})

# ==============================================================================
# 0. CONFIG
# ==============================================================================
YEAR_START <- 2003
YEAR_END   <- 2023

# Threshold fills match the per-threshold palette used in Fig3
# (Fig3_threshold_comparison.R: threshold_colors).
THRESHOLDS <- list(
    list(col = "days_above_15", value = 15, fill = "#F4B6C2"),
    list(col = "days_above_25", value = 25, fill = "#D4546A"),
    list(col = "days_above_35", value = 35, fill = "#B5002B")
)

NEVER_COLOR <- "grey85"

# ==============================================================================
# 1. LOAD GFED MONTHLY MUNICIPALITY DATA
# ==============================================================================
pm25_municip <- readRDS(file.path(
    DATA_PROCESSED, "GFED_pm25", "pm25_gfed_municip_monthly.rds"
)) %>%
    filter(year >= YEAR_START, year <= YEAR_END)

# Flag any municipality with at least one exceedance day across the study period
ever_flags <- pm25_municip %>%
    group_by(code_municip7) %>%
    summarise(
        ever_above_15 = sum(days_above_15, na.rm = TRUE) > 0,
        ever_above_25 = sum(days_above_25, na.rm = TRUE) > 0,
        ever_above_35 = sum(days_above_35, na.rm = TRUE) > 0,
        .groups = "drop"
    )

# ==============================================================================
# 2. GEOMETRIES
# ==============================================================================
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
    mutate(code_municip7 = as.numeric(code_muni))

states_sf <- cached_geobr_layer(
    name = "state_2020",
    geobr_call = function(cache) {
        geobr::read_state(year = 2020, showProgress = FALSE, cache = cache)
    },
    urls_fallback = paste0(
        GEOBR_RELEASE_BASE, "/",
        GEOBR_STATE_CODES, "state_2020.gpkg")
)

states_sf <- sf::st_transform(states_sf, sf::st_crs(munis_sf))

prev_s2 <- sf::sf_use_s2()
sf::sf_use_s2(FALSE)
munis_sf  <- sf::st_make_valid(munis_sf)
states_sf <- sf::st_make_valid(states_sf)
sf::sf_use_s2(prev_s2)

map_dat <- munis_sf %>%
    left_join(ever_flags, by = "code_municip7") %>%
    mutate(
        ever_above_15 = ifelse(is.na(ever_above_15), FALSE, ever_above_15),
        ever_above_25 = ifelse(is.na(ever_above_25), FALSE, ever_above_25),
        ever_above_35 = ifelse(is.na(ever_above_35), FALSE, ever_above_35)
    )

# ==============================================================================
# 3. PANEL BUILDER
# ==============================================================================
build_threshold_map <- function(info) {
    flag_col <- paste0("ever_above_", info$value)
    n_ever   <- sum(map_dat[[flag_col]], na.rm = TRUE)
    n_total  <- nrow(map_dat)

    fill_vals <- c("TRUE" = info$fill, "FALSE" = NEVER_COLOR)
    legend_labels <- c(
        "TRUE"  = sprintf("At least one day (n = %s)",
                          format(n_ever, big.mark = ",")),
        "FALSE" = sprintf("No exceedance days (n = %s)",
                          format(n_total - n_ever, big.mark = ","))
    )

    ggplot() +
        geom_sf(
            data = map_dat,
            aes(fill = factor(.data[[flag_col]], levels = c("TRUE", "FALSE"))),
            color = "grey60", linewidth = 0.05
        ) +
        geom_sf(data = states_sf, fill = NA, color = "black",
                linewidth = 0.6) +
        scale_fill_manual(
            values = fill_vals,
            labels = legend_labels,
            name   = NULL,
            drop   = FALSE
        ) +
        coord_sf(xlim = c(-74, -34.5), ylim = c(-33.75, 5.27),
                 expand = FALSE) +
        labs(title = bquote(PM[2.5] > .(info$value) ~ "µg/m"^3)) +
        guides(fill = guide_legend(
            override.aes = list(color = "grey30", linewidth = 0.2)
        )) +
        theme_void(base_size = 12) +
        theme(
            plot.title       = element_text(face = "plain", hjust = 0.5,
                                            size = 13),
            legend.position  = "bottom",
            legend.direction = "vertical",
            legend.text      = element_text(size = 9),
            legend.key.size  = unit(0.4, "cm"),
            plot.background  = element_rect(fill = "white", color = NA),
            plot.margin      = margin(5, 5, 5, 5)
        )
}

panels <- lapply(THRESHOLDS, build_threshold_map)

composite <- wrap_plots(panels, nrow = 1)

# ==============================================================================
# 4. SAVE FIGURE + CAPTION + UNDERLYING DATA
# ==============================================================================
base_name <- "FigS_ever_high_exposure_municipalities_map"

output_dir <- file.path(FIGURES, "manuscript", "Supplementary", base_name)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(
    plot     = composite,
    filename = file.path(output_dir, paste0(base_name, ".png")),
    width    = 13, height = 6, dpi = FIGURE_DPI, bg = "white"
)

cat("Map saved to:", file.path(output_dir, paste0(base_name, ".png")), "\n")

# Per-municipality flags used in the figure
panel_csv <- map_dat %>%
    sf::st_drop_geometry() %>%
    transmute(
        code_municip7,
        ever_above_15,
        ever_above_25,
        ever_above_35
    ) %>%
    arrange(code_municip7)

write.csv(
    panel_csv,
    file.path(output_dir, paste0(base_name, "_municipality_flags.csv")),
    row.names = FALSE
)

n_15 <- sum(map_dat$ever_above_15, na.rm = TRUE)
n_25 <- sum(map_dat$ever_above_25, na.rm = TRUE)
n_35 <- sum(map_dat$ever_above_35, na.rm = TRUE)
n_total <- nrow(map_dat)

caption <- paste0(
"Figure S. Brazilian municipalities ever exposed to at least one day with ",
"wildfire-related PM2.5 above a given threshold, Jan 1, ", YEAR_START,
" – Dec 31, ", YEAR_END, ".\n\n",

"Each polygon is a Brazilian municipality (geobr 2020 vintage). Within each ",
"panel, municipalities are coloured if they had at least one day during the ",
"study period with GFED4.1s wildfire-related PM2.5 above the indicated ",
"threshold; the remaining municipalities are shown in light grey. Daily ",
"PM2.5 exceedances were aggregated from monthly municipality-level counts. ",
sprintf("Across thresholds: %s of %s municipalities exceeded 15 µg/m³ ",
        format(n_15, big.mark = ","), format(n_total, big.mark = ",")),
sprintf("at least once; %s exceeded 25 µg/m³; %s exceeded 35 µg/m³. ",
        format(n_25, big.mark = ","), format(n_35, big.mark = ",")),
"State boundaries are drawn in black.\n\n",

"Data sources: wildfire PM2.5 from GFED4.1s (Hu et al. 2025, ESSD, ",
"https://doi.org/10.5194/essd-17-3741-2025); municipality and state ",
"geometries from geobr (IBGE, 2020 vintage).\n"
)

caption_file <- file.path(output_dir, paste0(base_name, "_caption.txt"))
writeLines(caption, caption_file, useBytes = TRUE)
cat("Caption saved to:", caption_file, "\n")
