# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham, mui.k.pham@gmail.com
# Created: 2026-06-09
# Title: Figure 2 — wildfire-related PM2.5 exceedance by municipality and biome
# ---------------------------------------------------------------------------- #
# Description:
# Two-panel figure describing the exposure:
#
#   A — Municipality-level choropleth of the mean number of days per YEAR with
#       GFED fire-sourced PM2.5 above the PRIMARY threshold (25 µg/m³), with
#       biome boundaries and labels overlaid instead of state borders. Uses a
#       colour-blindness-friendly beige -> gold -> red sequential ramp.
#
#   B — Binned share of total exceedance days per municipality-month, faceted
#       by biome. Bars are coloured by the biome palette family (intensity =
#       exceedance-day bin); only panel A uses the beige -> gold -> red ramp.
#
# The two panels are built from different exposure products, each aggregated
# the way that panel needs:
#   * Panel A: pm25_gfed_municip_monthly.rds       (days_above_25)
#   * Panel B: fire_pm25_monthly_municipality.rds  (fire_exceed_25) + biome
#              lookup
# ============================================================================ #

# Setup ------------------------------------------------------------------------
source(here::here("code", "config", "init.R"))

library(patchwork)
suppressPackageStartupMessages({
    library(sf)
    library(geobr)
    library(colorspace)
})

# ==============================================================================
# 0. CONFIG
# ==============================================================================
YEAR_START <- 2003
YEAR_END   <- 2023

THRESHOLD  <- 25                       # primary exposure cutoff (µg/m³)
exceed_col <- paste0("days_above_", THRESHOLD)

# Output canvas (inches). Map (A, ~square at Brazil's aspect) on the left,
# biome bar facet (B, 2 rows x 3 cols) on the right.
OUT_WIDTH    <- 15
OUT_HEIGHT   <- 7
PANEL_WIDTHS <- c(1, 1.45)             # relative widths: map vs bars

# Colour-blindness-friendly beige -> gold -> red sequential ramp. Monotonically
# darkening, warm-only (no green), so luminance carries the signal for
# deuteranopia / protanopia viewers. Replaces the old green -> red ramp.
pm25_palette_cb <- c(
    "#F6E8C3",   # beige
    "#EFC97A",   # gold
    "#E39A36",   # amber-gold
    "#D2691E",   # orange
    "#B22222",   # red
    "#7F0000"    # deep red
)

# ==============================================================================
# 1. PANEL A DATA — mean days/year above threshold (GFED, as in Fig 2 panel B)
# ==============================================================================
GFED_DIR <- file.path(DATA_PROCESSED, "GFED_pm25")

pm25_municip_A <- readRDS(file.path(GFED_DIR, "pm25_gfed_municip_monthly.rds")) %>%
    filter(year >= YEAR_START, year <= YEAR_END)

# Fig 2 convention: sum exceedance days within each year, then average across
# years -> one value per municipality.
municip_avg_A <- pm25_municip_A %>%
    group_by(code_municip7, year) %>%
    summarise(days_year = sum(.data[[exceed_col]], na.rm = TRUE),
              .groups = "drop") %>%
    group_by(code_municip7) %>%
    summarise(mean_days_year = mean(days_year, na.rm = TRUE),
              .groups = "drop")

# ==============================================================================
# 2. PANEL B DATA — binned exceedance-day shares by biome (as in Fig 4 panel B)
# ==============================================================================
# Exceedance-day bins (identical to Fig 4)
bin_breaks <- c(1, 6, 11, 21, 31, Inf)
bin_labels <- c("1-5", "6-10", "11-20", "21-30", "31+")

# Per-biome sequential ramp: light -> base -> dark for the bin intensity. Keyed
# by "<biome>|<bin>". BIOME_COLORS / BIOME_LEVELS come from biome_palette.R.
make_biome_seq <- function(base, n = length(bin_labels)) {
    colorRampPalette(c(
        colorspace::lighten(base, 0.78),
        base,
        colorspace::darken(base, 0.20)
    ))(n)
}

BIN_COLORS <- unlist(lapply(BIOME_LEVELS, function(b) {
    setNames(make_biome_seq(BIOME_COLORS[[b]]),
             paste(b, bin_labels, sep = "|"))
}))

# GFED fire-PM2.5 monthly municipality file (Fig 4 source for panel B).
gfed_exceed <- paste0("fire_exceed_", THRESHOLD)
pm25_municip_B <- readRDS(file.path(
    GFED_DIR, "fire_pm25_monthly_municipality.rds"
)) %>%
    mutate(
        code_municip = as.numeric(substr(as.character(code_muni), 1, 6)),
        year         = as.integer(year)
    ) %>%
    filter(year >= YEAR_START, year <= YEAR_END) %>%
    rename(exceed_days = all_of(gfed_exceed)) %>%
    select(code_municip, year, exceed_days)

biome_lookup <- readRDS(file.path(
    DATA_PROCESSED, "biomes", "municipality_biome_lookup.rds"
)) %>%
    mutate(code_municip = as.numeric(code_municip))

pm25_municip_B <- pm25_municip_B %>%
    left_join(biome_lookup, by = "code_municip") %>%
    filter(!is.na(biome)) %>%
    mutate(biome = factor(biome, levels = BIOME_LEVELS))

binned <- pm25_municip_B %>%
    filter(exceed_days > 0) %>%
    mutate(bin = cut(exceed_days,
        breaks = bin_breaks,
        labels = bin_labels,
        right  = FALSE,
        include.lowest = TRUE)) %>%
    group_by(biome, bin) %>%
    summarise(
        total_days    = sum(exceed_days),
        n_muni_months = dplyr::n(),
        .groups = "drop"
    ) %>%
    group_by(biome) %>%
    mutate(
        share     = total_days / sum(total_days),
        biome_bin = paste(as.character(biome), as.character(bin), sep = "|")
    ) %>%
    ungroup()

# ==============================================================================
# 3. SPATIAL DATA — municipalities, biomes, country outline
# ==============================================================================
cat("Loading municipality shapes (RDS cache / geobr / GitHub fallback)...\n")
munis_sf <- cached_geobr_layer(
    name = "municipality_2020_simplified",
    geobr_call = function(cache) {
        geobr::read_municipality(year = 2020, showProgress = FALSE,
                                 cache = cache)
    },
    urls_fallback = paste0(
        GEOBR_RELEASE_BASE, "/",
        GEOBR_STATE_CODES, "municipality_2020_simplified.gpkg")
)
munis_sf$code_municip7 <- as.numeric(munis_sf$code_muni)

cat("Loading biome shapes (RDS cache / geobr / GitHub fallback)...\n")
biomes_sf <- cached_geobr_layer(
    name = "biomes_2019_simplified",
    geobr_call = function(cache) {
        geobr::read_biomes(year = 2019, showProgress = FALSE, cache = cache)
    },
    urls_fallback = paste0(GEOBR_RELEASE_BASE, "/biomes_2019_simplified.gpkg")
) %>%
    filter(name_biome != "Sistema Costeiro")

cat("Loading country outline (RDS cache / geobr / GitHub fallback)...\n")
country_sf <- cached_geobr_layer(
    name = "country_2020",
    geobr_call = function(cache) {
        geobr::read_country(year = 2020, showProgress = FALSE, cache = cache)
    },
    urls_fallback = paste0(GEOBR_RELEASE_BASE, "/country_2020.gpkg")
)

# Match CRS and repair geometry (biome polygons carry degenerate edges). Save /
# restore the s2 flag so the toggle does not leak to later sf calls.
biomes_sf  <- sf::st_transform(biomes_sf,  sf::st_crs(munis_sf))
country_sf <- sf::st_transform(country_sf, sf::st_crs(munis_sf))
prev_s2 <- sf::sf_use_s2()
sf::sf_use_s2(FALSE)
biomes_sf  <- sf::st_make_valid(biomes_sf)
munis_sf   <- sf::st_make_valid(munis_sf)
country_sf <- sf::st_make_valid(country_sf)

# Biome label anchors: point_on_surface stays inside each polygon. The thin
# Mata Atlantica coastal strip anchors near the east coast, so its long name
# runs past the map crop — nudge it inland (west + down) so it fits.
biome_label_coords <- biomes_sf %>%
    sf::st_point_on_surface() %>%
    { cbind(data.frame(name_biome = as.character(.$name_biome)),
            sf::st_coordinates(.)) } %>%
    dplyr::rename(x = X, y = Y) %>%
    dplyr::mutate(
        x = x + ifelse(grepl("Mata Atl", name_biome), -3.5, 0),
        y = y + ifelse(grepl("Mata Atl", name_biome), -2.5, 0)
    )
sf::sf_use_s2(prev_s2)

# ==============================================================================
# 4. PANEL A — municipality choropleth + biome boundaries + labels
# ==============================================================================
map_data_muni <- munis_sf %>% left_join(municip_avg_A, by = "code_municip7")

# Upper limit = 99th percentile rounded up to the nearest 10 (Fig 2 convention).
# Values above are squished into the top colour; the top legend tick gets a "+".
upper       <- quantile(map_data_muni$mean_days_year, 0.99, na.rm = TRUE)
upper       <- ceiling(upper / 10) * 10
is_squished <- any(map_data_muni$mean_days_year > upper, na.rm = TRUE)

map_legend_lab <- bquote("Mean days/year > " * .(THRESHOLD) ~ "µg/m"^3)

# White halo behind biome labels (8 white copies at small offsets + 1 dark copy
# on top) so labels stay readable while the biome borders behind them show.
HALO_OFFSET <- 0.12
halo_grid <- expand.grid(
    dx = c(-HALO_OFFSET, 0, HALO_OFFSET),
    dy = c(-HALO_OFFSET, 0, HALO_OFFSET)
)
halo_grid <- halo_grid[!(halo_grid$dx == 0 & halo_grid$dy == 0), ]
halo_layers <- lapply(seq_len(nrow(halo_grid)), function(i) {
    geom_text(
        data = biome_label_coords,
        aes(x = x, y = y, label = name_biome),
        nudge_x = halo_grid$dx[i], nudge_y = halo_grid$dy[i],
        size = 3.6, fontface = "bold", color = "white"
    )
})

p_map_A <- ggplot() +
    geom_sf(data = map_data_muni, aes(fill = mean_days_year), color = NA) +
    geom_sf(data = biomes_sf,  fill = NA, color = "black", linewidth = 0.55) +
    geom_sf(data = country_sf, fill = NA, color = "black", linewidth = 0.9) +
    halo_layers +
    geom_text(
        data = biome_label_coords,
        aes(x = x, y = y, label = name_biome),
        size = 3.6, fontface = "bold", color = "grey15"
    ) +
    scale_fill_gradientn(
        colours  = pm25_palette_cb,
        name     = map_legend_lab,
        na.value = "grey90",
        limits   = c(0, upper),
        oob      = scales::squish,
        labels   = function(x) {
            lbl <- format(round(x), trim = TRUE)
            if (is_squished && length(lbl) > 0) {
                lbl[length(lbl)] <- paste0(lbl[length(lbl)], "+")
            }
            lbl
        }
    ) +
    coord_sf(xlim = c(-74.2, -34.4), ylim = c(-33.9, 5.4), expand = FALSE) +
    guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
    theme_void(base_size = 13) +
    theme(
        legend.position   = "bottom",
        legend.key.width  = unit(1.8, "cm"),
        legend.key.height = unit(0.4, "cm"),
        legend.title      = element_text(size = 12),
        legend.text       = element_text(size = 11),
        plot.background   = element_rect(fill = "white", color = NA),
        plot.margin       = margin(4, 4, 4, 4)
    )

# ==============================================================================
# 5. PANEL B — binned share of total exceedance days, faceted by biome
# ==============================================================================
p_bars_B <- ggplot(binned, aes(x = bin, y = share, fill = biome_bin)) +
    geom_col(width = 0.7, color = "black") +
    geom_text(aes(label = sprintf("%.0f%%", 100 * share)),
        vjust = -0.4, size = 3, color = "grey20") +
    facet_wrap(~ biome, nrow = 2, axes = "all_x") +
    scale_fill_manual(values = BIN_COLORS, guide = "none") +
    scale_y_continuous(labels = scales::percent,
        expand = expansion(mult = c(0, 0.15))) +
    labs(
        x = sprintf("Days per municipality-month with PM2.5 > %d µg/m³ (binned)",
                    THRESHOLD),
        y = "Share of high-exposure days (non-zero months only)"
    ) +
    theme_classic(base_size = 12) +
    theme(
        strip.background = element_rect(fill = "white", color = NA),
        strip.text       = element_text(face = "bold"),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background  = element_rect(fill = "white", color = NA),
        panel.grid       = element_blank(),
        panel.border     = element_blank(),
        axis.line        = element_line(color = "grey30")
    )

# ==============================================================================
# 6. COMPOSE + SAVE
# ==============================================================================
composite <- p_map_A + p_bars_B +
    plot_layout(widths = PANEL_WIDTHS) +
    plot_annotation(
        tag_levels = "A",
        theme = theme(plot.tag = element_text(face = "bold", size = 16))
    )

output_dir <- file.path(FIGURES, "manuscript", "Figure2")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

file_suffix <- paste0("GFED_T", THRESHOLD, "_", YEAR_START, "_", YEAR_END)
base_name   <- paste0("Fig2_GFED_exceedance_biome_map_bars_", file_suffix)

ggsave(
    plot     = composite,
    filename = file.path(output_dir, paste0(base_name, ".png")),
    width    = OUT_WIDTH,
    height   = OUT_HEIGHT,
    dpi      = FIGURE_DPI,
    bg       = "white"
)

cat("\nFigure 2 saved to:",
    file.path(output_dir, paste0(base_name, ".png")), "\n")

# ==============================================================================
# 7. FIGURE CAPTION (saved alongside as .txt)
# ==============================================================================
caption_lines <- c(
    paste0(
        "Figure 2. Wildfire-attributable PM2.5 exceedance days across Brazilian ",
        "biomes, Jan 1, 2003 - Dec 1, 2023."
    ),
    "",
    paste0(
        "(A) Municipality-level choropleth of the mean number of days per year ",
        "with GFED fire-sourced PM2.5 above the primary threshold of 25 ",
        "µg/m³. For each municipality, monthly exceedance counts were ",
        "summed to annual totals and averaged across years. The colour scale ",
        "uses a colour-blindness-friendly beige-to-red sequential ramp. The ",
        "upper limit is the 99th percentile of municipality values (rounded up ",
        "to the nearest 10); municipalities above this cap are rendered in the ",
        "top colour and the top legend tick is annotated with \"+\". Biome ",
        "boundaries (black, IBGE classification) are overlaid and labelled; the ",
        "national outline is drawn in heavier black."
    ),
    "",
    paste0(
        "(B) Distribution of binned exceedance days per municipality-month, ",
        "restricted to non-zero months and stratified by biome. Bars show the ",
        "percentage of high-exposure days falling into each bin (1-5, 6-10, ",
        "11-20, 21-30, >=31 days/month above 25 µg/m³). Bars are ",
        "coloured by the canonical biome palette (one colour family per biome, ",
        "intensity increasing with the exceedance-day bin)."
    ),
    "",
    paste0(
        "Data source: fire-sourced PM2.5 from the Global Fire Emissions Database ",
        "(GFED4.1s; Hu et al. 2025, https://doi.org/10.5194/essd-17-3741-2025). ",
        "Municipality and biome boundaries: geobr (IBGE, 2020 / 2019 vintage)."
    )
)

writeLines(
    caption_lines,
    con = file.path(output_dir, paste0(base_name, "_caption.txt"))
)
cat("✓ Caption written to:",
    file.path(output_dir, paste0(base_name, "_caption.txt")), "\n")
