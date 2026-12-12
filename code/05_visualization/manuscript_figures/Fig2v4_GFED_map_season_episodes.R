# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-12-12 (from Fig2v3_GFED_exceedance_biome_map_ccdf.R)
# Title: Figure 2 - exceedance map + high-exposure episode duration by
#        biome + seasonal cycle by biome
# ---------------------------------------------------------------------------- #
# Description:
#   A - Municipality-level choropleth of mean days per year above 25 µg/m³
#       (unchanged from Fig 2 v2/v3).
#   B - High-exposure episode duration by biome: proportion of the biome's
#       high-exposure days that belong to episodes lasting >= d days
#       (day-weighted survival curve). An episode is a run of high-exposure
#       days in a municipality; runs separated by GAP_TOL clean day(s) are
#       merged. Duration = number of high-exposure days in the episode.
#       Dashed line + labels at the 14-day exposure contrast.
#   C - Seasonal cycle by biome: mean number of high-exposure days per
#       municipality in each calendar month, one thin grey line per year
#       (2003-2023) and the 21-year mean in the biome colour. Shared
#       square-root y-axis so low-exposure biomes stay visible. Includes all
#       municipality-months (zeros too).
#
# Episodes are computed inline here with the same rule as
# identify_smoke_events(): runs separated by at most GAP_TOL clean days are
# merged, and the duration is the number of high-exposure days.
#
# Data:
#   A: GFED_pm25/pm25_gfed_municip_monthly.rds (days_above_25)
#   B: GFED_pm25/fire_pm25_monthly_municipality.rds (fire_exceed_25)
#   C: GFED_pm25/pm25_gfed_municip_daily.parquet (mean_pm25)
#   Biomes: biomes/municipality_biome_lookup.rds
# ============================================================================ #

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

library(patchwork)
suppressPackageStartupMessages({
    library(sf)
    library(geobr)
    library(colorspace)
    library(data.table)
    library(arrow)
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
OUT_HEIGHT   <- 12

CONTRAST_DAYS <- 14                    # exposure contrast of all effect estimates
GAP_TOL       <- 1L                    # clean days bridged within a high-exposure episode
EPISODE_XMAX  <- 45                    # panel B x-axis limit (days)

# Biome order for panels B and C: by exposure (share of high-exposure days in
# episodes >= 14 days), not the project-wide BIOME_LEVELS order, so the legend
# and facets read in the same order as the curves. Local to this figure.
FIG2_BIOME_ORDER <- c("Amazônia", "Pantanal", "Cerrado", "Caatinga",
                      "Mata Atlântica", "Pampa")
stopifnot(setequal(FIG2_BIOME_ORDER, BIOME_LEVELS))


# Optional schematic "arc of deforestation" annotation on panel A.
# Off by default; run with SHOW_ARC=1 to write a separate
# "_arc_review" figure + caption without touching the canonical outputs.
# The arc has no official boundary: the curve is an APPROXIMATE, hand-placed
# guide through the agricultural-frontier belt along the eastern and southern
# margin of the Amazon (lon, lat waypoints below), not a data-derived outline.
SHOW_ARC <- identical(Sys.getenv("SHOW_ARC"), "1")
ARC_WAYPOINTS <- data.frame(
    place = c("Paragominas (PA)", "Maraba (PA)", "Sao Felix do Xingu (PA)",
              "Alta Floresta (MT)", "Juina / Vilhena (MT/RO)",
              "Ariquemes (RO)", "Rio Branco (AC)"),
    x = c(-47.4, -49.5, -52.5, -56.5, -60.5, -64.0, -68.0),
    y = c( -3.0,  -6.0,  -9.0, -10.8, -11.0, -9.9,  -9.9)
)
ARC_COLOR <- "#12355B"                 # dark blue: contrasts with warm ramp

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
# 1. PANEL A DATA - mean days/year above threshold (GFED, as in Fig 2 panel B)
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
# 2. PANEL B (episodes) + C (seasonal cycle) DATA
# ==============================================================================
biome_lookup <- as.data.table(readRDS(file.path(
    DATA_PROCESSED, "biomes", "municipality_biome_lookup.rds"
)))[, code_municip := as.numeric(code_municip)]

# --- C: seasonal cycle (monthly file, all municipality-months) ----------------
monthly_B <- as.data.table(readRDS(file.path(
    GFED_DIR, "fire_pm25_monthly_municipality.rds"
)))[year >= YEAR_START & year <= YEAR_END]
monthly_B[, code_municip := as.numeric(substr(as.character(code_muni), 1, 6))]
monthly_B <- merge(monthly_B, biome_lookup[, .(code_municip, biome)],
                   by = "code_municip")
monthly_B[, biome := factor(biome, levels = FIG2_BIOME_ORDER)]
exceed_col_B <- paste0("fire_exceed_", THRESHOLD)

season_year <- monthly_B[, .(days = mean(get(exceed_col_B), na.rm = TRUE)),
                         by = .(biome, year, month)]
season_mean <- season_year[, .(days = mean(days)), by = .(biome, month)]

# Optional (PANELC_P90=1, preview): 90th percentile ACROSS MUNICIPALITIES of
# each municipality's mean number of high-exposure days in that calendar month
# (mean over 2003-2023). Shows how exposed the most-exposed municipalities are,
# which the biome mean (pulled down by many zero municipalities) hides.
PANELC_P90 <- identical(Sys.getenv("PANELC_P90"), "1")
season_p90 <- monthly_B[, .(d = mean(get(exceed_col_B), na.rm = TRUE)),
                        by = .(biome, code_municip, month)][
    , .(days = as.numeric(quantile(d, 0.90))), by = .(biome, month)]

# --- B: high-exposure episodes from daily data --------------------------------
daily_C <- arrow::open_dataset(file.path(
    GFED_DIR, "pm25_gfed_municip_daily.parquet"
)) |>
    dplyr::select(date, code_municip7, mean_pm25) |>
    dplyr::collect() |>
    as.data.table()
daily_C <- daily_C[mean_pm25 > THRESHOLD &
                   lubridate::year(date) >= YEAR_START &
                   lubridate::year(date) <= YEAR_END,
                   .(code_municip7, date)]
setorder(daily_C, code_municip7, date)
# New episode when the gap to the previous high-exposure day exceeds
# GAP_TOL clean days.
daily_C[, gap := as.integer(date - shift(date)), by = code_municip7]
daily_C[, episode := cumsum(is.na(gap) | gap > GAP_TOL + 1L), by = code_municip7]
episodes <- daily_C[, .(start = min(date), end = max(date), n_days = .N),
                    by = .(code_municip7, episode)]
episodes[, code_municip := as.numeric(substr(as.character(code_municip7), 1, 6))]
episodes <- merge(episodes, biome_lookup[, .(code_municip, biome)],
                  by = "code_municip")
episodes[, biome := factor(biome, levels = FIG2_BIOME_ORDER)]
episodes[, n_days := as.numeric(n_days)]

grid_C <- seq_len(EPISODE_XMAX)
episode_curve <- episodes[, .(
    d     = grid_C,
    share = vapply(grid_C, function(k) sum(n_days[n_days >= k]) / sum(n_days),
                   numeric(1))
), by = biome]

episode_summary <- episodes[, .(
    n_episodes        = .N,
    n_days            = sum(n_days),
    median_episode    = median(n_days),
    dayweighted_median = as.numeric(rep(sort(n_days), sort(n_days))[ceiling(sum(n_days) / 2)]),
    pct_days_ge_contrast = 100 * sum(n_days[n_days >= CONTRAST_DAYS]) / sum(n_days)
), by = biome]

# ==============================================================================
# 3. SPATIAL DATA - municipalities, biomes, country outline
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
# runs past the map crop - nudge it inland (west + down) so it fits.
biome_label_coords <- biomes_sf %>%
    sf::st_point_on_surface() %>%
    { cbind(data.frame(name_biome = as.character(.$name_biome)),
            sf::st_coordinates(.)) } %>%
    dplyr::rename(x = X, y = Y) %>%
    dplyr::mutate(
        x = x + ifelse(grepl("Mata Atl", name_biome), -4.6, 0),
        y = y + ifelse(grepl("Mata Atl", name_biome), -2.5, 0)
    )
sf::sf_use_s2(prev_s2)

# ==============================================================================
# 4. PANEL A - municipality choropleth + biome boundaries + labels
# ==============================================================================
map_data_muni <- munis_sf %>% left_join(municip_avg_A, by = "code_municip7")

# Upper limit = 99th percentile rounded up to the nearest 10 (Fig 2 convention).
# Values above are squished into the top colour; the top legend tick gets a "+".
upper       <- quantile(map_data_muni$mean_days_year, 0.99, na.rm = TRUE)
upper       <- ceiling(upper / 10) * 10
is_squished <- any(map_data_muni$mean_days_year > upper, na.rm = TRUE)

# Same wording as panel C ("high-exposure days", period stated), with the
# threshold that defines a high-exposure day (first use in the figure).
map_legend_lab <- bquote(atop(
    displaystyle("Mean number of high-exposure days, " *
                 .(YEAR_START) * "\u2013" * .(YEAR_END)),
    displaystyle("(days with wildfire-related PM"[2.5] * " > " *
                 .(THRESHOLD) ~ mu * "g/m"^3 * ")")))

# White halo behind biome labels (8 white copies at small offsets + 1 dark copy
# on top) so labels stay readable while the biome borders behind them show.
BIOME_LABEL_SIZE <- 4.6
HALO_OFFSET <- 0.15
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
        size = BIOME_LABEL_SIZE, fontface = "bold", color = "white"
    )
})

# Schematic arc of deforestation (only when SHOW_ARC): smooth curve through
# the waypoints (spline over cumulative chord length), dashed dark-blue line on
# a white casing so it reads over both the fill and the black biome borders.
arc_layers <- NULL
if (SHOW_ARC) {
    arc_t <- c(0, cumsum(sqrt(diff(ARC_WAYPOINTS$x)^2 + diff(ARC_WAYPOINTS$y)^2)))
    arc_curve <- data.frame(
        x = stats::spline(arc_t, ARC_WAYPOINTS$x, n = 200)$y,
        y = stats::spline(arc_t, ARC_WAYPOINTS$y, n = 200)$y
    )
    # Label follows the curve: each character is placed on a copy of the curve
    # offset to its Amazon (inner) side and rotated to the local tangent, so
    # the text bends with the dashed line. Done by hand (no geomtextpath
    # dependency). The text sits on the north-eastern arm + start of the bend,
    # well away from the "Amazonia" biome label.
    ARC_LABEL        <- "Arc of deforestation"
    ARC_LABEL_OFFSET <- 0.95           # degrees between line and text centre
    ARC_LABEL_LENGTH <- 10.6           # degrees of curve the text occupies
    ARC_LABEL_END    <- 0.6            # degrees short of the NE tip
    ARC_LABEL_SIZE   <- 3.6

    # Curve reordered west -> east so the text reads left to right; the
    # left-hand normal then points to the Amazon side.
    cv  <- arc_curve[rev(seq_len(nrow(arc_curve))), ]
    tx  <- stats::splinefun(seq_len(nrow(cv)), cv$x)(seq_len(nrow(cv)), deriv = 1)
    ty  <- stats::splinefun(seq_len(nrow(cv)), cv$y)(seq_len(nrow(cv)), deriv = 1)
    tn  <- sqrt(tx^2 + ty^2)
    off <- data.frame(x = cv$x - ARC_LABEL_OFFSET * ty / tn,
                      y = cv$y + ARC_LABEL_OFFSET * tx / tn)
    off_s <- c(0, cumsum(sqrt(diff(off$x)^2 + diff(off$y)^2)))

    # Character advance widths (relative), measured on a null device.
    arc_chars <- strsplit(ARC_LABEL, "")[[1]]
    grDevices::pdf(NULL)
    graphics::plot.new()
    char_w <- graphics::strwidth(arc_chars, units = "inches", font = 3)
    grDevices::dev.off()
    char_w   <- char_w / sum(char_w) * ARC_LABEL_LENGTH
    char_mid <- cumsum(char_w) - char_w / 2
    char_s   <- max(off_s) - ARC_LABEL_END - ARC_LABEL_LENGTH + char_mid

    # coord_sf on lon/lat stretches y by 1 / cos(mid-latitude of the panel).
    y_stretch <- 1 / cos(mean(c(-33.9, 5.4)) * pi / 180)
    arc_label <- data.frame(
        label = arc_chars,
        x     = stats::approx(off_s, off$x, char_s)$y,
        y     = stats::approx(off_s, off$y, char_s)$y,
        angle = atan2(stats::approx(off_s, ty / tn, char_s)$y * y_stretch,
                      stats::approx(off_s, tx / tn, char_s)$y) * 180 / pi
    )
    arc_label <- arc_label[arc_label$label != " ", ]

    arc_halo <- lapply(seq_len(nrow(halo_grid)), function(i) {
        geom_text(data = arc_label,
                  aes(x = x, y = y, label = label, angle = angle),
                  nudge_x = halo_grid$dx[i], nudge_y = halo_grid$dy[i],
                  size = ARC_LABEL_SIZE, fontface = "italic", color = "white")
    })
    arc_layers <- c(
        list(
            geom_path(data = arc_curve, aes(x = x, y = y),
                      color = "white", linewidth = 2.4, lineend = "round"),
            geom_path(data = arc_curve, aes(x = x, y = y),
                      color = ARC_COLOR, linewidth = 1.2, linetype = "22",
                      lineend = "butt")
        ),
        arc_halo,
        list(geom_text(data = arc_label,
                       aes(x = x, y = y, label = label, angle = angle),
                       size = ARC_LABEL_SIZE, fontface = "italic",
                       color = ARC_COLOR))
    )
}

p_map_A <- ggplot() +
    geom_sf(data = map_data_muni, aes(fill = mean_days_year), color = NA) +
    geom_sf(data = biomes_sf,  fill = NA, color = "black", linewidth = 0.55) +
    geom_sf(data = country_sf, fill = NA, color = "black", linewidth = 0.9) +
    halo_layers +
    geom_text(
        data = biome_label_coords,
        aes(x = x, y = y, label = name_biome),
        size = BIOME_LABEL_SIZE, fontface = "bold", color = "grey15"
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
    arc_layers +
    coord_sf(xlim = c(-74.2, -34.4), ylim = c(-33.9, 5.4), expand = FALSE) +
    guides(fill = guide_colorbar(title.position = "top", title.hjust = 0.5)) +
    theme_void(base_size = 13) +
    theme(
        legend.position   = "bottom",
        legend.key.width  = unit(1.8, "cm"),
        legend.key.height = unit(0.4, "cm"),
        legend.title      = element_text(size = 14),
        legend.text       = element_text(size = 12),
        plot.background   = element_rect(fill = "white", color = NA),
        plot.margin       = margin(4, 4, 4, 4)
    )

# ==============================================================================
# 5. PANELS B (episodes) + C (seasonal cycle)
# ==============================================================================
LINE_COLORS <- setNames(colorspace::darken(BIOME_COLORS, 0.15), names(BIOME_COLORS))
# Text sizes (pt): tick labels >= the panel C month labels; axis / legend
# titles 2 pt larger. Used by all panels incl. the map colour bar.
AXIS_TEXT_SIZE  <- 12
AXIS_TITLE_SIZE <- 14

panel_theme <- theme_classic(base_size = 13) +
    theme(axis.text          = element_text(size = AXIS_TEXT_SIZE),
          axis.title         = element_text(size = AXIS_TITLE_SIZE),
          axis.line          = element_line(colour = "grey30"),
          panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
          plot.background    = element_rect(fill = "white", colour = NA))
month_lab <- c("J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D")
LEGEND_TEXT_SIZE <- 15          # biome legend (B) and facet titles (C)

# Key for the two line types: linetype is mapped to a constant per layer (both
# solid) only so that a legend is drawn; override.aes gives each key the grey /
# dark appearance (the coloured mean differs by biome, so its key is neutral).
# With the p90 line the y-axis names the quantity and the key names the
# statistic (the p90 line is not a mean, so "Mean number ..." on the axis
# would mislabel it).
SEASON_KEY <- if (PANELC_P90) {
    c(year = "Mean across municipalities, individual years",
      mean = "Mean across municipalities, 2003\u20132023",
      p90  = "90th percentile across municipalities, 2003\u20132023")
} else {
    c(year = "Individual years", mean = "Mean, 2003\u20132023")
}
SEASON_Y_LAB <- if (PANELC_P90) "High-exposure days\nper municipality" else
    "Mean number of high-exposure\ndays per municipality"

p_season_C <- ggplot() +
    geom_line(data = season_year,
              aes(month, days, group = year, linetype = SEASON_KEY[["year"]]),
              colour = "grey65", linewidth = 0.45, alpha = 0.8) +
    geom_line(data = season_mean,
              aes(month, days, colour = biome, linetype = SEASON_KEY[["mean"]]),
              linewidth = 1.7) +
    {if (PANELC_P90) geom_line(data = season_p90,
              aes(month, days, colour = biome, linetype = SEASON_KEY[["p90"]]),
              linewidth = 1.2)} +
    facet_wrap(~ biome, nrow = 1) +
    scale_colour_manual(values = LINE_COLORS, guide = "none") +
    scale_linetype_manual(
        values = setNames(c("solid", "solid", "11")[seq_along(SEASON_KEY)], SEASON_KEY),
        breaks = unname(SEASON_KEY), name = NULL,
        guide  = guide_legend(ncol = if (PANELC_P90) 1 else NULL,
                              override.aes = list(
            colour    = c("grey65", "grey20", "grey20")[seq_along(SEASON_KEY)],
            linewidth = c(0.6, 1.7, 1.2)[seq_along(SEASON_KEY)], alpha = 1))
    ) +
    scale_x_continuous(breaks = 1:12, labels = month_lab,
                       expand = expansion(add = 0.3)) +
    scale_y_sqrt(breaks = c(0, 0.5, 2, 5, 10, 20),
                 labels = function(b) format(b, drop0trailing = TRUE, trim = TRUE),
                 expand = expansion(mult = c(0, 0.03))) +
    labs(x = "Calendar month",
         y = SEASON_Y_LAB) +
    panel_theme +
    theme(strip.background      = element_blank(),
          strip.text            = element_text(size = LEGEND_TEXT_SIZE),
          axis.text.x           = element_text(size = AXIS_TEXT_SIZE),
          panel.spacing.x       = unit(1.2, "lines"),
          legend.position       = "bottom",
          legend.justification  = "center",
          legend.direction      = "horizontal",
          legend.text           = element_text(size = LEGEND_TEXT_SIZE),
          legend.key.width      = unit(1.6, "cm"),
          legend.margin         = margin(0, 0, 0, 0),
          legend.box.spacing    = unit(8, "pt"),
          plot.margin           = margin(5.5, 5.5, 10, 5.5))

# Labels at the 14-day contrast, stacked with a minimum gap from the bottom.
at_contrast <- episode_curve[d == CONTRAST_DAYS]
at_contrast[, lab := ifelse(share > 0 & share < 0.01,
                            sprintf("%.1f%%", 100 * share),
                            sprintf("%.0f%%", 100 * share))]
setorder(at_contrast, share)
lab_y <- numeric(nrow(at_contrast))
for (i in seq_len(nrow(at_contrast))) {
    lab_y[i] <- max(at_contrast$share[i],
                    if (i == 1) 0.035 else lab_y[i - 1] + 0.06)
}
at_contrast[, label_y := lab_y]
LABEL_X <- CONTRAST_DAYS - 1.6

p_episode_B <- ggplot(episode_curve, aes(d, share, colour = biome)) +
    geom_vline(xintercept = CONTRAST_DAYS, linetype = "dashed",
               colour = "grey40", linewidth = 0.5) +
    geom_step(linewidth = 1.4, key_glyph = draw_key_path) +
    geom_point(data = at_contrast, size = 2.6, show.legend = FALSE) +
    geom_segment(data = at_contrast,
                 aes(x = LABEL_X, xend = d, y = label_y, yend = share),
                 colour = "grey55", linewidth = 0.3) +
    geom_label(data = at_contrast, aes(x = LABEL_X, y = label_y, label = lab),
               hjust = 1, size = AXIS_TEXT_SIZE / .pt, fill = scales::alpha("white", 0.9),
               linewidth = 0, label.padding = unit(0.1, "lines"),
               show.legend = FALSE) +
    scale_colour_manual(values = LINE_COLORS, name = "Biome") +
    scale_x_continuous(breaks = c(1, 7, 14, 21, 28, 35, 45),
                       limits = c(1, EPISODE_XMAX),
                       expand = expansion(add = 0.5)) +
    scale_y_continuous(labels = scales::percent, limits = c(0, 1),
                       breaks = seq(0, 1, 0.25),
                       expand = expansion(mult = c(0.01, 0.02))) +
    labs(x = expression("High-exposure episode duration, " * italic(d) * " (days)"),
         y = expression("Proportion of high-exposure days in episodes of" >= italic(d) ~ "days")) +
    panel_theme +
    theme(legend.position        = "inside",
          legend.position.inside = c(0.98, 0.98),
          legend.justification   = c(1, 1),
          legend.background      = element_rect(fill = "white", colour = NA),
          legend.title           = element_text(size = 16),
          legend.text            = element_text(size = LEGEND_TEXT_SIZE),
          legend.key.width       = unit(1.1, "cm"),
          legend.key.height      = unit(0.7, "cm"))

# ==============================================================================
# 6. COMPOSE + SAVE
# ==============================================================================
# Map and episode-duration panel side by side on top; seasonal facets across
# the bottom. Tags follow reading order: A map, B episodes, C seasonal cycle.
composite <- (p_map_A | p_episode_B) / p_season_C +
    plot_layout(heights = c(1.55, 1)) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(size = 16))

output_dir <- file.path(FIGURES, "manuscript", "Figure2")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
file_suffix <- paste0("GFED_T", THRESHOLD, "_", YEAR_START, "_", YEAR_END)
base_name   <- paste0("Fig2v4_GFED_map_season_episodes_", file_suffix,
                      if (SHOW_ARC) "_arc_review" else "",
                      if (PANELC_P90) "_p90_PREVIEW" else "")

ggsave(plot = composite,
       filename = file.path(output_dir, paste0(base_name, ".png")),
       width = OUT_WIDTH, height = OUT_HEIGHT, dpi = FIGURE_DPI, bg = "white")

fwrite(season_year[order(biome, year, month)],
       file.path(output_dir, paste0(base_name, "_panelC_season_by_year.csv")))
fwrite(season_mean[order(biome, month)],
       file.path(output_dir, paste0(base_name, "_panelC_season_mean.csv")))
fwrite(episode_curve[order(biome, d)],
       file.path(output_dir, paste0(base_name, "_panelB_episode_curve.csv")))
fwrite(episode_summary[order(biome)],
       file.path(output_dir, paste0(base_name, "_panelB_episode_summary.csv")))

# Underlying numbers for panel A (one row per municipality; uncapped value -
# the map colour scale is capped at the 99th percentile, see caption). Same
# columns as the v2 writer, read by SourceData_workbook.R.
write.csv(
    map_data_muni %>%
        sf::st_drop_geometry() %>%
        dplyr::mutate(mean_days_per_year = round(mean_days_year, 3)) %>%
        dplyr::select(dplyr::any_of(c("code_municip7", "name_muni", "abbrev_state",
                                      "mean_days_per_year"))) %>%
        dplyr::arrange(code_municip7),
    file.path(output_dir, paste0(base_name, "_panelA_data.csv")),
    row.names = FALSE
)

cat("\n\u2713 Figure 2 v4 saved to:",
    file.path(output_dir, paste0(base_name, ".png")), "\n")

# ==============================================================================
# 7. CAPTION (as in the manuscript; results-free)
# ==============================================================================
caption_lines <- c(
    "Figure 2. Spatial and temporal patterns of wildfire-related PM2.5 exposure in Brazil, Jan 1, 2003 \u2013 Dec 31, 2023.",
    "",
    paste0(
        "(A) Municipality-level choropleth of the mean number of days per year ",
        "with wildfire-related PM2.5 above the primary threshold of 25 \u00b5g/m\u00b3 ",
        "(high-exposure days). For each municipality, monthly exceedance counts ",
        "were summed to annual totals and averaged across years. The upper limit ",
        "is the 99th percentile of municipality values (rounded up to the nearest ",
        "10); municipalities above this cap are rendered in the top colour and the ",
        "top legend tick is annotated with \"+\". Biome boundaries (black, IBGE ",
        "classification) are overlaid and labelled. The dashed line marks the ",
        "approximate position of the arc of deforestation, the belt of agricultural ",
        "frontier expansion along the eastern and southern margins of the Amazon. ",
        "It is a schematic guide and not an official boundary."
    ),
    "",
    paste0(
        "(B) Duration of high-exposure episodes by biome. A high-exposure ",
        "episode is a run of consecutive high-exposure days in a municipality, ",
        "where runs ",
        "separated by a single day below the threshold were merged. Each line ",
        "shows the proportion of the biome's high-exposure days that occurred ",
        "in episodes lasting at least d days. The dashed line marks 14 days, ",
        "the exposure contrast for which all effect estimates are reported, ",
        "and the labels give the proportion of high-exposure days in episodes ",
        "of at least 14 days."
    ),
    "",
    paste0(
        "(C) Seasonal cycle of high-exposure days by biome. For each calendar ",
        "month, the number of high-exposure days was averaged across all ",
        "municipalities in the biome, including those without a high-exposure ",
        "day. Thin grey lines show individual years and the coloured line shows ",
        "the mean across years. The y-axis is on a square-root scale, and tick ",
        "labels give the untransformed number of days."
    )
)
writeLines(caption_lines,
           file.path(output_dir, paste0(base_name, "_caption.txt")))
