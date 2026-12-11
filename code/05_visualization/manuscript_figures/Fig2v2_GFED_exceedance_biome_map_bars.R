# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-06-09
# Title: Figure 2 v2 — GFED exceedance biome map (primary threshold 25) +
#        biome exceedance-day share bars
# ---------------------------------------------------------------------------- #
# Description:
# Reworked Figure 2 combining two existing panels into a single 2-panel figure:
#
#   A — Municipality-level choropleth of the mean number of days per YEAR with
#       GFED fire-sourced PM2.5 above the PRIMARY threshold (25 µg/m³). This is
#       the threshold-25 map from the current Figure 2 panel B
#       (Fig2_GFED_composite_map_timeseries_exceedance.R), but with BIOME
#       boundaries + labels overlaid (poster style) instead of state borders,
#       and recoloured with a colour-blindness-friendly beige -> gold -> red
#       sequential ramp (replaces the green -> red ramp).
#
#   B — Binned share of total exceedance days per municipality-month, faceted
#       by biome. Identical to Figure 4 panel B
#       (Fig4_biome_4panel_panel_results.R): bars are coloured by the canonical
#       biome palette family (intensity = exceedance-day bin) and are NOT
#       recoloured — only the map (panel A) uses the beige -> gold -> red ramp.
#
# Each panel keeps its own original data pipeline so it faithfully reproduces
# the source figure:
#   * Panel A: pm25_gfed_municip_monthly.rds  (days_above_25)  — as Fig 2.
#   * Panel B: fire_pm25_monthly_municipality.rds (fire_exceed_25) + biome
#              lookup — as Fig 4.
# ============================================================================ #

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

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

# Optional schematic "arc of deforestation" annotation on panel A (reviewer
# R4-M1). Off by default; run with SHOW_ARC=1 to write a separate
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
# Exceedance-day bins. The top bin is open-ended (>= 21 days) so that 30- and
# 31-day months are treated alike (reviewer comment R3-7c; the former ">= 31"
# bin could only contain 31-day months).
bin_breaks <- c(1, 6, 11, 21, Inf)
bin_labels <- c("1-5", "6-10", "11-20", "\u226521")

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
        # share       = of all high-exposure DAYS in the biome, the fraction that
        #               fell in municipality-months of this bin (plotted, y-axis)
        # share_months = of all municipality-months with >= 1 high-exposure day,
        #               the fraction in this bin (reported in the data CSV)
        share        = total_days / sum(total_days),
        share_months = n_muni_months / sum(n_muni_months),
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
    arc_layers +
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
        x = sprintf("High-exposure days in the municipality-month (PM2.5 > %d µg/m³)",
                    THRESHOLD),
        y = "Proportion of all high-exposure days in the biome"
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
base_name   <- paste0("Fig2v2_GFED_exceedance_biome_map_bars_", file_suffix,
                      if (SHOW_ARC) "_arc_review" else "")

ggsave(
    plot     = composite,
    filename = file.path(output_dir, paste0(base_name, ".png")),
    width    = OUT_WIDTH,
    height   = OUT_HEIGHT,
    dpi      = FIGURE_DPI,
    bg       = "white"
)

# Underlying numbers for panel B (both the plotted day share and the share of
# exposed municipality-months, which is what the Results text should cite when
# it speaks of municipality-months).
write.csv(
    binned %>% dplyr::transmute(biome, bin = as.character(bin), total_days,
                                n_muni_months,
                                share_of_days_pct   = round(100 * share, 1),
                                share_of_months_pct = round(100 * share_months, 1)),
    file.path(output_dir, paste0(base_name, "_panelB_data.csv")),
    row.names = FALSE
)

# Underlying numbers for panel A (one row per municipality; uncapped value -
# the map colour scale is capped at the 99th percentile, see caption).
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

cat("\n✓ Figure 2 v2 saved to:",
    file.path(output_dir, paste0(base_name, ".png")), "\n")

# ==============================================================================
# 7. FIGURE CAPTION (saved alongside as .txt)
# ==============================================================================
caption_lines <- c(
    paste0(
        "Figure 2. Wildfire-attributable PM2.5 exceedance days across Brazilian ",
        "biomes, Jan 1, 2003 - Dec 31, 2023."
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
        "national outline is drawn in heavier black.",
        if (SHOW_ARC) paste0(
            " The dashed blue line marks the approximate position of the arc ",
            "of deforestation, the belt of agricultural frontier expansion ",
            "along the eastern and southern margins of the Amazon; it is a ",
            "schematic guide and not an official boundary."
        ) else ""
    ),
    "",
    paste0(
        "(B) Distribution of high-exposure days by how many of them occurred ",
        "in the same municipality-month, by biome. For each biome, all ",
        "high-exposure days (days above 25 µg/m³) recorded across its ",
        "municipalities between Jan 1, 2003 and Dec 31, 2023 were assigned to ",
        "a category according to the number of high-exposure days in the ",
        "municipality-month in which they occurred (1-5, 6-10, 11-20 or >=21 ",
        "days). The y-axis is the percentage of the biome's high-exposure days ",
        "in each category, so the bars sum to 100% within a biome. ",
        "Municipality-months without a high-exposure day contribute no days ",
        "and are therefore not represented (see Supplementary Fig. X for the ",
        "distribution of all municipality-months). Bars are coloured by biome, ",
        "with intensity increasing with the number of high-exposure days."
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
