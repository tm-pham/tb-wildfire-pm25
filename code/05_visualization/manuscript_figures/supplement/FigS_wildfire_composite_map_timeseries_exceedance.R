# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-06-15
# Title: Composite wildfire-PM2.5 figure: q90 state map + time series
#        + exceedance
# ---------------------------------------------------------------------------- #
# Description:
# Wildfire counterpart of FigS_GFED_composite_map_timeseries_exceedance.R.
# Expects the wildfire state / municipality aggregates produced by
# 02_create_wildfire_pm25_datasets.R (data/processed/pm25/pm25_wildfire_*).
# Panel structure is identical:
#   A (top)    — state-level q90 choropleth with per-state monthly
#                time-series insets (metric configurable via TS_METRIC)
#                connected by leader lines.
#   B (bottom) — Municipality-level choropleth maps of average days per year
#                exceeding PM2.5 thresholds 15/25/35 µg/m³.
# ============================================================================ #

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

library(patchwork)

# ==============================================================================
# USER SETTINGS
# ==============================================================================
YEAR_START <- 2003
YEAR_END   <- 2023

# States to show time-series insets for (top panel A)
SELECTED_STATES <- c("AM", "RO", "SP", "MT", "RJ")

# Metric to plot in the per-state time-series insets (top panel A).
# Must be one of names(TS_METRIC_OPTIONS) below: "mean", "median", "q90",
# "q95", "max", "min". The state map (choropleth) remains q90.
TS_METRIC <- "mean"

TS_METRIC_OPTIONS <- list(
    mean   = list(
        col   = "avg_pm25",
        ylab  = expression("Monthly mean " ~ PM[2.5] ~ "(µg/m"^3 * ")"),
        cap   = "monthly mean"
    ),
    median = list(
        col   = "median_pm25",
        ylab  = expression("Monthly median " ~ PM[2.5] ~ "(µg/m"^3 * ")"),
        cap   = "monthly median"
    ),
    q90    = list(
        col   = "q90_pm25",
        ylab  = expression("Monthly q"[90] ~ PM[2.5] ~ "(µg/m"^3 * ")"),
        cap   = "monthly 90th percentile"
    ),
    q95    = list(
        col   = "q95_pm25",
        ylab  = expression("Monthly q"[95] ~ PM[2.5] ~ "(µg/m"^3 * ")"),
        cap   = "monthly 95th percentile"
    ),
    max    = list(
        col   = "max_pm25",
        ylab  = expression("Monthly max " ~ PM[2.5] ~ "(µg/m"^3 * ")"),
        cap   = "monthly maximum"
    ),
    min    = list(
        col   = "min_pm25",
        ylab  = expression("Monthly min " ~ PM[2.5] ~ "(µg/m"^3 * ")"),
        cap   = "monthly minimum"
    )
)
if (!TS_METRIC %in% names(TS_METRIC_OPTIONS)) {
    stop("TS_METRIC must be one of: ",
         paste(names(TS_METRIC_OPTIONS), collapse = ", "))
}
ts_metric_spec <- TS_METRIC_OPTIONS[[TS_METRIC]]

# Output canvas dimensions (inches)
OUT_WIDTH  <- 13
OUT_HEIGHT <- 13

# States whose fill is dark enough that the label should be light. RO, MT and
# AC all sit at / above the colour-scale cap and render in the deep-red top
# colour, so their labels are drawn in light grey for legibility.
DARK_FILL_STATES <- c("RO", "MT", "AC")

# Canvas-coordinate layout for top panel A (canvas is [0,1] x [0,1]). Left
# column (AM/RO/SP) and right column (MT/RJ) are inset just clear of the map so
# a single shared y-axis title fits to the left of each column.
STATE_LAYOUT <- list(
    AM = list(
        panel = c(0.07, 0.70, 0.22, 0.28),
        line  = c(0.3, 0.82, 0.37, 0.72)
    ),
    RO = list(
        panel = c(0.07, 0.38, 0.22, 0.28),
        line  = c(0.3, 0.50, 0.39, 0.6)
    ),
    SP = list(
        panel = c(0.07, 0.02, 0.24, 0.28),
        line  = c(0.3, 0.14, 0.52, 0.42)
    ),
    MT = list(
        panel = c(0.78, 0.70, 0.22, 0.28),
        line  = c(0.78, 0.82, 0.47, 0.6)
    ),
    RJ = list(
        panel = c(0.78, 0.38, 0.22, 0.28),
        line  = c(0.78, 0.52, 0.58, 0.43)
    )
)

# Shared y-axis title positions (canvas coords). The per-inset y-title is
# suppressed in build_ts_plot; one rotated label is drawn per column, centered
# over that column, matching the poster layout.
SHARED_YLAB_LEFT  <- c(x = 0.03,  y = 0.50)  # over left column (AM/RO/SP)
SHARED_YLAB_RIGHT <- c(x = 0.755, y = 0.66)  # over right column (MT/RJ)

# Map placement on top-panel canvas
MAP_POS <- c(x = 0.28, y = 0.02, width = 0.44, height = 0.96)

# Relative heights of the two stacked panels (A on top, B on bottom)
REL_HEIGHTS <- c(1.4, 1)

# ==============================================================================
# 1. Load data (wildfire aggregates)
# ==============================================================================
WILDFIRE_DIR <- file.path(DATA_PROCESSED, "pm25")

pm25_yearly  <- readRDS(file.path(WILDFIRE_DIR, "pm25_wildfire_state_yearly.rds"))
pm25_monthly <- readRDS(file.path(WILDFIRE_DIR, "pm25_wildfire_state_monthly.rds"))
pm25_municip <- readRDS(file.path(WILDFIRE_DIR, "pm25_wildfire_municip_monthly.rds"))

# ==============================================================================
# 2. Data prep — state yearly (for map) and state monthly (for time series)
# ==============================================================================
if (!is.null(YEAR_START)) {
    pm25_yearly  <- pm25_yearly  %>% filter(year >= YEAR_START)
    pm25_municip <- pm25_municip %>% filter(year >= YEAR_START)
}
if (!is.null(YEAR_END)) {
    pm25_yearly  <- pm25_yearly  %>% filter(year <= YEAR_END)
    pm25_municip <- pm25_municip %>% filter(year <= YEAR_END)
}
year_range <- paste(range(pm25_yearly$year), collapse = "–")

pm25_monthly <- pm25_monthly %>%
    mutate(
        date_month = as.Date(date_month),
        year       = as.integer(format(date_month, "%Y"))
    )
if (!is.null(YEAR_START)) {
    pm25_monthly <- pm25_monthly %>% filter(year >= YEAR_START)
}
if (!is.null(YEAR_END)) {
    pm25_monthly <- pm25_monthly %>% filter(year <= YEAR_END)
}

# Per-state q90 PM2.5 averaged across years (for the choropleth)
pm25_avg <- pm25_yearly %>%
    group_by(abbrev_state) %>%
    summarise(
        q90_pm25 = mean(q90_pm25, na.rm = TRUE),
        .groups  = "drop"
    )

pm25_selected <- pm25_monthly %>%
    filter(abbrev_state %in% SELECTED_STATES) %>%
    mutate(abbrev_state = factor(abbrev_state, levels = SELECTED_STATES))

# ==============================================================================
# 3. Data prep — municipality exceedance (for panel B)
# ==============================================================================
municip_year <- pm25_municip %>%
    group_by(abbrev_state, code_municip7, year) %>%
    summarise(
        days_above_15 = sum(days_above_15, na.rm = TRUE),
        days_above_25 = sum(days_above_25, na.rm = TRUE),
        days_above_35 = sum(days_above_35, na.rm = TRUE),
        .groups = "drop"
    )

municip_avg <- municip_year %>%
    group_by(code_municip7) %>%
    summarise(
        days_above_15 = mean(days_above_15, na.rm = TRUE),
        days_above_25 = mean(days_above_25, na.rm = TRUE),
        days_above_35 = mean(days_above_35, na.rm = TRUE),
        .groups = "drop"
    )

# ==============================================================================
# 4. Load spatial data
# ==============================================================================
cat("Loading state shapes (RDS cache / geobr / GitHub fallback)...\n")
states_sf <- cached_geobr_layer(
    name = "state_2020",
    geobr_call = function(cache) {
        geobr::read_state(year = 2020, showProgress = FALSE, cache = cache)
    },
    urls_fallback = paste0(
        GEOBR_RELEASE_BASE, "/",
        GEOBR_STATE_CODES, "state_2020.gpkg")
)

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

# ==============================================================================
# 5. Panel A — choropleth (q90 PM2.5, wildfire)
# ==============================================================================
map_data <- states_sf %>% left_join(pm25_avg, by = "abbrev_state")

label_data <- map_data %>%
    sf::st_centroid() %>%
    mutate(
        lon = sf::st_coordinates(.)[, 1],
        lat = sf::st_coordinates(.)[, 2]
    ) %>%
    sf::st_drop_geometry()

dark_idx <- label_data$abbrev_state %in% DARK_FILL_STATES
label_data$label_color <- ifelse(dark_idx, "grey90", "grey20")

# Colour-blindness-friendly beige -> gold -> red sequential ramp (shared with
# Fig2v2 panel A). Monotonically darkening, warm-only (no green), so luminance
# carries the signal for deuteranopia / protanopia viewers.
pm25_palette_cb <- c(
    "#F6E8C3",   # beige
    "#EFC97A",   # gold
    "#E39A36",   # amber-gold
    "#D2691E",   # orange
    "#B22222",   # red
    "#7F0000"    # deep red
)

# A handful of Amazonian / Cerrado states (RO, MT, AC) sit far above the rest
# and, left uncapped, compress every other state into the lightest colours.
# Cap the colour scale near the 90th percentile of state q90 values (rounded up
# to a clean 5 µg/m³ tick); values above are squished into the top colour and
# the top legend tick is annotated with "+". This spreads the ramp across the
# bulk of states. Panel B uses the same cap-and-squish treatment.
map_upper    <- quantile(pm25_avg$q90_pm25, 0.90, na.rm = TRUE)
map_upper    <- ceiling(map_upper / 5) * 5
map_squished <- any(pm25_avg$q90_pm25 > map_upper, na.rm = TRUE)

# Map a state's mean q90 value to its exact colour on the choropleth, so the
# time-series insets (Section 6) can be drawn in their own state's map colour
# (squished states share the top colour, matching the map).
map_color_for_value <- scales::gradient_n_pal(pm25_palette_cb)
state_map_color <- function(v) {
    map_color_for_value(scales::rescale(pmin(v, map_upper),
                                        from = c(0, map_upper)))
}

plot_map <- ggplot(map_data) +
    geom_sf(
        aes(fill = q90_pm25), color = "white", linewidth = 0.3
    ) +
    geom_text(
        data = label_data,
        aes(x = lon, y = lat, label = abbrev_state, color = label_color),
        size = 3.5, fontface = "bold"
    ) +
    scale_color_identity() +
    scale_fill_gradientn(
        colours  = pm25_palette_cb,
        name     = "Mean annual q90 of daily PM2.5 (µg/m³)",
        na.value = "grey90",
        limits   = c(0, map_upper),
        oob      = scales::squish,
        labels   = function(x) {
            lbl <- format(round(x), trim = TRUE)
            if (map_squished && length(lbl) > 0) {
                lbl[length(lbl)] <- paste0(lbl[length(lbl)], "+")
            }
            lbl
        }
    ) +
    guides(fill = guide_colorbar(
        title.position = "top",
        title.hjust    = 0.5
    )) +
    theme_void(base_size = 12) +
    theme(
        legend.position    = "bottom",
        legend.justification = c(0.5, 0.5),
        legend.box.margin  = margin(l = 40),
        legend.key.width   = unit(1.5, "cm"),
        plot.background    = element_rect(fill = NA, color = NA),
        plot.margin        = margin(5, 5, 5, 5)
    )

# ==============================================================================
# 6. Panel A — per-state time series insets
# ==============================================================================
year_breaks <- seq(
    from = min(year(pm25_selected$date_month)),
    to   = max(year(pm25_selected$date_month)),
    by   = 4
)

build_ts_plot <- function(st) {
    st_name <- state_table$name_state[state_table$abbrev_state == st]
    # Line colour = the state's own colour on the panel-A choropleth, so the
    # insets read against the map by construction.
    st_col  <- state_map_color(
        pm25_avg$q90_pm25[pm25_avg$abbrev_state == st]
    )
    df_st   <- pm25_selected %>% filter(abbrev_state == st)

    # The y-axis title is suppressed on every inset and drawn once per column
    # as a shared rotated label (Section 7), matching the poster layout.
    ggplot(df_st, aes(x = date_month, y = .data[[ts_metric_spec$col]])) +
        geom_line(linewidth = 0.7, color = st_col) +
        scale_x_date(
            breaks = as.Date(paste0(year_breaks, "-01-01")),
            labels = year_breaks,
            expand = expansion(mult = 0.02)
        ) +
        scale_y_continuous(
            expand = expansion(mult = c(0, 0.05)),
            limits = c(0, NA)
        ) +
        labs(
            title = st_name,
            x     = NULL,
            y     = NULL
        ) +
        theme_classic(base_size = 9) +
        theme(
            plot.title       = element_text(hjust = 0.5, size = 11),
            axis.title.y     = element_blank(),
            axis.text        = element_text(size = 10),
            panel.background = element_rect(fill = NA, color = NA),
            plot.background  = element_rect(fill = NA, color = NA),
            panel.grid       = element_blank(),
            plot.margin      = margin(2, 4, 2, 2)
        )
}

plot_ts <- lapply(SELECTED_STATES, build_ts_plot)
names(plot_ts) <- SELECTED_STATES

# ==============================================================================
# 7. Panel A — composite via cowplot
# ==============================================================================
panel_A <- cowplot::ggdraw() +
    cowplot::draw_plot(
        plot_map,
        x     = MAP_POS["x"],     y      = MAP_POS["y"],
        width = MAP_POS["width"], height = MAP_POS["height"]
    )

for (st in SELECTED_STATES) {
    lay <- STATE_LAYOUT[[st]]
    if (is.null(lay)) next

    panel_A <- panel_A +
        cowplot::draw_plot(
            plot_ts[[st]],
            x     = lay$panel[1], y      = lay$panel[2],
            width = lay$panel[3], height = lay$panel[4]
        ) +
        cowplot::draw_line(
            x         = lay$line[c(1, 3)],
            y         = lay$line[c(2, 4)],
            color     = "grey30",
            linewidth = 0.4
        )
}

# Shared y-axis title per column (per-inset y-title suppressed in build_ts_plot)
panel_A <- panel_A +
    cowplot::draw_label(
        ts_metric_spec$ylab,
        x = SHARED_YLAB_LEFT["x"],  y = SHARED_YLAB_LEFT["y"],
        angle = 90, size = 13, hjust = 0.5, vjust = 0.5
    ) +
    cowplot::draw_label(
        ts_metric_spec$ylab,
        x = SHARED_YLAB_RIGHT["x"], y = SHARED_YLAB_RIGHT["y"],
        angle = 90, size = 13, hjust = 0.5, vjust = 0.5
    )

# ==============================================================================
# 8. Panel B — municipality exceedance maps (3 thresholds)
# ==============================================================================
map_data_muni <- munis_sf %>% left_join(municip_avg, by = "code_municip7")

threshold_info <- list(
    list(
        col   = "days_above_15",
        label = expression(PM["2.5"] > 15 ~ "µg/m"^3)
    ),
    list(
        col   = "days_above_25",
        label = expression(PM["2.5"] > 25 ~ "µg/m"^3)
    ),
    list(
        col   = "days_above_35",
        label = expression(PM["2.5"] > 35 ~ "µg/m"^3)
    )
)

# Upper limit = 99th percentile, rounded up to a clean tick (nearest 10).
# Values above this are squished into the top color and the legend's top
# tick is annotated with "+" to communicate the cap.
build_exceed_map <- function(info) {
    col_values  <- map_data_muni[[info$col]]
    upper       <- quantile(col_values, 0.99, na.rm = TRUE)
    upper       <- ceiling(upper / 10) * 10
    is_squished <- any(col_values > upper, na.rm = TRUE)

    ggplot(map_data_muni) +
        geom_sf(aes(fill = .data[[info$col]]), color = NA) +
        geom_sf(
            data = states_sf, fill = NA,
            color = "grey30", linewidth = 0.3
        ) +
        scale_fill_gradientn(
            colours  = pm25_palette_cb,
            name     = "Avg. days per year",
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
        guides(fill = guide_colorbar(
            title.position = "top",
            title.hjust    = 0.5
        )) +
        labs(title = info$label) +
        theme_void(base_size = 11) +
        theme(
            plot.title       = element_text(
                face = "bold", hjust = 0.5, size = 12
            ),
            legend.position  = "bottom",
            legend.key.width = unit(1.2, "cm"),
            plot.background  = element_rect(fill = NA, color = NA)
        )
}

map_list_muni <- lapply(threshold_info, build_exceed_map)

panel_B <- wrap_plots(map_list_muni, nrow = 1) +
    plot_annotation(
        theme = theme(
            plot.title = element_text(
                face = "bold", hjust = 0.5, size = 13
            )
        )
    )

# ==============================================================================
# 9. Stack A + B into final composite
# ==============================================================================
composite <- cowplot::plot_grid(
    panel_A, panel_B,
    ncol        = 1,
    rel_heights = REL_HEIGHTS,
    labels        = c("A", "B"),
    label_size    = 16,
    label_fontface = "plain",
    label_x       = 0.01,
    label_y       = 0.99
)

# ==============================================================================
# 10. Save
# ==============================================================================
file_suffix <- paste0(
    min(pm25_yearly$year), "_", max(pm25_yearly$year), "_ts-", TS_METRIC
)
base_name <- paste0(
    "FigS_Brazil_wildfire_composite_map_timeseries_exceedance_", file_suffix
)

output_dir <- file.path(FIGURES, "manuscript", "Supplementary", base_name)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(
    plot     = composite,
    filename = file.path(output_dir, paste0(base_name, ".png")),
    width    = OUT_WIDTH,
    height   = OUT_HEIGHT,
    dpi      = FIGURE_DPI,
    bg       = "white"
)

cat("\n✓ Composite wildfire PM2.5 figure saved to:", output_dir, "\n")

# ==============================================================================
# Figure caption (saved alongside as .txt)
# ==============================================================================
selected_names <- state_table$name_state[
    match(SELECTED_STATES, state_table$abbrev_state)
]
selected_names_str <- paste(selected_names, collapse = ", ")

caption_lines <- c(
    paste0(
        "Figure SX. Wildfire-sourced PM2.5 concentrations and",
        " municipality-level exceedance days in Brazil, ", year_range, "."
    ),
    "",
    paste0(
        "(A) Choropleth of the mean of annual 90th-percentile daily",
        " wildfire-sourced PM2.5 per state (µg/m³). For each state-year, the",
        " 90th percentile is computed over all daily municipality-level",
        " PM2.5 observations within that state; the map shows the mean",
        " of these annual q90 values across the study period. Time-series",
        " insets show the ", ts_metric_spec$cap, " of wildfire PM2.5 for",
        " selected states (", selected_names_str, "), where each monthly",
        " value is the ", ts_metric_spec$cap, " over all municipality × day",
        " observations within that state-month. State labels in darker-",
        "filled states are rendered in light grey for legibility."
    ),
    "",
    paste0(
        "(B) Municipality-level choropleth of the average number of days",
        " per year with wildfire-sourced PM2.5 exceeding 15, 25, and",
        " 35 µg/m³. Monthly exceedance counts per municipality were",
        " summed to annual totals and then averaged across years. Each",
        " panel uses an independently scaled colorbar; the upper limit",
        " is set to the 99th percentile of municipality values (rounded",
        " up to the nearest 10). Municipalities above this cap are",
        " rendered in the top color of the ramp, and the top legend tick",
        " is annotated with \"+\" to indicate this. State borders are",
        " overlaid in grey."
    ),
    "",
    paste0(
        "Data sources: wildfire-related PM2.5 (daily municipality-level",
        " estimates). State and municipality boundaries: geobr",
        " (IBGE, 2020 vintage)."
    )
)

writeLines(
    caption_lines,
    con = file.path(output_dir, paste0(base_name, "_caption.txt"))
)
cat("✓ Caption written to:",
    file.path(output_dir, paste0(base_name, "_caption.txt")), "\n")
