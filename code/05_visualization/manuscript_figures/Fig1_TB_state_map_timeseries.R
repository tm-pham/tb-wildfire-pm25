# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-04-22
# Title: Composite TB incidence map + selected state time series
# ---------------------------------------------------------------------------- #
# Description:
# Composite figure that combines the state-level TB incidence choropleth
# (from 06_TB_incidence_state_map.R) with monthly time series for selected
# states (from 07_TB_incidence_state_timeseries.R) on a single canvas via
# cowplot::ggdraw.
#
# Panel positions and leader-line endpoints are specified per state in
# STATE_LAYOUT below in canvas units [0,1] (x, y measured from the
# bottom-left corner). Tune these once to match the desired composition.
# ============================================================================ #

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

# ==============================================================================
# USER SETTINGS
# ==============================================================================
# Outcome period: fitted TB months are Jan 2005 - Dec 2023 (exposure/covariate
# data from Jan 2003 serve as the 24-month lag history), matching Table 1.
YEAR_START <- 2005
YEAR_END <- 2023

SELECTED_STATES <- c("AM", "AC", "SP", "RR", "RJ")

# Output canvas dimensions (inches)
OUT_WIDTH  <- 12
OUT_HEIGHT <- 7

# Canvas-coordinate layout per state (canvas is [0,1] x [0,1]):
#   panel = c(x, y, width, height)  — where the time-series inset is placed
#   line  = c(x_start, y_start, x_end, y_end)  — leader line from panel to map
# Tune visually after the first render; the output width/height below are
# what these coordinates assume.
# Line map-side endpoints (x_end, y_end) land INSIDE each state's polygon but
# offset to a side its centroid label does not occupy (AC/SP below the label,
# AM/RR/RJ above), so the line points into the state without striking the
# letters. Computed from the lon/lat -> canvas affine + polygon geometry.
# Panel-side endpoints (x_start, y_start) sit at the panel edge.
STATE_LAYOUT <- list(
    AM = list(
        panel = c(0.04, 0.72, 0.22, 0.24),
        line  = c(0.26, 0.80, 0.385, 0.746)
    ),
    AC = list(
        panel = c(0.04, 0.42, 0.22, 0.24),
        line  = c(0.26, 0.52, 0.335, 0.636)
    ),
    SP = list(
        panel = c(0.04, 0.105, 0.22, 0.24),
        line  = c(0.26, 0.225, 0.521, 0.444)
    ),
    RR = list(
        panel = c(0.78, 0.72, 0.22, 0.24),
        line  = c(0.78, 0.84, 0.418, 0.842)
    ),
    RJ = list(
        panel = c(0.78, 0.42, 0.22, 0.24),
        line  = c(0.78, 0.52, 0.581, 0.455)
    )
)

# Shared y-axis title positions (canvas coords). The per-state time-series
# y-axis title is suppressed inside build_ts_plot; one rotated label is drawn
# per column.
SHARED_YLAB <- "Cases (per 100k)"
SHARED_YLAB_LEFT  <- c(x = 0.015, y = 0.495)  # centered over left column (AM/AC/SP)
SHARED_YLAB_RIGHT <- c(x = 0.755, y = 0.690)  # centered over right column (RR/RJ)

# Map placement on the canvas
MAP_POS <- c(x = 0.28, y = 0.04, width = 0.44, height = 0.92)



# ==============================================================================
# 1. Load data
# ==============================================================================
tb_state_raw <- readRDS(file.path(
    DATA_PROCESSED, "TB_data",
    "Brazil_TB_diagnoses_state_monthly_2001_2024.rds"
))

pop_state <- readRDS(file.path(
    DATA_PROCESSED, "population_data",
    POPULATION_STATE_DATA
))

# ==============================================================================
# 2. Prepare TB incidence data
# ==============================================================================
tb_data <- tb_state_raw %>%
    mutate(year = as.integer(format(date_month, "%Y")))

if (!is.null(YEAR_START)) tb_data <- tb_data %>% filter(year >= YEAR_START)
if (!is.null(YEAR_END))   tb_data <- tb_data %>% filter(year <= YEAR_END)
year_range <- paste(range(tb_data$year), collapse = "–")

# Annual incidence per state (for the choropleth)
tb_annual <- tb_data %>%
    group_by(code_state, year) %>%
    summarise(total_cases = sum(total_cases, na.rm = TRUE), .groups = "drop") %>%
    left_join(
        pop_state %>% select(code_state, year, population),
        by = c("code_state", "year")
    ) %>%
    mutate(incidence_100k = (total_cases / population) * 1e5)

tb_avg <- tb_annual %>%
    group_by(code_state) %>%
    summarise(
        avg_incidence_100k = mean(incidence_100k, na.rm = TRUE),
        .groups = "drop"
    )

# Monthly incidence per state (for the time series)
tb_monthly <- tb_data %>%
    left_join(
        pop_state %>% select(code_state, year, population),
        by = c("code_state", "year")
    ) %>%
    mutate(incidence_100k = (total_cases / population) * 1e5) %>%
    left_join(state_table, by = "code_state") %>%
    filter(abbrev_state %in% SELECTED_STATES) %>%
    mutate(abbrev_state = factor(abbrev_state, levels = SELECTED_STATES))

# ==============================================================================
# 3. Build choropleth map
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

map_data <- states_sf %>% left_join(tb_avg, by = "code_state")

DARK_FILL_STATES <- c("AM")

# Per-state label nudges (map degrees; lon = east+, lat = north+) to pull
# overlapping centroid labels into clear space. DF is a tiny federal-district
# enclave inside GO, so its centroid label collides with GO's; nudge it clear
# and draw a short leader back to the district. RJ is small and dark-filled,
# so its label sits just offshore on the white background (in black, no
# leader) instead.
LABEL_NUDGE <- list(
    DF = c(lon = 0.8, lat = 1.4),
    RJ = c(lon = 1.6, lat = -1.1)
)
OFFSHORE_LABEL_STATES <- c("RJ")

label_data <- map_data %>%
    sf::st_centroid() %>%
    mutate(
        lon = sf::st_coordinates(.)[, 1],
        lat = sf::st_coordinates(.)[, 2]
    ) %>%
    sf::st_drop_geometry()

# Keep the centroid (lon0/lat0) for leader lines, then move the label lon/lat
# for the states in LABEL_NUDGE into clear space (DF out of GO).
label_data$lon0 <- label_data$lon
label_data$lat0 <- label_data$lat
for (st in names(LABEL_NUDGE)) {
    i <- which(label_data$abbrev_state == st)
    if (length(i) == 1) {
        label_data$lon[i] <- label_data$lon[i] + LABEL_NUDGE[[st]]["lon"]
        label_data$lat[i] <- label_data$lat[i] + LABEL_NUDGE[[st]]["lat"]
    }
}
leader_states <- setdiff(names(LABEL_NUDGE), OFFSHORE_LABEL_STATES)
nudge_seg <- label_data[label_data$abbrev_state %in% leader_states, ]

dark_idx <- label_data$abbrev_state %in% DARK_FILL_STATES
label_data$label_color <- ifelse(dark_idx, "grey90", "grey20")
offshore_idx <- label_data$abbrev_state %in% OFFSHORE_LABEL_STATES
label_data$label_color[offshore_idx] <- "black"

plot_map <- ggplot(map_data) +
    geom_sf(
        aes(fill = avg_incidence_100k), color = "white", linewidth = 0.5
    ) +
    geom_segment(
        data = nudge_seg,
        aes(x = lon0, y = lat0, xend = lon, yend = lat),
        color = "grey40", linewidth = 0.3, inherit.aes = FALSE
    ) +
    geom_text(
        data = label_data,
        aes(x = lon, y = lat, label = abbrev_state, color = label_color),
        size = 5.5, fontface = "bold"
    ) +
    scale_color_identity() +
    scale_fill_gradientn(
        colours = c(
            "#FFFFFF", "#FDE0DD", "#FCC5C0", "#FA9FB5",
            "#F768A1", "#DD3497", "#AE017E", "#7A0177", "#49006A"
        ),
        name = "Mean annual TB notification rate (per 100 000)",
        na.value = "grey90",
        limits = c(0, NA)
    ) +
    guides(fill = guide_colorbar(
        title.position = "top",
        title.hjust    = 0.5
    )) +
    labs(
        # title   = paste0("Average TB notification rate per state (", year_range, ")"),
        # caption = "Source: SINAN"
    ) +
    theme_void(base_size = 22) +
    theme(
        plot.title       = element_text(face = "bold", hjust = 0.5, size = 26),
        legend.position  = "bottom",
        legend.key.width = unit(2.5, "cm"),
        legend.title     = element_text(size = 16),
        legend.text      = element_text(size = 18),
        plot.background  = element_rect(fill = NA, color = NA),
        plot.margin      = margin(5, 5, 5, 5)
    )

# ==============================================================================
# 4. Build per-state time series plots
# ==============================================================================
year_breaks <- seq(
    from = min(year(tb_monthly$date_month)),
    to   = max(year(tb_monthly$date_month)),
    by   = 6
)

state_colors <- c(
    "RR" = "#F768A1",
    "AM" = "#7A0177",
    "RO" = "#F768A1",
    "RJ" = "#49006A",
    "SP" = "#F768A1",
    "AC" = "#DD3497"
)

build_ts_plot <- function(st) {
    st_name <- state_table$name_state[state_table$abbrev_state == st]
    st_col  <- state_colors[st]
    df_st   <- tb_monthly %>% filter(abbrev_state == st)

    ggplot(df_st, aes(x = date_month, y = incidence_100k)) +
        geom_line(linewidth = 1.2, color = st_col) +
        scale_x_date(
            breaks = as.Date(paste0(year_breaks, "-01-01")),
            labels = year_breaks,
            expand = expansion(mult = 0.02)
        ) +
        scale_y_continuous(
            expand = expansion(mult = c(0, 0.05)),
            limits = c(0, NA)
        ) +
        labs(title = st_name, x = NULL, y = NULL) +
        theme_classic(base_size = 18) +
        theme(
            plot.title       = element_text(hjust = 0.5, size = 16),
            axis.text        = element_text(size = 16),
            axis.title       = element_text(size = 16),
            axis.title.y     = element_blank(),
            panel.background = element_rect(fill = NA, color = NA),
            plot.background  = element_rect(fill = NA, color = NA),
            panel.grid       = element_blank(),
            plot.margin      = margin(2, 4, 2, 2)
        )
}

plot_ts <- lapply(SELECTED_STATES, build_ts_plot)
names(plot_ts) <- SELECTED_STATES

# ==============================================================================
# 5. Composite canvas via cowplot
# ==============================================================================
composite <- cowplot::ggdraw() +
    cowplot::draw_plot(
        plot_map,
        x = MAP_POS["x"], y = MAP_POS["y"],
        width = MAP_POS["width"], height = MAP_POS["height"]
    )

for (st in SELECTED_STATES) {
    lay <- STATE_LAYOUT[[st]]
    if (is.null(lay)) next

    composite <- composite +
        cowplot::draw_plot(
            plot_ts[[st]],
            x = lay$panel[1], y = lay$panel[2],
            width = lay$panel[3], height = lay$panel[4]
        ) +
        cowplot::draw_line(
            x = lay$line[c(1, 3)],
            y = lay$line[c(2, 4)],
            color = "grey30", linewidth = 0.8
        )
}

# One rotated y-axis title per column (per-panel y-title suppressed above)
composite <- composite +
    cowplot::draw_label(
        SHARED_YLAB,
        x = SHARED_YLAB_LEFT["x"], y = SHARED_YLAB_LEFT["y"],
        angle = 90, size = 16, hjust = 0.5, vjust = 0.5
    ) +
    cowplot::draw_label(
        SHARED_YLAB,
        x = SHARED_YLAB_RIGHT["x"], y = SHARED_YLAB_RIGHT["y"],
        angle = 90, size = 16, hjust = 0.5, vjust = 0.5
    )

# ==============================================================================
# 6. Save
# ==============================================================================
output_dir <- file.path(FIGURES, "manuscript", "Figure1")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

file_suffix <- paste0(min(tb_data$year), "_", max(tb_data$year))
base_name <- paste0(
    "Fig1_Brazil_TB_incidence_state_map_timeseries_", file_suffix
)

ggsave(
  plot     = composite,
  filename = file.path(output_dir, paste0(base_name, ".png")),
  width    = OUT_WIDTH,
  height   = OUT_HEIGHT,
  dpi      = FIGURE_DPI,
  bg       = "white"
)

# Underlying numbers (Source Data): map = mean annual rate per state;
# insets = monthly rate for the selected states.
write.csv(
  tb_avg %>%
    left_join(state_table, by = "code_state") %>%
    transmute(code_state, abbrev_state, name_state,
              mean_annual_tb_rate_per_100k = round(avg_incidence_100k, 3)) %>%
    arrange(code_state),
  file.path(output_dir, paste0(base_name, "_map_data.csv")),
  row.names = FALSE
)
write.csv(
  tb_monthly %>%
    transmute(abbrev_state = as.character(abbrev_state), name_state,
              month = format(date_month, "%Y-%m"), tb_cases = total_cases,
              population, tb_rate_per_100k = round(incidence_100k, 4)) %>%
    arrange(abbrev_state, month),
  file.path(output_dir, paste0(base_name, "_insets_data.csv")),
  row.names = FALSE
)

# ggsave(
#     plot     = composite,
#     filename = file.path(output_dir, paste0(base_name, ".pdf")),
#     width    = OUT_WIDTH,
#     height   = OUT_HEIGHT,
#     dpi      = FIGURE_DPI,
#     device   = cairo_pdf,
#     bg       = "white"
# )


cat("\n✓ Composite map + time series saved to:", output_dir, "\n")

# ==============================================================================
# Figure caption (saved alongside as .txt)
# ==============================================================================
selected_names <- state_table$name_state[
    match(SELECTED_STATES, state_table$abbrev_state)
]
selected_names_str <- paste(selected_names, collapse = ", ")

caption_lines <- c(
    paste0(
        "Figure 1. Tuberculosis (TB) notification rates across Brazilian",
        " states, Jan 1, ", min(tb_data$year), " – Dec 1, ",
        max(tb_data$year), "."
    ),
    "",
    paste0(
        "Choropleth of the average annual TB notification rate per state",
        " (per 100,000 population), computed as the mean across years of",
        " the annual state-level rate (annual total notifications divided",
        " by annual state population, multiplied by 100,000). Time-series",
        " insets show the monthly TB notification rate for selected states",
        " (", selected_names_str, "), computed as monthly cases divided by",
        " annual population interpolated to the month. State labels in",
        " darker-filled states are rendered in light grey for legibility;",
        " the Rio de Janeiro label is placed just offshore.",
        " Leader lines connect each time-series panel to its corresponding",
        " state on the map."
    ),
    "",
    paste0(
        "Data sources: TB notifications from SINAN (Sistema de Informação",
        " de Agravos de Notificação); state population estimates from IBGE;",
        " state boundaries from geobr (2020 vintage)."
    )
)

writeLines(
    caption_lines,
    con = file.path(output_dir, paste0(base_name, "_caption.txt"))
)
cat("✓ Caption written to:",
    file.path(output_dir, paste0(base_name, "_caption.txt")), "\n")
