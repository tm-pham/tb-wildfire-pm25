# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - drought index (SPEI-12 and SPEI-3) over the study period
# ---------------------------------------------------------------------------- #
# Description:
#   Two stand-alone supplementary figures describing the drought-index input
#   used in the SPEI sensitivity analysis, one per accumulation timescale:
#     FigS_drought_index_spei12  (12-month / hydrological drought)
#     FigS_drought_index_spei3   ( 3-month / short-term agricultural drought)
#
#   Each figure is a composite (project house style: white bg, no grid,
#   black axis lines, plain non-bold panel tags, no in-plot titles):
#     (A) National-mean monthly SPEI across the analytic-sample municipalities,
#         Jan 1, 2003 - Dec 31, 2023. Bars below zero (drier than the 1901-2020
#         climatology) are red; bars above zero (wetter) are blue. The dashed
#         line at SPEI = -1 marks the moderate-drought threshold.
#     (B) Municipality choropleth of the percentage of study-period months in
#         (moderate-or-worse) drought, i.e. SPEI < -1.
#
#   SPEI (Standardised Precipitation-Evapotranspiration Index) is a z-scored
#   drought index (CSIC SPEIbase v2.11); negative = drier, positive = wetter.
#
# Inputs:
#   data/processed/SPEI/spei_municip_monthly.rds       (extract_muni_spei step)
#   .../panel_regression_data/brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds
#     (analytic-sample membership only; same source as the other analytic-sample supplementary figures)
# Outputs (FIGURES/manuscript/Supplementary/<base_name>/):
#   <base_name>.{png,pdf}, <base_name>_timeseries.csv,
#   <base_name>_municipality_drought.csv, <base_name>_caption.txt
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
# Analytic-sample membership taken from the headline GFED panel (settled
# primary exposure), matching the analytic-sample supplementary figures.
PM25_SOURCE <- "GFED_fire"
panel_file  <- file.path(
    DATA_PROCESSED, "panel_regression_data",
    "brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds"
)
SPEI_FILE <- file.path(DATA_PROCESSED, "SPEI", "spei_municip_monthly.rds")

YEAR_START <- 2003
YEAR_END   <- 2023

# SPEI <= -1 = moderate drought (standard McKee/Vicente-Serrano classification).
DROUGHT_THRESHOLD <- -1

DROUGHT_COL <- "#B2182B"   # red   - drier than climatology (negative SPEI)
WET_COL     <- "#2166AC"   # blue  - wetter than climatology (positive SPEI)

# Sequential ramp for the drought-frequency choropleth (light -> deep red).
DROUGHT_RAMP <- c("#FFF7EC", "#FEE8C8", "#FDD49E", "#FDBB84",
                  "#FC8D59", "#E34A33", "#B30000", "#7F0000")

# One figure per accumulation timescale.
SPEI_SPECS <- list(
    spei12 = list(
        col       = "spei12",
        label     = "SPEI-12",
        timescale = "12-month",
        desc      = "hydrological (approximately annual) drought"
    ),
    spei03 = list(
        col       = "spei03",
        label     = "SPEI-3",
        timescale = "3-month",
        desc      = "short-term (agricultural) drought"
    )
)

OUT_BASE <- file.path(FIGURES, "manuscript", "Supplementary")

# Brazil display window (shared with the analytic-sample map (FigS_analytic_sample_biome_map)).
MAP_XLIM <- c(-78, -28.85)
MAP_YLIM <- c(-33.75, 5.27)

# ==============================================================================
# 1. ANALYTIC SAMPLE (codes only; the panel file is large - free it immediately)
# ==============================================================================
cat("Reading analytic-sample municipality codes (large panel file)...\n")
analytic_codes <- local({
    pd <- readRDS(panel_file)
    unique(as.numeric(pd$code_municip))
})
invisible(gc())
cat(sprintf("Analytic sample: %s municipalities\n",
            format(length(analytic_codes), big.mark = ",")))

# ==============================================================================
# 2. SPEI DATA (restricted to analytic sample + study years)
# ==============================================================================
spei <- as.data.frame(readRDS(SPEI_FILE))
spei <- spei[spei$year >= YEAR_START & spei$year <= YEAR_END &
                 as.numeric(spei$code_municip) %in% analytic_codes, ]
spei$code_municip <- as.numeric(spei$code_municip)
spei$date_month   <- as.Date(spei$date_month)
cat(sprintf("SPEI rows in sample/years: %s (%s municipalities)\n",
            format(nrow(spei), big.mark = ","),
            format(length(unique(spei$code_municip)), big.mark = ",")))

# ==============================================================================
# 3. GEOMETRY (municipalities + state borders), loaded once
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
    mutate(code_municip = as.numeric(substr(as.character(code_muni), 1, 6)))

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

# ==============================================================================
# 4. SHARED THEMES (project style)
# ==============================================================================
year_breaks      <- seq(YEAR_START, YEAR_END, by = 4)
year_break_dates <- as.Date(paste0(year_breaks, "-01-01"))

theme_ts <- theme_classic(base_size = 13) +
    theme(
        panel.grid  = element_blank(),
        axis.line   = element_line(colour = "black"),
        axis.title  = element_text(size = 13, face = "plain"),
        axis.text   = element_text(size = 11, face = "plain"),
        plot.margin = margin(10, 10, 4, 8)
    )

theme_map <- theme_void(base_size = 12) +
    theme(
        legend.position      = "bottom",
        legend.justification = c(0.5, 0.5),
        legend.title         = element_text(size = 11, face = "plain"),
        legend.text          = element_text(size = 10),
        legend.key.width     = unit(1.6, "cm"),
        plot.background      = element_rect(fill = "white", color = NA),
        plot.margin          = margin(2, 6, 6, 6)
    )

# ==============================================================================
# 5. BUILDER - one composite figure for a given SPEI timescale
# ==============================================================================
build_spei_figure <- function(key, spec) {
    col <- spec$col

    # --- (A) national-mean monthly series ------------------------------------
    ts <- spei %>%
        group_by(date_month) %>%
        summarise(spei = mean(.data[[col]], na.rm = TRUE), .groups = "drop") %>%
        arrange(date_month)

    p_ts <- ggplot(ts, aes(x = date_month, y = spei, fill = spei < 0)) +
        geom_col(width = 28, show.legend = FALSE) +
        geom_hline(yintercept = 0, color = "grey30", linewidth = 0.4) +
        geom_hline(yintercept = DROUGHT_THRESHOLD, linetype = "dashed",
                   color = "grey45", linewidth = 0.4) +
        scale_fill_manual(values = c(`TRUE` = DROUGHT_COL, `FALSE` = WET_COL)) +
        scale_x_date(breaks = year_break_dates, labels = year_breaks,
                     expand = expansion(mult = 0.01)) +
        labs(x = NULL, y = sprintf("National mean %s", spec$label)) +
        theme_ts

    # --- (B) drought-frequency choropleth ------------------------------------
    freq <- spei %>%
        group_by(code_municip) %>%
        summarise(
            n_obs       = sum(!is.na(.data[[col]])),
            n_drought   = sum(.data[[col]] < DROUGHT_THRESHOLD, na.rm = TRUE),
            .groups     = "drop"
        ) %>%
        filter(n_obs > 0) %>%
        mutate(drought_pct = 100 * n_drought / n_obs)

    map_dat <- munis_sf %>% left_join(freq, by = "code_municip")

    # Cap near the 99th percentile so a few extreme municipalities do not wash
    # out the ramp; annotate the top tick with "+" (project convention).
    upper    <- quantile(map_dat$drought_pct, 0.99, na.rm = TRUE)
    upper    <- max(5, ceiling(upper / 5) * 5)
    squished <- any(map_dat$drought_pct > upper, na.rm = TRUE)

    legend_title <- sprintf("Months in drought (%s < %g), %% of %d-%d",
                            spec$label, DROUGHT_THRESHOLD, YEAR_START, YEAR_END)

    p_map <- ggplot(map_dat) +
        geom_sf(aes(fill = drought_pct), color = NA) +
        geom_sf(data = states_sf, fill = NA, color = "grey30",
                linewidth = 0.25) +
        scale_fill_gradientn(
            colours  = DROUGHT_RAMP,
            name     = legend_title,
            na.value = "grey88",
            limits   = c(0, upper),
            oob      = scales::squish,
            labels   = function(x) {
                lbl <- format(round(x), trim = TRUE)
                if (squished && length(lbl) > 0) {
                    lbl[length(lbl)] <- paste0(lbl[length(lbl)], "+")
                }
                lbl
            }
        ) +
        coord_sf(xlim = MAP_XLIM, ylim = MAP_YLIM, expand = FALSE) +
        guides(fill = guide_colorbar(title.position = "top",
                                     title.hjust = 0.5)) +
        theme_map

    # --- compose (A over B; plain non-bold tags, no in-plot titles) ----------
    composite <- (p_ts / p_map) +
        plot_layout(heights = c(0.85, 2.3)) +
        plot_annotation(
            tag_levels = "A",
            theme = theme(
                plot.tag        = element_text(face = "plain", size = 14),
                plot.background = element_rect(fill = "white", color = NA)
            )
        )

    list(composite = composite, ts = ts, freq = freq,
         upper = upper, squished = squished,
         n_map = sum(!is.na(map_dat$drought_pct)))
}

# ==============================================================================
# 6. RENDER + SAVE both figures
# ==============================================================================
for (key in names(SPEI_SPECS)) {
    spec <- SPEI_SPECS[[key]]
    cat(sprintf("\nBuilding %s figure...\n", spec$label))
    res <- build_spei_figure(key, spec)

    base_name  <- sprintf("FigS_drought_index_%s", key)
    output_dir <- file.path(OUT_BASE, base_name)
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

    png_path <- file.path(output_dir, paste0(base_name, ".png"))
    pdf_path <- file.path(output_dir, paste0(base_name, ".pdf"))
    ggsave(png_path, res$composite, width = 8, height = 10.5,
           dpi = FIGURE_DPI, bg = "white")
    ggsave(pdf_path, res$composite, width = 8, height = 10.5,
           device = cairo_pdf, bg = "white")

    write.csv(res$ts,
              file.path(output_dir, paste0(base_name, "_timeseries.csv")),
              row.names = FALSE)
    write.csv(res$freq,
              file.path(output_dir,
                        paste0(base_name, "_municipality_drought.csv")),
              row.names = FALSE)

    cap_squish <- if (res$squished) sprintf(
        paste0(" Municipalities above the colour-scale cap (%g%%) are drawn in ",
               "the top colour and the top legend tick is annotated with \"+\"."),
        res$upper) else ""

    caption <- paste0(
        "Figure S. ", spec$label, " (", spec$timescale,
        ") drought index across the analytic sample of Brazilian ",
        "municipalities, Jan 1, ", YEAR_START, " - Dec 1, ", YEAR_END, ".\n\n",

        "The Standardised Precipitation-Evapotranspiration Index (SPEI; CSIC ",
        "SPEIbase v2.11) is a z-scored, multi-scale drought index defined ",
        "relative to the 1901-2020 climatology: negative values indicate drier ",
        "than normal conditions (", spec$desc, "), positive values wetter. The ",
        spec$timescale, " accumulation integrates the water balance over that ",
        "window.\n\n",

        "(A) Unweighted spatial mean ", spec$label, " across the ",
        format(res$n_map, big.mark = ","), " analytic-sample municipalities, by ",
        "calendar month. Bars below zero (drier than climatology) are red; bars ",
        "above zero (wetter) are blue. The dashed line at ", spec$label,
        " = ", DROUGHT_THRESHOLD, " marks the moderate-drought threshold.\n\n",

        "(B) Municipality-level choropleth of the percentage of study-period ",
        "months in moderate-or-worse drought (", spec$label, " < ",
        DROUGHT_THRESHOLD, ").", cap_squish, " Municipalities outside the ",
        "analytic sample (or with only ocean grid-cell coverage) are shown in ",
        "grey; state borders are overlaid in grey.\n\n",

        "Data sources: SPEI from CSIC SPEIbase v2.11 ",
        "(https://spei.csic.es/spei_database_2_11), aggregated to municipalities ",
        "by coverage-weighted zonal means. Municipality and state boundaries: ",
        "geobr (IBGE, 2020 vintage). The analytic sample is the same as in ",
        "Figure S1.\n"
    )
    writeLines(caption,
               file.path(output_dir, paste0(base_name, "_caption.txt")),
               useBytes = TRUE)

    cat(sprintf("  Saved: %s\n", png_path))
    cat(sprintf("         %s\n", pdf_path))
}

cat("\nDone.\n")
