# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-05-19
# Title: Supplementary Figure S3 - Mean temperature & precipitation over the
#        study period (Brazil overall, by state, by IBGE biome)
# ---------------------------------------------------------------------------- #
# Description:
# Monthly mean 2-m air temperature (°C) and precipitation as the monthly mean of the daily maximum hourly precipitation (mm/h; the model variable avg_precip) across
# the analytic sample of Brazilian municipalities, 2003-2023. Three views:
#   (A) Brazil overall: spatial mean across all sampled municipalities.
#   (B) By state: small-multiple time series, one panel per state.
#   (C) By IBGE biome: small-multiple time series, one panel per biome.
# A 12-month centred rolling mean is overlaid on the raw monthly series in the
# Brazil-overall panels to highlight the long-run trend.
# ============================================================================ #

source(here::here("00_config/init.R"))

suppressPackageStartupMessages({
    library(patchwork)
    library(zoo)
})

# ==============================================================================
# 0. CONFIG
# ==============================================================================
PM25_SOURCE <- "GFED_fire"

panel_file <- file.path(
    DATA_PROCESSED, "panel_regression_data",
    "brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds"
)

YEAR_START <- 2003
YEAR_END   <- 2023

TEMP_COLOR   <- "#D32934"
PRECIP_COLOR <- "#3B6CB8"
TREND_COLOR  <- "grey15"

# ==============================================================================
# 1. LOAD PANEL + BIOME LOOKUP
# ==============================================================================
panel_df <- readRDS(panel_file) %>%
    filter(year >= YEAR_START, year <= YEAR_END) %>%
    select(code_municip, abbrev_state, date_month, year, month,
           avg_temp, avg_precip)

biome_lookup <- readRDS(file.path(
    DATA_PROCESSED, "biomes", "municipality_biome_lookup.rds"
)) %>%
    mutate(
        code_municip = as.numeric(code_municip),
        biome        = factor(biome, levels = BIOME_LEVELS)
    )

panel_df <- panel_df %>%
    mutate(code_municip = as.numeric(code_municip)) %>%
    left_join(biome_lookup, by = "code_municip")

n_munis <- length(unique(panel_df$code_municip))
cat(sprintf("Analytic sample: %d municipalities, %d-%d\n",
            n_munis, YEAR_START, YEAR_END))

# ==============================================================================
# 2. AGGREGATIONS (spatial means within each scope, per month)
# ==============================================================================
monthly_mean <- function(df, ...) {
    grp <- enquos(...)
    df %>%
        group_by(date_month, !!!grp) %>%
        summarise(
            avg_temp   = mean(avg_temp,   na.rm = TRUE),
            avg_precip = mean(avg_precip, na.rm = TRUE),
            .groups    = "drop"
        )
}

brazil_ts <- monthly_mean(panel_df) %>%
    arrange(date_month) %>%
    mutate(
        temp_roll12   = zoo::rollmean(avg_temp,   k = 12, fill = NA,
                                      align = "center"),
        precip_roll12 = zoo::rollmean(avg_precip, k = 12, fill = NA,
                                      align = "center")
    )

state_ts  <- monthly_mean(panel_df, abbrev_state) %>%
    filter(!is.na(abbrev_state)) %>%
    left_join(state_table %>% select(abbrev_state, name_state),
              by = "abbrev_state") %>%
    mutate(name_state = factor(name_state,
                               levels = sort(unique(name_state))))

biome_ts  <- monthly_mean(panel_df, biome) %>%
    filter(!is.na(biome))

# ==============================================================================
# 3. PLOT HELPERS
# ==============================================================================
year_breaks <- seq(YEAR_START, YEAR_END, by = 4)
year_break_dates <- as.Date(paste0(year_breaks, "-01-01"))

theme_climate <- function() {
    theme_classic(base_size = 13) +
        theme(
            panel.grid       = element_blank(),
            axis.line        = element_line(colour = "black"),
            axis.title       = element_text(size = 13),
            axis.text        = element_text(size = 11),
            strip.background = element_blank(),
            strip.text       = element_text(face = "bold", size = 12),
            plot.tag         = element_text(face = "bold", size = 16),
            plot.tag.position = c(0, 1),
            plot.margin      = margin(14, 6, 4, 6)
        )
}

# ---- Brazil overall: temp panel ---------------------------------------------
p_brazil_temp <- ggplot(brazil_ts, aes(x = date_month)) +
    geom_line(aes(y = avg_temp),     color = TEMP_COLOR,  linewidth = 0.4,
              alpha = 0.7) +
    geom_line(aes(y = temp_roll12),  color = TREND_COLOR, linewidth = 0.9) +
    scale_x_date(breaks = year_break_dates, labels = year_breaks,
                 expand = expansion(mult = 0.01)) +
    labs(tag = "A", x = NULL, y = "Mean temperature (°C)") +
    theme_climate()

# ---- Brazil overall: precip panel -------------------------------------------
p_brazil_precip <- ggplot(brazil_ts, aes(x = date_month)) +
    geom_line(aes(y = avg_precip),    color = PRECIP_COLOR, linewidth = 0.4,
              alpha = 0.7) +
    geom_line(aes(y = precip_roll12), color = TREND_COLOR,  linewidth = 0.9) +
    scale_x_date(breaks = year_break_dates, labels = year_breaks,
                 expand = expansion(mult = 0.01)) +
    labs(x = NULL, y = "Max. hourly precipitation (mm/h)") +
    theme_climate()

# ---- By state: temp ---------------------------------------------------------
p_state_temp <- ggplot(state_ts, aes(x = date_month, y = avg_temp)) +
    geom_line(color = TEMP_COLOR, linewidth = 0.35) +
    facet_wrap(~ name_state, ncol = 7) +
    scale_x_date(breaks = year_break_dates[c(1, 3, 5)],
                 labels = year_breaks[c(1, 3, 5)],
                 expand = expansion(mult = 0.02)) +
    labs(tag = "B", x = NULL, y = "Mean temperature (°C)") +
    theme_climate() +
    theme(axis.text.x = element_text(size = 9),
          axis.text.y = element_text(size = 9))

# ---- By state: precip -------------------------------------------------------
p_state_precip <- ggplot(state_ts, aes(x = date_month, y = avg_precip)) +
    geom_line(color = PRECIP_COLOR, linewidth = 0.35) +
    facet_wrap(~ name_state, ncol = 7) +
    scale_x_date(breaks = year_break_dates[c(1, 3, 5)],
                 labels = year_breaks[c(1, 3, 5)],
                 expand = expansion(mult = 0.02)) +
    labs(tag = "C", x = NULL, y = "Max. hourly precipitation (mm/h)") +
    theme_climate() +
    theme(axis.text.x = element_text(size = 9),
          axis.text.y = element_text(size = 9))

# ---- By biome: temp ---------------------------------------------------------
biome_ts <- biome_ts %>%
    mutate(biome = factor(biome, levels = BIOME_LEVELS))

p_biome_temp <- ggplot(biome_ts, aes(x = date_month, y = avg_temp,
                                     color = biome)) +
    geom_line(linewidth = 0.45, show.legend = FALSE) +
    facet_wrap(~ biome, ncol = 3) +
    scale_color_manual(values = BIOME_COLORS, drop = FALSE) +
    scale_x_date(breaks = year_break_dates[c(1, 3, 5)],
                 labels = year_breaks[c(1, 3, 5)],
                 expand = expansion(mult = 0.02)) +
    labs(tag = "D", x = NULL, y = "Mean temperature (°C)") +
    theme_climate()

# ---- By biome: precip -------------------------------------------------------
p_biome_precip <- ggplot(biome_ts, aes(x = date_month, y = avg_precip,
                                       color = biome)) +
    geom_line(linewidth = 0.45, show.legend = FALSE) +
    facet_wrap(~ biome, ncol = 3) +
    scale_color_manual(values = BIOME_COLORS, drop = FALSE) +
    scale_x_date(breaks = year_break_dates[c(1, 3, 5)],
                 labels = year_breaks[c(1, 3, 5)],
                 expand = expansion(mult = 0.02)) +
    labs(tag = "E", x = NULL, y = "Max. hourly precipitation (mm/h)") +
    theme_climate()

# ==============================================================================
# 4. COMPOSITE
# ==============================================================================
brazil_row <- p_brazil_temp + p_brazil_precip + plot_layout(ncol = 2)

composite <- brazil_row /
    p_state_temp /
    p_state_precip /
    p_biome_temp /
    p_biome_precip +
    plot_layout(heights = c(1, 1.6, 1.6, 1.2, 1.2))

# ==============================================================================
# 5. SAVE FIGURE + UNDERLYING DATA + CAPTION
# ==============================================================================
base_name <- "FigS_temperature_precipitation_timeseries"

output_dir <- file.path(FIGURES, "manuscript", "Supplementary", base_name)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(
    plot     = composite,
    filename = file.path(output_dir, paste0(base_name, ".png")),
    width    = 12, height = 18, dpi = FIGURE_DPI, bg = "white"
)
cat("Figure saved to:",
    file.path(output_dir, paste0(base_name, ".png")), "\n")

# Per-scope CSVs (underlying data)
write.csv(brazil_ts,
          file.path(output_dir, paste0(base_name, "_brazil.csv")),
          row.names = FALSE)
write.csv(state_ts,
          file.path(output_dir, paste0(base_name, "_state.csv")),
          row.names = FALSE)
write.csv(biome_ts,
          file.path(output_dir, paste0(base_name, "_biome.csv")),
          row.names = FALSE)

caption <- paste0(
"Figure S3. Mean monthly 2-m air temperature and total precipitation across ",
"the analytic sample of Brazilian municipalities, ",
"Jan 1, ", YEAR_START, " - Dec 1, ", YEAR_END, ".\n\n",

"(A) Brazil overall - unweighted spatial mean across all ",
sprintf("%d ", n_munis),
"sampled municipalities, by calendar month (light red/blue lines). The dark ",
"line is a centred 12-month rolling mean highlighting the long-run trend.\n\n",

"(B) and (C) One small multiple per state, showing the unweighted spatial ",
"mean across municipalities in that state.\n\n",

"(D) and (E) One small multiple per IBGE biome (Amazonia, Cerrado, Caatinga, ",
"Mata Atlantica, Pampa, Pantanal), showing the unweighted spatial mean ",
"across municipalities in that biome; panel colour matches the biome ",
"palette used elsewhere in the manuscript.\n\n",

"Climate inputs are ERA5 reanalysis at the municipality-month level ",
"(temperature from 2-m air temperature, precipitation from daily total ",
"precipitation summarised to a monthly mean of the daily maxima). The ",
"analytic sample is the same as in Figure S1.\n"
)

caption_file <- file.path(output_dir, paste0(base_name, "_caption.txt"))
writeLines(caption, caption_file, useBytes = TRUE)
cat("Caption saved to:", caption_file, "\n")
