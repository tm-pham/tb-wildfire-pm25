# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-05-19
# Title: Supplementary Figure S3 - Monthly NO2 time series, Brazil overall,
#        by state, and by IBGE biome
# ---------------------------------------------------------------------------- #
# Description:
# Three-panel supplementary figure showing the monthly mean ambient NO2
# concentration (µg/m³) across the analytic sample, 2003-2023.
#   Panel A: Brazil overall (population-weighted across municipalities).
#   Panel B: One series per state (faceted).
#   Panel C: One series per IBGE biome (population-weighted across
#            municipalities within biome; faceted).
#
# Brazil-overall and per-biome aggregates are population-weighted to give an
# exposure-relevant national/biome mean. State aggregates use the pre-built
# state-monthly file (geobr area-weighted average across pixels within state).
# ============================================================================ #

source(here::here("00_config/init.R"))

suppressPackageStartupMessages({
    library(patchwork)
})

# ==============================================================================
# 0. CONFIG
# ==============================================================================
YEAR_START <- 2003
YEAR_END   <- 2023

PM25_SOURCE <- "GFED_fire"

panel_file <- file.path(
    DATA_PROCESSED, "panel_regression_data",
    "brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds"
)

BRAZIL_COLOR <- "grey15"
STATE_COLOR  <- "#DD3497"

# ==============================================================================
# 1. LOAD DATA
# ==============================================================================
panel_df <- readRDS(panel_file)
analytic_codes <- unique(as.numeric(panel_df$code_municip))

no2_state_monthly <- readRDS(file.path(
    DATA_PROCESSED, "NO2", "Brazil_no2_data_state_monthly.rds"
)) %>%
    mutate(year = as.integer(year)) %>%
    filter(year >= YEAR_START, year <= YEAR_END) %>%
    left_join(state_table, by = "abbrev_state")

no2_municip_monthly <- readRDS(file.path(
    DATA_PROCESSED, "NO2", "Brazil_no2_data_municip_monthly.rds"
)) %>%
    mutate(
        year         = as.integer(year),
        code_municip = as.numeric(code_municip)
    ) %>%
    filter(year >= YEAR_START, year <= YEAR_END) %>%
    filter(code_municip %in% analytic_codes)

biome_lookup <- readRDS(file.path(
    DATA_PROCESSED, "biomes", "municipality_biome_lookup.rds"
)) %>%
    mutate(
        code_municip = as.numeric(code_municip),
        biome        = factor(biome, levels = BIOME_LEVELS)
    )

pop_municip <- readRDS(file.path(
    DATA_PROCESSED, "population_data", POPULATION_MUNICIP_DATA
)) %>%
    mutate(
        year         = as.integer(year),
        code_municip = as.numeric(code_municip)
    ) %>%
    select(code_municip, year, population)

# ==============================================================================
# 2. BUILD POPULATION-WEIGHTED AGGREGATES (BRAZIL + BIOME)
# ==============================================================================
no2_muni_pop <- no2_municip_monthly %>%
    left_join(biome_lookup, by = "code_municip") %>%
    left_join(pop_municip,   by = c("code_municip", "year")) %>%
    filter(!is.na(avg_no2), !is.na(population), population > 0)

no2_brazil <- no2_muni_pop %>%
    group_by(date_month) %>%
    summarise(
        avg_no2 = sum(avg_no2 * population) / sum(population),
        .groups = "drop"
    )

no2_biome <- no2_muni_pop %>%
    filter(!is.na(biome)) %>%
    group_by(biome, date_month) %>%
    summarise(
        avg_no2 = sum(avg_no2 * population) / sum(population),
        .groups = "drop"
    ) %>%
    mutate(biome = factor(biome, levels = BIOME_LEVELS))

# ==============================================================================
# 3. SHARED AESTHETICS
# ==============================================================================
year_breaks <- seq(YEAR_START, YEAR_END, by = 4)
date_breaks <- as.Date(paste0(year_breaks, "-01-01"))

y_lab <- expression("Monthly mean NO"[2] ~ "(" * mu * "g/m"^3 * ")")

theme_ts <- theme_classic(base_size = 13) +
    theme(
        plot.title       = element_text(face = "bold", size = 14),
        strip.background = element_rect(fill = "grey95", color = NA),
        strip.text       = element_text(face = "bold", size = 11),
        axis.title       = element_text(size = 13),
        axis.text        = element_text(size = 11),
        panel.grid       = element_blank(),
        axis.line        = element_line(colour = "black"),
        plot.margin      = margin(4, 6, 4, 6)
    )

# ==============================================================================
# 4. PANEL A - BRAZIL OVERALL
# ==============================================================================
p_brazil <- ggplot(no2_brazil, aes(x = date_month, y = avg_no2)) +
    geom_line(color = BRAZIL_COLOR, linewidth = 0.7) +
    scale_x_date(breaks = date_breaks, labels = year_breaks,
                 expand = expansion(mult = 0.01)) +
    scale_y_continuous(limits = c(0, NA),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = y_lab) +
    theme_ts

# ==============================================================================
# 5. PANEL B - PER STATE
# ==============================================================================
state_name_levels <- state_table %>%
    arrange(name_state) %>%
    pull(name_state)

no2_state_plot <- no2_state_monthly %>%
    mutate(name_state = factor(name_state, levels = state_name_levels))

p_states <- ggplot(no2_state_plot, aes(x = date_month, y = avg_no2)) +
    geom_line(color = STATE_COLOR, linewidth = 0.45) +
    facet_wrap(~ name_state, ncol = 6, scales = "free_y") +
    scale_x_date(breaks = date_breaks[seq(1, length(date_breaks), by = 2)],
                 labels = year_breaks[seq(1, length(year_breaks), by = 2)],
                 expand = expansion(mult = 0.01)) +
    scale_y_continuous(limits = c(0, NA),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = y_lab) +
    theme_ts +
    theme(axis.text.x = element_text(size = 10),
          axis.text.y = element_text(size = 10),
          strip.text  = element_text(face = "bold", size = 10))

# ==============================================================================
# 6. PANEL C - PER BIOME
# ==============================================================================
p_biome <- ggplot(no2_biome, aes(x = date_month, y = avg_no2, color = biome)) +
    geom_line(linewidth = 0.6) +
    facet_wrap(~ biome, ncol = 3, scales = "free_y") +
    scale_color_manual(values = BIOME_COLORS, drop = FALSE, guide = "none") +
    scale_x_date(breaks = date_breaks, labels = year_breaks,
                 expand = expansion(mult = 0.01)) +
    scale_y_continuous(limits = c(0, NA),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = y_lab) +
    theme_ts

# ==============================================================================
# 7. COMPOSITE
# ==============================================================================
composite <- p_brazil / p_states / p_biome +
    plot_layout(heights = c(1, 2.4, 1.6)) +
    plot_annotation(
        tag_levels = "A",
        theme = theme(plot.tag = element_text(face = "bold", size = 16))
    )

# ==============================================================================
# 8. SAVE FIGURE + CAPTION + UNDERLYING DATA
# ==============================================================================
base_name <- "FigS_NO2_timeseries"

output_dir <- file.path(FIGURES, "manuscript", "Supplementary", base_name)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(
    plot     = composite,
    filename = file.path(output_dir, paste0(base_name, ".png")),
    width    = 11, height = 13, dpi = FIGURE_DPI, bg = "white"
)

cat("Figure saved to:",
    file.path(output_dir, paste0(base_name, ".png")), "\n")

# Underlying series
write.csv(
    no2_brazil,
    file.path(output_dir, paste0(base_name, "_brazil.csv")),
    row.names = FALSE
)
write.csv(
    no2_state_monthly %>%
        select(abbrev_state, name_state, date_month, year, avg_no2),
    file.path(output_dir, paste0(base_name, "_states.csv")),
    row.names = FALSE
)
write.csv(
    no2_biome,
    file.path(output_dir, paste0(base_name, "_biomes.csv")),
    row.names = FALSE
)

caption <- paste0(
"Figure S3. Monthly mean ambient NO2 concentration across the analytic ",
"sample, Jan 1, 2003 - Dec 31, 2023.\n\n",

"(A) Brazil-wide monthly mean NO2 (microg/m^3), computed as the ",
"population-weighted average of municipality monthly means across all ",
sprintf("municipalities in the analytic sample (n = %s). ",
        format(length(analytic_codes), big.mark = ",")),
"Weights are annual IBGE municipality population estimates.\n\n",

"(B) Monthly mean NO2 for each of the 27 federation units (26 states + ",
"Federal District), from state-level monthly aggregates (area-weighted ",
"average across grid cells within state). Y-axes are independent across ",
"panels to reveal within-state temporal patterns; absolute levels differ ",
"substantially across states (note y-axis scales).\n\n",

"(C) Monthly mean NO2 by IBGE biome (Amazonia, Cerrado, Caatinga, Mata ",
"Atlantica, Pampa, Pantanal), computed as the population-weighted average of ",
"municipality monthly means across municipalities assigned to each biome ",
"(IBGE 2019 classification) and present in the analytic sample. Y-axes are ",
"independent across biome panels (note scales).\n\n",

"Data sources: NO2 surface concentrations derived from satellite retrievals ",
"and reanalysis, processed to municipality- and state-monthly means; ",
"municipality population estimates from IBGE; biome assignments from IBGE; ",
"analytic sample defined in Figure S1.\n"
)

caption_file <- file.path(output_dir, paste0(base_name, "_caption.txt"))
writeLines(caption, caption_file, useBytes = TRUE)
cat("Caption saved to:", caption_file, "\n")
