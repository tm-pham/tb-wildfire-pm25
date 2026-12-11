# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-06-16
# Title: Supplementary Figure - Monthly ground-level ozone (O3) time series,
#        Brazil overall and by state
# ---------------------------------------------------------------------------- #
# Description:
# Two-panel supplementary figure showing the monthly mean ground-level ozone
# (O3) concentration (ug/m^3) across the analytic sample, 2003-2023.
#   Panel A: Brazil overall (population-weighted across municipalities).
#   Panel B: One series per state (faceted, independent y-axes).
#
# Companion to FigS_NO2_timeseries.R. Both Brazil-overall and per-state
# aggregates are population-weighted from the municipality-monthly O3 extract to
# give an exposure-relevant mean. (Unlike NO2, there is no pre-built
# area-weighted state-monthly O3 file, so the state panel is aggregated from
# the municipality data here; see caption.)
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
STATE_COLOR  <- "#2C7FB8"

# ==============================================================================
# 1. LOAD DATA
# ==============================================================================
panel_df <- readRDS(panel_file)
analytic_codes <- unique(as.numeric(panel_df$code_municip))

go3_municip_monthly <- readRDS(file.path(
    DATA_PROCESSED, "O3", "Brazil_go3_data_municip_monthly.rds"
)) %>%
    mutate(
        year         = as.integer(year),
        code_municip = as.numeric(code_municip)
    ) %>%
    filter(year >= YEAR_START, year <= YEAR_END) %>%
    filter(code_municip %in% analytic_codes)

pop_municip <- readRDS(file.path(
    DATA_PROCESSED, "population_data", POPULATION_MUNICIP_DATA
)) %>%
    mutate(
        year         = as.integer(year),
        code_municip = as.numeric(code_municip)
    ) %>%
    select(code_municip, year, population)

# ==============================================================================
# 2. BUILD POPULATION-WEIGHTED AGGREGATES (BRAZIL + STATE)
# ==============================================================================
# Population-weighted: weights are annual IBGE municipality population estimates.
# NA-population muni-years (~11 newly-created municipalities) are dropped before
# weighting so a single NA never voids a whole month's denominator.
go3_muni_pop <- go3_municip_monthly %>%
    left_join(pop_municip, by = c("code_municip", "year")) %>%
    filter(!is.na(avg_go3), !is.na(population), population > 0)

go3_brazil <- go3_muni_pop %>%
    group_by(date_month) %>%
    summarise(
        avg_go3 = sum(avg_go3 * population) / sum(population),
        .groups = "drop"
    )

go3_state <- go3_muni_pop %>%
    left_join(state_table, by = "abbrev_state") %>%
    group_by(abbrev_state, name_state, date_month, year) %>%
    summarise(
        avg_go3 = sum(avg_go3 * population) / sum(population),
        .groups = "drop"
    )

# ==============================================================================
# 3. SHARED AESTHETICS
# ==============================================================================
year_breaks <- seq(YEAR_START, YEAR_END, by = 4)
date_breaks <- as.Date(paste0(year_breaks, "-01-01"))

y_lab <- expression("Monthly mean ground-level O"[3] ~ "(" * mu * "g/m"^3 * ")")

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
p_brazil <- ggplot(go3_brazil, aes(x = date_month, y = avg_go3)) +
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

go3_state_plot <- go3_state %>%
    mutate(name_state = factor(name_state, levels = state_name_levels))

p_states <- ggplot(go3_state_plot, aes(x = date_month, y = avg_go3)) +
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
# 6. COMPOSITE
# ==============================================================================
composite <- p_brazil / p_states +
    plot_layout(heights = c(1, 2.8)) +
    plot_annotation(
        tag_levels = "A",
        theme = theme(plot.tag = element_text(face = "plain", size = 16))
    )

# ==============================================================================
# 7. SAVE FIGURE + CAPTION + UNDERLYING DATA
# ==============================================================================
base_name <- "FigS_go3_timeseries"

output_dir <- file.path(FIGURES, "manuscript", "Supplementary", base_name)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(
    plot     = composite,
    filename = file.path(output_dir, paste0(base_name, ".png")),
    width    = 11, height = 11, dpi = FIGURE_DPI, bg = "white"
)

cat("Figure saved to:",
    file.path(output_dir, paste0(base_name, ".png")), "\n")

# Underlying series
write.csv(
    go3_brazil,
    file.path(output_dir, paste0(base_name, "_brazil.csv")),
    row.names = FALSE
)
write.csv(
    go3_state %>%
        select(abbrev_state, name_state, date_month, year, avg_go3),
    file.path(output_dir, paste0(base_name, "_states.csv")),
    row.names = FALSE
)

caption <- paste0(
"Figure S. Monthly mean ground-level ozone (O3) concentration across the ",
"analytic sample, Jan 1, 2003 - Dec 31, 2023.\n\n",

"(A) Brazil-wide monthly mean O3 (microg/m^3), computed as the ",
"population-weighted average of municipality monthly means across all ",
sprintf("municipalities in the analytic sample (n = %s). ",
        format(length(analytic_codes), big.mark = ",")),
"Weights are annual IBGE municipality population estimates.\n\n",

"(B) Monthly mean O3 for each of the 27 federation units (26 states + ",
"Federal District), computed as the population-weighted average of ",
"municipality monthly means across municipalities within each unit. (Unlike ",
"the NO2 series, no pre-built area-weighted state-monthly O3 file exists, so ",
"state aggregates here are population-weighted from the municipality data, ",
"consistent with the Brazil-wide series in panel A.) Y-axes are independent ",
"across panels to reveal within-state temporal patterns; absolute levels ",
"differ across states (note y-axis scales).\n\n",

"Data sources: ground-level O3 surface concentrations processed to ",
"municipality-monthly means; municipality population estimates from IBGE; ",
"analytic sample defined in Figure S1.\n"
)

caption_file <- file.path(output_dir, paste0(base_name, "_caption.txt"))
writeLines(caption, caption_file, useBytes = TRUE)
cat("Caption saved to:", caption_file, "\n")
