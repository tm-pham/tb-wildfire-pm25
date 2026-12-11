# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-06-08
# Title: Supplementary Figures - Monthly leprosy (hanseniase) notifications and
#        notification rate, Brazil overall and by state
# ---------------------------------------------------------------------------- #
# Description:
# Descriptive supplementary figures for the negative-control-outcome (leprosy)
# sensitivity analysis. Built from the SINAN-HANS municipality-monthly extract.
# Two two-panel figures are produced:
#   1. Counts    (FigS_leprosy_notifications_timeseries):
#        Panel A: Brazil overall monthly notification count.
#        Panel B: One series per federation unit (faceted, independent y-axes).
#   2. Incidence (FigS_leprosy_incidence_timeseries):
#        Same A/B structure, but monthly notifications per 100,000 population.
#
# Incidence is a MONTHLY rate (not annualized): monthly notification count
# divided by that year's population, x 100,000. Denominators are annual IBGE
# municipality population estimates summed to the state / national level, so the
# national total equals the sum of states by construction.
#
# The source file is the full SINAN-HANS municipality-monthly extract (every
# municipality with >=1 notification in a month), not restricted to the TB
# analytic sample. Municipality -> state is the first two digits of the 6-digit
# IBGE code (project convention).
# ============================================================================ #

source(here::here("00_config/init.R"))

suppressPackageStartupMessages({
    library(patchwork)
})

# ==============================================================================
# 0. CONFIG
# ==============================================================================
YEAR_START <- 2003 # First year to include (NULL = no lower bound)
YEAR_END   <- 2023 # Last year to include  (NULL = no upper bound)

BRAZIL_COLOR <- "grey15"
STATE_COLOR  <- "#D95F02" # leprosy accent (distinct from TB/NO2 figures)

# Figure size (inches). Widened for the per-state facet grid.
FIG_WIDTH  <- 15
FIG_HEIGHT <- 11

lep_file <- file.path(DATA_PROCESSED, "SINAN_HANS", "leprosy_municip_monthly.rds")

# ==============================================================================
# 1. LOAD DATA
# ==============================================================================
if (!file.exists(lep_file)) {
    stop(sprintf(
        "Leprosy monthly file not found: %s\nRun code/02_data_processing/02_fetch_leprosy_SINAN.R first.",
        lep_file
    ))
}

lep <- readRDS(lep_file) %>%
    as.data.frame() %>%
    mutate(
        code_municip = as.integer(code_municip),
        date_month   = as.Date(date_month),
        year         = as.integer(format(date_month, "%Y")),
        code_state   = as.integer(substr(sprintf("%06d", code_municip), 1, 2))
    )

# Optionally restrict to year range
if (!is.null(YEAR_START)) lep <- lep %>% filter(year >= YEAR_START)
if (!is.null(YEAR_END))   lep <- lep %>% filter(year <= YEAR_END)

# Attach state names; flag any municipality codes that fail to map to a state
lep <- lep %>% left_join(state_table, by = "code_state")
n_unmapped <- sum(is.na(lep$name_state))
if (n_unmapped > 0) {
    cat(sprintf(
        "Warning: %s rows (%s notifications) have a municipality code that does not map to a state - dropped.\n",
        format(n_unmapped, big.mark = ","),
        format(sum(lep$leprosy_cases[is.na(lep$name_state)]), big.mark = ",")
    ))
    lep <- lep %>% filter(!is.na(name_state))
}

# Annual IBGE population estimates -> denominators for incidence rates
pop_municip <- readRDS(file.path(
    DATA_PROCESSED, "population_data", POPULATION_MUNICIP_DATA
)) %>%
    mutate(year = as.integer(year)) %>%
    select(abbrev_state, year, population)

# na.rm: a handful of (mostly newly-created) municipalities lack a population
# estimate in some years; without na.rm a single NA voids the whole state/national
# denominator for that year (CLAUDE.md sum-NA gotcha).
pop_state_year  <- pop_municip %>%
    group_by(abbrev_state, year) %>%
    summarise(population = sum(population, na.rm = TRUE), .groups = "drop")
pop_brazil_year <- pop_municip %>%
    group_by(year) %>%
    summarise(population = sum(population, na.rm = TRUE), .groups = "drop")

# Observed date range (for titles / captions / filenames)
date_min <- min(lep$date_month)
date_max <- max(lep$date_month)
fmt_date <- function(d) {
    d <- as.Date(d)
    sprintf("%s %d, %d",
            format(d, "%b"), as.integer(format(d, "%d")), as.integer(format(d, "%Y")))
}
date_range_lab <- sprintf("%s - %s", fmt_date(date_min), fmt_date(date_max))

# ==============================================================================
# 2. AGGREGATE: BRAZIL OVERALL + PER STATE (counts + incidence per 100k)
# ==============================================================================
lep_brazil <- lep %>%
    group_by(year, date_month) %>%
    summarise(leprosy_cases = sum(leprosy_cases), .groups = "drop") %>%
    left_join(pop_brazil_year, by = "year") %>%
    mutate(incidence_100k = leprosy_cases / population * 1e5)

lep_state <- lep %>%
    group_by(code_state, abbrev_state, name_state, year, date_month) %>%
    summarise(leprosy_cases = sum(leprosy_cases), .groups = "drop") %>%
    left_join(pop_state_year, by = c("abbrev_state", "year")) %>%
    mutate(incidence_100k = leprosy_cases / population * 1e5)

# Facet order: alphabetical by full state name (matches FigS_NO2_timeseries)
state_name_levels <- state_table %>% arrange(name_state) %>% pull(name_state)
lep_state <- lep_state %>%
    mutate(name_state = factor(name_state, levels = state_name_levels))

cat(sprintf("Brazil total leprosy notifications %s: %s\n",
            date_range_lab, format(sum(lep_brazil$leprosy_cases), big.mark = ",")))

# ==============================================================================
# 3. SHARED AESTHETICS
# ==============================================================================
yr_lo <- as.integer(format(date_min, "%Y"))
yr_hi <- as.integer(format(date_max, "%Y"))
year_breaks <- seq(floor(yr_lo / 4) * 4, yr_hi, by = 4)
date_breaks <- as.Date(paste0(year_breaks, "-01-01"))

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

# Build the standard two-panel composite (A: Brazil overall, B: per state)
# for a given y-variable. yvar is a column present in both data frames.
build_composite <- function(yvar, y_lab) {
    p_brazil <- ggplot(lep_brazil, aes(x = date_month, y = .data[[yvar]])) +
        geom_line(color = BRAZIL_COLOR, linewidth = 0.7) +
        scale_x_date(breaks = date_breaks, labels = year_breaks,
                     expand = expansion(mult = 0.01)) +
        scale_y_continuous(limits = c(0, NA), labels = scales::label_comma(),
                           expand = expansion(mult = c(0, 0.05))) +
        labs(x = NULL, y = y_lab) +
        theme_ts

    p_states <- ggplot(lep_state, aes(x = date_month, y = .data[[yvar]])) +
        geom_line(color = STATE_COLOR, linewidth = 0.45) +
        facet_wrap(~ name_state, ncol = 6, scales = "free_y") +
        scale_x_date(breaks = date_breaks[seq(1, length(date_breaks), by = 2)],
                     labels = year_breaks[seq(1, length(year_breaks), by = 2)],
                     expand = expansion(mult = 0.01)) +
        scale_y_continuous(limits = c(0, NA), labels = scales::label_comma(),
                           expand = expansion(mult = c(0, 0.05))) +
        labs(x = NULL, y = y_lab) +
        theme_ts +
        theme(axis.text.x = element_text(size = 10),
              axis.text.y = element_text(size = 10),
              strip.text  = element_text(face = "bold", size = 10))

    p_brazil / p_states +
        plot_layout(heights = c(1, 2.6)) +
        plot_annotation(
            tag_levels = "A",
            theme = theme(plot.tag = element_text(face = "bold", size = 16))
        )
}

# Save a composite + its underlying series + caption into its own folder.
emit_figure <- function(base_name, composite, caption) {
    output_dir <- file.path(FIGURES, "manuscript", "Supplementary", base_name)
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

    ggsave(file.path(output_dir, paste0(base_name, ".png")), composite,
           width = FIG_WIDTH, height = FIG_HEIGHT, dpi = FIGURE_DPI, bg = "white")
    ggsave(file.path(output_dir, paste0(base_name, ".pdf")), composite,
           width = FIG_WIDTH, height = FIG_HEIGHT, device = cairo_pdf, bg = "white")

    write.csv(lep_brazil,
              file.path(output_dir, paste0(base_name, "_brazil.csv")), row.names = FALSE)
    write.csv(lep_state %>%
                  select(code_state, abbrev_state, name_state, year, date_month,
                         leprosy_cases, population, incidence_100k) %>%
                  arrange(name_state, date_month),
              file.path(output_dir, paste0(base_name, "_states.csv")), row.names = FALSE)

    writeLines(caption, file.path(output_dir, paste0(base_name, "_caption.txt")),
               useBytes = TRUE)
    cat("Figure saved to:", file.path(output_dir, paste0(base_name, ".png")), "\n")
}

# ==============================================================================
# 4. FIGURE 1 - COUNTS
# ==============================================================================
comp_count <- build_composite("leprosy_cases", "Leprosy notifications per month")

caption_count <- paste0(
"Figure S. Monthly leprosy (hanseniase) notifications in Brazil, ",
date_range_lab, ".\n\n",

"(A) Brazil-wide monthly leprosy notification count, summed across all ",
"municipalities reporting to SINAN-HANS. ",
sprintf("Total notifications over the period: %s.\n\n",
        format(sum(lep_brazil$leprosy_cases), big.mark = ",")),

"(B) Monthly leprosy notifications for each of the 27 federation units (26 ",
"states + Federal District), summed across municipalities within each state. ",
"Y-axes are independent across panels to reveal within-state temporal patterns; ",
"absolute notification volumes differ substantially across states (note y-axis ",
"scales) - leprosy is concentrated in the North, Northeast, and Central-West ",
"regions.\n\n",

"Counts are raw notification totals, not incidence rates and not population-",
"adjusted. Municipality-to-state assignment uses the first two digits of the ",
"IBGE municipality code. Marked declines from 2020 reflect COVID-19 disruption ",
"to leprosy case detection. Data source: SINAN-HANS (Sistema de Informacao de ",
"Agravos de Notificacao, hanseniase module), Brazilian Ministry of Health.\n"
)

emit_figure("FigS_leprosy_notifications_timeseries", comp_count, caption_count)

# ==============================================================================
# 5. FIGURE 2 - INCIDENCE (PER 100,000 POPULATION)
# ==============================================================================
comp_inc <- build_composite("incidence_100k", "Leprosy notifications\nper 100,000 per month")

caption_inc <- paste0(
"Figure S. Monthly leprosy (hanseniase) notification rate in Brazil, ",
date_range_lab, ".\n\n",

"(A) Brazil-wide monthly leprosy notification rate per 100,000 population, ",
"computed as the national monthly notification count divided by that year's ",
"national population, x 100,000.\n\n",

"(B) Monthly leprosy notification rate per 100,000 for each of the 27 ",
"federation units (26 states + Federal District), using state population as ",
"the denominator. Y-axes are independent across panels (note scales); the ",
"per-capita burden is highest in the Central-West and North (e.g. Mato Grosso, ",
"Tocantins, Para), well above the high-population states of the Southeast.\n\n",

"Rates are MONTHLY (not annualized): a monthly notification count divided by ",
"the year's population. Denominators are annual IBGE municipality population ",
"estimates summed to the state / national level. Municipality-to-state ",
"assignment uses the first two digits of the IBGE municipality code. Marked ",
"declines from 2020 reflect COVID-19 disruption to leprosy case detection. ",
"Data sources: SINAN-HANS (hanseniase module), Brazilian Ministry of Health; ",
"population estimates from IBGE.\n"
)

emit_figure("FigS_leprosy_incidence_timeseries", comp_inc, caption_inc)
