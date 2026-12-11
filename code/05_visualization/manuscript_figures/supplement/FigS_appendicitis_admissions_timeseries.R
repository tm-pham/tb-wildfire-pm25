# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-06-26
# Title: Supplementary Figures - Monthly appendicitis hospital admissions and
#        admission rate, Brazil overall and by state
# ---------------------------------------------------------------------------- #
# Description:
# Descriptive supplementary figures for the negative-control-outcome
# (appendicitis) sensitivity analysis. Built from the SIH-RD municipality-monthly
# extract (primary diagnosis ICD-10 K35, acute appendicitis). Two two-panel
# figures are produced:
#   1. Counts    (FigS_appendicitis_admissions_timeseries):
#        Panel A: Brazil overall monthly admission count.
#        Panel B: One series per federation unit (faceted, independent y-axes).
#   2. Incidence (FigS_appendicitis_incidence_timeseries):
#        Same A/B structure, but monthly admissions per 100,000 population.
#
# Incidence is a MONTHLY rate (not annualized): monthly admission count divided
# by that year's population, x 100,000. Denominators are annual IBGE
# municipality population estimates summed to the state / national level, so the
# national total equals the sum of states by construction.
#
# The source file is the full SIH-RD municipality-monthly extract (every
# municipality with >=1 admission in a month), not restricted to the TB analytic
# sample. Municipality -> state is the first two digits of the 6-digit IBGE code
# (project convention).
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

# Drop the last N months of the series (guards against the SIH-RD
# right-truncation cliff). Now 0: the 2024 processing files have been fetched and
# appendicitis_municip_monthly.rds rebuilt, so late-2023 admissions are
# backfilled and 2023 is complete. Raise it again only if extending past 2023.
TRIM_TAIL_MONTHS <- 0

BRAZIL_COLOR <- "grey15"
STATE_COLOR  <- "#1B9E77" # appendicitis accent (distinct from leprosy/TB/NO2)

# Figure size (inches). Widened for the per-state facet grid.
FIG_WIDTH  <- 15
FIG_HEIGHT <- 11

appx_file <- file.path(DATA_PROCESSED, "SIH_RD", "appendicitis_municip_monthly.rds")

# ==============================================================================
# 1. LOAD DATA
# ==============================================================================
if (!file.exists(appx_file)) {
    stop(sprintf(
        "Appendicitis monthly file not found: %s\nRun code/02_data_processing/02_fetch_appendicitis_SIH.R first.",
        appx_file
    ))
}

appx <- readRDS(appx_file) %>%
    as.data.frame() %>%
    mutate(
        code_municip = as.integer(code_municip),
        date_month   = as.Date(date_month),
        year         = as.integer(format(date_month, "%Y")),
        code_state   = as.integer(substr(sprintf("%06d", code_municip), 1, 2))
    )

# Optionally restrict to year range
if (!is.null(YEAR_START)) appx <- appx %>% filter(year >= YEAR_START)
if (!is.null(YEAR_END))   appx <- appx %>% filter(year <= YEAR_END)

# Trim the right-truncated tail (see TRIM_TAIL_MONTHS above).
if (TRIM_TAIL_MONTHS > 0 && nrow(appx) > 0) {
    tail_cutoff <- seq(max(appx$date_month),
                       by = sprintf("-%d months", TRIM_TAIL_MONTHS),
                       length.out = 2)[2]
    appx <- appx %>% filter(date_month <= tail_cutoff)
    cat(sprintf("Trimmed last %d month(s); series ends %s.\n",
                TRIM_TAIL_MONTHS, format(max(appx$date_month), "%Y-%m")))
}

# Attach state names; flag any municipality codes that fail to map to a state
appx <- appx %>% left_join(state_table, by = "code_state")
n_unmapped <- sum(is.na(appx$name_state))
if (n_unmapped > 0) {
    cat(sprintf(
        "Warning: %s rows (%s admissions) have a municipality code that does not map to a state - dropped.\n",
        format(n_unmapped, big.mark = ","),
        format(sum(appx$appendicitis_cases[is.na(appx$name_state)]), big.mark = ",")
    ))
    appx <- appx %>% filter(!is.na(name_state))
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

# Reporting-coverage ramp (for the caption caveat): how many municipalities
# record >=1 admission in the first vs last year of the series.
n_munis_start <- appx %>% filter(year == min(year)) %>% distinct(code_municip) %>% nrow()
n_munis_end   <- appx %>% filter(year == max(year)) %>% distinct(code_municip) %>% nrow()

# Observed date range (for titles / captions / filenames)
date_min <- min(appx$date_month)
date_max <- max(appx$date_month)
fmt_date <- function(d) {
    d <- as.Date(d)
    sprintf("%s %d, %d",
            format(d, "%b"), as.integer(format(d, "%d")), as.integer(format(d, "%Y")))
}
date_range_lab <- sprintf("%s - %s", fmt_date(date_min), fmt_date(date_max))

# ==============================================================================
# 2. AGGREGATE: BRAZIL OVERALL + PER STATE (counts + incidence per 100k)
# ==============================================================================
appx_brazil <- appx %>%
    group_by(year, date_month) %>%
    summarise(appendicitis_cases = sum(appendicitis_cases), .groups = "drop") %>%
    left_join(pop_brazil_year, by = "year") %>%
    mutate(incidence_100k = appendicitis_cases / population * 1e5)

appx_state <- appx %>%
    group_by(code_state, abbrev_state, name_state, year, date_month) %>%
    summarise(appendicitis_cases = sum(appendicitis_cases), .groups = "drop") %>%
    left_join(pop_state_year, by = c("abbrev_state", "year")) %>%
    mutate(incidence_100k = appendicitis_cases / population * 1e5)

# Facet order: alphabetical by full state name (matches FigS_NO2_timeseries)
state_name_levels <- state_table %>% arrange(name_state) %>% pull(name_state)
appx_state <- appx_state %>%
    mutate(name_state = factor(name_state, levels = state_name_levels))

cat(sprintf("Brazil total appendicitis admissions %s: %s\n",
            date_range_lab, format(sum(appx_brazil$appendicitis_cases), big.mark = ",")))

# ==============================================================================
# 3. SHARED AESTHETICS
# ==============================================================================
yr_lo <- as.integer(format(date_min, "%Y"))
yr_hi <- as.integer(format(date_max, "%Y"))
# X-axis breaks anchored at the first and last year of the (trimmed) series.
# Panel A every 4 years; Panel B coarser (every 10) to avoid crowding the facets.
year_breaks_a <- unique(c(seq(yr_lo, yr_hi, by = 4), yr_hi))
year_breaks_b <- unique(c(seq(yr_lo, yr_hi, by = 10), yr_hi))
date_breaks_a <- as.Date(paste0(year_breaks_a, "-01-01"))
date_breaks_b <- as.Date(paste0(year_breaks_b, "-01-01"))

theme_ts <- theme_classic(base_size = 13) +
    theme(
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
    p_brazil <- ggplot(appx_brazil, aes(x = date_month, y = .data[[yvar]])) +
        geom_line(color = BRAZIL_COLOR, linewidth = 0.7) +
        scale_x_date(breaks = date_breaks_a, labels = year_breaks_a,
                     expand = expansion(mult = 0.01)) +
        scale_y_continuous(limits = c(0, NA), labels = scales::label_comma(),
                           expand = expansion(mult = c(0, 0.05))) +
        labs(x = NULL, y = y_lab) +
        theme_ts

    p_states <- ggplot(appx_state, aes(x = date_month, y = .data[[yvar]])) +
        geom_line(color = STATE_COLOR, linewidth = 0.45) +
        facet_wrap(~ name_state, ncol = 6, scales = "free_y") +
        scale_x_date(breaks = date_breaks_b, labels = year_breaks_b,
                     expand = expansion(mult = 0.01)) +
        scale_y_continuous(limits = c(0, NA), labels = scales::label_comma(),
                           expand = expansion(mult = c(0, 0.05))) +
        labs(x = NULL, y = y_lab) +
        theme_ts +
        theme(axis.text.x = element_text(size = 10),
              axis.text.y = element_text(size = 10),
              strip.text  = element_text(face = "bold", size = 10))

    # Plain (non-bold) panel tags per project figure convention.
    p_brazil / p_states +
        plot_layout(heights = c(1, 2.6)) +
        plot_annotation(
            tag_levels = "A",
            theme = theme(plot.tag = element_text(size = 16))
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

    write.csv(appx_brazil,
              file.path(output_dir, paste0(base_name, "_brazil.csv")), row.names = FALSE)
    write.csv(appx_state %>%
                  select(code_state, abbrev_state, name_state, year, date_month,
                         appendicitis_cases, population, incidence_100k) %>%
                  arrange(name_state, date_month),
              file.path(output_dir, paste0(base_name, "_states.csv")), row.names = FALSE)

    writeLines(caption, file.path(output_dir, paste0(base_name, "_caption.txt")),
               useBytes = TRUE)
    cat("Figure saved to:", file.path(output_dir, paste0(base_name, ".png")), "\n")
}

# Shared data-source / caveat paragraph appended to both captions.
notes_common <- paste0(
"Admissions are SIH-RD hospitalizations for a primary diagnosis of acute ",
"appendicitis (ICD-10 K35), counted at the patient's municipality of residence ",
"and dated by month of admission. SIH-RD covers SUS (public-system) ",
"hospitalizations only, so the private sector is not represented. ",
"Municipality-to-state assignment uses the first two digits of the IBGE ",
"municipality code. The gradual rise across the early years partly reflects ",
sprintf("expanding SIH municipal coverage (%s municipalities recorded an ",
        format(n_munis_start, big.mark = ",")),
sprintf("admission in %d versus %s in %d), not solely a change in incidence. ",
        yr_lo, format(n_munis_end, big.mark = ","), yr_hi),
"The decline from 2020 reflects COVID-19 disruption to hospital care. Counts ",
"for 2023 are completed by backfilling late admissions from the 2024 SIH-RD ",
"processing files; a negligible tail of 2023 admissions processed in 2025 or ",
"later may remain pending. One state-month is absent at source (Amapa, October ",
"2007). Data source: SIH-RD (Sistema de Informacoes Hospitalares do SUS), ",
"Brazilian Ministry of Health, via the microdatasus package; population ",
"estimates from IBGE.\n"
)

# ==============================================================================
# 4. FIGURE 1 - COUNTS
# ==============================================================================
comp_count <- build_composite("appendicitis_cases", "Appendicitis admissions per month")

caption_count <- paste0(
"Figure S. Monthly appendicitis hospital admissions in Brazil, ",
date_range_lab, ".\n\n",

"(A) Brazil-wide monthly appendicitis admission count, summed across all ",
"municipalities with at least one SIH-RD admission for acute appendicitis. ",
sprintf("Total admissions over the period: %s.\n\n",
        format(sum(appx_brazil$appendicitis_cases), big.mark = ",")),

"(B) Monthly appendicitis admissions for each of the 27 federation units (26 ",
"states + Federal District), summed across municipalities within each state. ",
"Y-axes are independent across panels to reveal within-state temporal patterns; ",
"absolute admission volumes differ substantially across states (note y-axis ",
"scales) and broadly track state population, with the largest counts in the ",
"populous Southeast (Sao Paulo, Minas Gerais).\n\n",

"Counts are raw admission totals, not incidence rates and not population-",
"adjusted. ", notes_common
)

emit_figure("FigS_appendicitis_admissions_timeseries", comp_count, caption_count)

# ==============================================================================
# 5. FIGURE 2 - INCIDENCE (PER 100,000 POPULATION)
# ==============================================================================
comp_inc <- build_composite("incidence_100k", "Appendicitis admissions\nper 100,000 per month")

caption_inc <- paste0(
"Figure S. Monthly appendicitis hospital admission rate in Brazil, ",
date_range_lab, ".\n\n",

"(A) Brazil-wide monthly appendicitis admission rate per 100,000 population, ",
"computed as the national monthly admission count divided by that year's ",
"national population, x 100,000.\n\n",

"(B) Monthly appendicitis admission rate per 100,000 for each of the 27 ",
"federation units (26 states + Federal District), using state population as ",
"the denominator. Y-axes are independent across panels (note scales); ",
"per-capita admission rates are far more uniform across states than the ",
"absolute counts in the companion figure, since the population denominator ",
"removes the dominance of the most populous states.\n\n",

"Rates are MONTHLY (not annualized): a monthly admission count divided by the ",
"year's population. Denominators are annual IBGE municipality population ",
"estimates summed to the state / national level. ", notes_common
)

emit_figure("FigS_appendicitis_incidence_timeseries", comp_inc, caption_inc)
