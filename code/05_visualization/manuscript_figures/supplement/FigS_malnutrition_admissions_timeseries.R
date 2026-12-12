# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-11-13
# Title: Supplementary Figure - Monthly malnutrition hospital admission rate,
#        Brazil overall and by state
# ---------------------------------------------------------------------------- #
# Description:
# Descriptive figure for Section S1.12 (data for the malnutrition
# alternative-pathway analysis, S3.15.2; Reviewer 3, comment 1). Built from the
# SIH-RD municipality-monthly extract (principal diagnosis ICD-10 E40-E46,
# protein-energy malnutrition), 02_fetch_malnutrition_SIH.R. Companion to
# FigS_appendicitis_admissions_timeseries.R (same A/B layout, rate version only,
# which is the one the supplement shows for appendicitis):
#   Panel A: Brazil-wide monthly admissions per 100,000 population.
#   Panel B: one series per federation unit (faceted, independent y-axes).
#
# Window = the FITTED OUTCOME window, Jan 2005 - Dec 2023. Exposure starts
# Jan 2003 and the lag window is 1-24 months, so 2003-2004 enter the models only
# as lagged exposure, never as outcome months. Descriptives therefore start 2005.
#
# Rates are MONTHLY (not annualized): monthly count / that year's population x
# 100,000. Denominators are annual IBGE municipality estimates summed to state /
# national level with na.rm, so that the few municipality-years without a
# population estimate (newly-created municipalities) do not void the total.
#
# Also writes the numbers quoted in S1.12 (totals, age split, annual rates,
# share of zero municipality-months) to _summary.csv and _accompanying_text.txt.
# The caption is results-free apart from the period and data description.
# ============================================================================ #

source(here::here("00_config/init.R"))

suppressPackageStartupMessages({
    library(patchwork)
})

# ==============================================================================
# 0. CONFIG
# ==============================================================================
YEAR_START <- 2005   # first fitted outcome month (24-month lag warm-up)
YEAR_END   <- 2023

BRAZIL_COLOR <- "grey15"
STATE_COLOR  <- COLOR_HIGHLIGHT   # same accent as malnutrition in FigS_malnutrition_outcome

FIG_WIDTH  <- 15
FIG_HEIGHT <- 11
BASE_NAME  <- "FigS_malnutrition_admissions_timeseries"
OUTPUT_DIR <- file.path(FIGURES, "manuscript", "Supplementary", BASE_NAME)
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

malnut_file <- file.path(DATA_PROCESSED, "SIH_RD", "malnutrition_municip_monthly.rds")

# ==============================================================================
# 1. LOAD DATA
# ==============================================================================
if (!file.exists(malnut_file)) {
    stop("Malnutrition monthly file not found: ", malnut_file,
         "\nRun code/02_data_processing/02_fetch_malnutrition_SIH.R first.")
}

malnut <- readRDS(malnut_file) %>%
    as.data.frame() %>%
    mutate(
        code_municip = as.integer(code_municip),
        date_month   = as.Date(date_month),
        year         = as.integer(format(date_month, "%Y")),
        code_state   = as.integer(substr(sprintf("%06d", code_municip), 1, 2))
    ) %>%
    filter(year >= YEAR_START, year <= YEAR_END)

malnut <- malnut %>% left_join(state_table, by = "code_state")
n_unmapped <- sum(is.na(malnut$name_state))
if (n_unmapped > 0) {
    cat(sprintf("Warning: %s rows (%s admissions) do not map to a state - dropped.\n",
                format(n_unmapped, big.mark = ","),
                format(sum(malnut$malnutrition_cases[is.na(malnut$name_state)]),
                       big.mark = ",")))
    malnut <- malnut %>% filter(!is.na(name_state))
}

pop_municip <- readRDS(file.path(
    DATA_PROCESSED, "population_data", POPULATION_MUNICIP_DATA
)) %>%
    mutate(year = as.integer(year)) %>%
    filter(year >= YEAR_START, year <= YEAR_END)

pop_state_year <- pop_municip %>%
    group_by(abbrev_state, year) %>%
    summarise(population = sum(population, na.rm = TRUE), .groups = "drop")
pop_brazil_year <- pop_municip %>%
    group_by(year) %>%
    summarise(population = sum(population, na.rm = TRUE), .groups = "drop")

date_min <- min(malnut$date_month)
date_max <- max(malnut$date_month)
fmt_date <- function(d) {
    sprintf("%s %d, %d", format(d, "%b"), as.integer(format(d, "%d")),
            as.integer(format(d, "%Y")))
}
date_range_lab <- sprintf("%s - %s", fmt_date(date_min), fmt_date(date_max))

# ==============================================================================
# 2. AGGREGATE
# ==============================================================================
malnut_brazil <- malnut %>%
    group_by(year, date_month) %>%
    summarise(malnutrition_cases = sum(malnutrition_cases), .groups = "drop") %>%
    left_join(pop_brazil_year, by = "year") %>%
    mutate(incidence_100k = malnutrition_cases / population * 1e5)

malnut_state <- malnut %>%
    group_by(code_state, abbrev_state, name_state, year, date_month) %>%
    summarise(malnutrition_cases = sum(malnutrition_cases), .groups = "drop") %>%
    left_join(pop_state_year, by = c("abbrev_state", "year")) %>%
    mutate(incidence_100k = malnutrition_cases / population * 1e5)

state_name_levels <- state_table %>% arrange(name_state) %>% pull(name_state)
malnut_state <- malnut_state %>%
    mutate(name_state = factor(name_state, levels = state_name_levels))

# ==============================================================================
# 3. SUMMARY NUMBERS FOR S1.12
# ==============================================================================
n_total <- sum(malnut$malnutrition_cases)
n_adult <- sum(malnut$malnutrition_cases_adult)

annual <- malnut %>%
    group_by(year) %>%
    summarise(cases = sum(malnutrition_cases), .groups = "drop") %>%
    left_join(pop_brazil_year, by = "year") %>%
    mutate(rate_100k = cases / population * 1e5)
rate_start <- annual$rate_100k[annual$year == YEAR_START]
rate_end   <- annual$rate_100k[annual$year == YEAR_END]

# Zero share over the full municipality x month grid (municipalities with a
# population estimate in that year); the extract stores only non-zero rows.
n_muni_months <- pop_municip %>%
    filter(!is.na(population)) %>%
    distinct(code_municip, year) %>%
    nrow() * 12
n_nonzero   <- malnut %>% filter(malnutrition_cases > 0) %>% nrow()
share_zero  <- 1 - n_nonzero / n_muni_months

n_munis_start <- malnut %>% filter(year == YEAR_START, malnutrition_cases > 0) %>%
    distinct(code_municip) %>% nrow()
n_munis_end   <- malnut %>% filter(year == YEAR_END, malnutrition_cases > 0) %>%
    distinct(code_municip) %>% nrow()

summary_df <- data.frame(
    metric = c("Admissions (principal E40-E46)", "Aged 15+ (share)",
               sprintf("Annual rate per 100,000, %d", YEAR_START),
               sprintf("Annual rate per 100,000, %d", YEAR_END),
               "Municipality-months with zero admissions (share)",
               sprintf("Municipalities with >=1 admission, %d", YEAR_START),
               sprintf("Municipalities with >=1 admission, %d", YEAR_END)),
    value = c(n_total, round(n_adult / n_total, 3), round(rate_start, 1),
              round(rate_end, 1), round(share_zero, 3), n_munis_start, n_munis_end)
)
print(summary_df, row.names = FALSE)
write.csv(summary_df, file.path(OUTPUT_DIR, paste0(BASE_NAME, "_summary.csv")),
          row.names = FALSE)

# ==============================================================================
# 4. FIGURE (rate per 100,000 per month)
# ==============================================================================
yr_lo <- YEAR_START; yr_hi <- YEAR_END
year_breaks_a <- unique(c(seq(yr_lo, yr_hi, by = 3), yr_hi))
year_breaks_b <- unique(c(seq(yr_lo, yr_hi, by = 9), yr_hi))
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

y_lab <- "Malnutrition admissions\nper 100,000 per month"

p_brazil <- ggplot(malnut_brazil, aes(x = date_month, y = incidence_100k)) +
    geom_line(color = BRAZIL_COLOR, linewidth = 0.7) +
    scale_x_date(breaks = date_breaks_a, labels = year_breaks_a,
                 expand = expansion(mult = 0.01)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = y_lab) +
    theme_ts

p_states <- ggplot(malnut_state, aes(x = date_month, y = incidence_100k)) +
    geom_line(color = STATE_COLOR, linewidth = 0.45) +
    facet_wrap(~ name_state, ncol = 6, scales = "free_y") +
    scale_x_date(breaks = date_breaks_b, labels = year_breaks_b,
                 expand = expansion(mult = 0.01)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = y_lab) +
    theme_ts +
    theme(axis.text.x = element_text(size = 10),
          axis.text.y = element_text(size = 10),
          strip.text  = element_text(face = "bold", size = 10))

composite <- p_brazil / p_states +
    plot_layout(heights = c(1, 2.6)) +
    plot_annotation(tag_levels = "A",
                    theme = theme(plot.tag = element_text(size = 16)))

ggsave(file.path(OUTPUT_DIR, paste0(BASE_NAME, ".png")), composite,
       width = FIG_WIDTH, height = FIG_HEIGHT, dpi = FIGURE_DPI, bg = "white")
ggsave(file.path(OUTPUT_DIR, paste0(BASE_NAME, ".pdf")), composite,
       width = FIG_WIDTH, height = FIG_HEIGHT, device = cairo_pdf, bg = "white")

write.csv(malnut_brazil, file.path(OUTPUT_DIR, paste0(BASE_NAME, "_brazil.csv")),
          row.names = FALSE)
write.csv(malnut_state %>%
              select(code_state, abbrev_state, name_state, year, date_month,
                     malnutrition_cases, population, incidence_100k) %>%
              arrange(name_state, date_month),
          file.path(OUTPUT_DIR, paste0(BASE_NAME, "_states.csv")), row.names = FALSE)

# ==============================================================================
# 5. CAPTION + ACCOMPANYING TEXT
# ==============================================================================
caption <- paste0(
"Supplementary Fig. X. Monthly malnutrition hospital admission rate in Brazil, ",
date_range_lab, ". (A) Brazil-wide monthly admission rate per 100,000 ",
"population, computed as the national monthly admission count divided by that ",
"year's national population, x 100,000. (B) Monthly admission rate per 100,000 ",
"for each of the 27 federation units (26 states and the Federal District), ",
"using state population as the denominator; y-axes are independent across ",
"panels. Admissions are SIH-RD hospitalizations with a principal diagnosis of ",
"protein-energy malnutrition (ICD-10 E40-E46), counted at the patient's ",
"municipality of residence and dated by month of admission. SIH-RD covers ",
"hospitalizations funded by the Unified Health System (SUS) only. Rates are ",
"monthly, not annualized; denominators are annual IBGE municipality population ",
"estimates summed to the state and national level."
)
writeLines(caption, file.path(OUTPUT_DIR, paste0(BASE_NAME, "_caption.txt")),
           useBytes = TRUE)

acc <- sprintf(paste0(
"Between %s and %s, SIH-RD recorded %s admissions with a principal diagnosis of ",
"protein-energy malnutrition (ICD-10 E40-E46), %.0f%% of them in patients aged ",
"15 years or older. The crude admission rate fell from %.1f per 100,000 in %d ",
"to %.1f per 100,000 in %d. %.0f%% of municipality-months had no admission."),
    fmt_date(date_min), fmt_date(date_max), format(n_total, big.mark = ","),
    100 * n_adult / n_total, rate_start, YEAR_START, rate_end, YEAR_END,
    100 * share_zero)
writeLines(acc, file.path(OUTPUT_DIR, paste0(BASE_NAME, "_accompanying_text.txt")))
cat("\n", acc, "\n\nSaved to:", OUTPUT_DIR, "\n")
