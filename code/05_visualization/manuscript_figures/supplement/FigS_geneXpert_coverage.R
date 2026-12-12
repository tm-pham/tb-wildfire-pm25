# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-05-19
# Title: Supplementary Figure S5 - GeneXpert (rapid molecular test) coverage
#        among notified TB cases, Brazil overall and by state, 2003-2023
# ---------------------------------------------------------------------------- #
# Description:
# Annual GeneXpert / TMR-TB coverage across the analytic sample of Brazilian
# municipalities, 2003-2023. Coverage is defined as the share of notified TB
# cases (SINAN, TEST_MOLEC variable) for which a rapid molecular test result
# was recorded - i.e. TEST_MOLEC in {Detectable - sensitive, Detectable -
# resistant, Not detectable, Inconclusive}. Cases coded "Not performed" or
# missing are treated as not covered.
#   (A) Brazil overall: case-weighted national coverage (sum of cases with a
#       result divided by sum of notified cases each year).
#   (B) By state: small-multiple time series, one panel per state.
# ============================================================================ #

source(here::here("00_config/init.R"))

suppressPackageStartupMessages({
    library(patchwork)
})

# ==============================================================================
# 0. CONFIG
# ==============================================================================
PM25_SOURCE <- "GFED_fire"

panel_file <- file.path(
    DATA_PROCESSED, "panel_regression_data",
    "brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds"
)

genexpert_file <- file.path(
    DATA_PROCESSED, "diagnostic_test",
    "TB_data_prop_geneXpert_per_muni_year.rds"
)

YEAR_START <- 2003
YEAR_END   <- 2023

BRAZIL_FILL    <- "grey80"
BRAZIL_OUTLINE <- "black"
STATE_COLOR    <- "#1F78B4"

# ==============================================================================
# 1. LOAD DATA
# ==============================================================================
panel_df <- readRDS(panel_file)
analytic_codes <- unique(as.numeric(panel_df$code_municip))

genexpert_muni <- readRDS(genexpert_file) %>%
    mutate(
        code_municip = as.numeric(code_municip),
        year         = as.integer(year)
    ) %>%
    filter(year >= YEAR_START, year <= YEAR_END) %>%
    filter(code_municip %in% analytic_codes) %>%
    mutate(code_state = as.numeric(code_municip) %/% 10000) %>%
    left_join(state_table, by = "code_state")

n_munis <- length(unique(genexpert_muni$code_municip))
cat(sprintf("Analytic sample: %d municipalities, %d-%d\n",
            n_munis, YEAR_START, YEAR_END))

# ==============================================================================
# 2. AGGREGATIONS (case-weighted within each scope, per year)
# ==============================================================================
brazil_ts <- genexpert_muni %>%
    group_by(year) %>%
    summarise(
        count_geneXpert = sum(count_geneXpert, na.rm = TRUE),
        total_counts    = sum(total_counts,    na.rm = TRUE),
        .groups         = "drop"
    ) %>%
    mutate(coverage = ifelse(total_counts > 0,
                             count_geneXpert / total_counts, NA_real_))

state_ts <- genexpert_muni %>%
    group_by(code_state, abbrev_state, name_state, year) %>%
    summarise(
        count_geneXpert = sum(count_geneXpert, na.rm = TRUE),
        total_counts    = sum(total_counts,    na.rm = TRUE),
        .groups         = "drop"
    ) %>%
    mutate(coverage = ifelse(total_counts > 0,
                             count_geneXpert / total_counts, NA_real_)) %>%
    mutate(name_state = factor(name_state,
                               levels = sort(unique(name_state))))

# ==============================================================================
# 3. PLOT HELPERS
# ==============================================================================
year_breaks <- seq(YEAR_START, YEAR_END, by = 4)

theme_cov <- function() {
    theme_classic(base_size = 16) +
        theme(
            panel.grid          = element_blank(),
            axis.line           = element_line(colour = "black"),
            axis.title          = element_text(size = 16),
            axis.title.y        = element_text(size = 14,
                                               margin = margin(r = 8)),
            axis.text           = element_text(size = 14),
            strip.background    = element_blank(),
            strip.text          = element_text(face = "bold", size = 14),
            # Panel tags (A, B) are set as plot titles: plain, not bold.
            plot.title          = element_text(face = "plain", size = 22,
                                               hjust = 0,
                                               margin = margin(t = 8,
                                                               b = 24)),
            plot.title.position = "plot",
            plot.margin         = margin(12, 12, 6, 12)
        )
}

y_lab <- "GeneXpert coverage\n(% of notified TB cases)"

# ---- Panel A: Brazil overall -------------------------------------------------
p_brazil <- ggplot(brazil_ts, aes(x = year, y = coverage)) +
    geom_col(fill = BRAZIL_FILL, color = BRAZIL_OUTLINE, linewidth = 0.4,
             width = 0.8) +
    scale_x_continuous(breaks = year_breaks,
                       expand = expansion(mult = 0.02)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       limits = c(0, NA),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(title = "A", x = NULL, y = y_lab) +
    theme_cov()

# ---- Panel B: By state -------------------------------------------------------
p_states <- ggplot(state_ts, aes(x = year, y = coverage)) +
    geom_col(fill = STATE_COLOR, color = "black", linewidth = 0.2,
             width = 0.8) +
    facet_wrap(~ name_state, ncol = 7, axes = "all_x") +
    scale_x_continuous(breaks = year_breaks[c(1, 3, 5)],
                       expand = expansion(mult = 0.02)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       limits = c(0, NA),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(title = "B", x = NULL, y = y_lab) +
    theme_cov() +
    theme(axis.text.x = element_text(size = 12),
          axis.text.y = element_text(size = 12),
          strip.text  = element_text(face = "bold", size = 13))

# ==============================================================================
# 4. COMPOSITE
# ==============================================================================
composite <- p_brazil / p_states +
    plot_layout(heights = c(1, 2))

# ==============================================================================
# 5. SAVE FIGURE + UNDERLYING DATA + CAPTION
# ==============================================================================
base_name <- "FigS_geneXpert_coverage"

output_dir <- file.path(FIGURES, "manuscript", "Supplementary", base_name)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(
    plot     = composite,
    filename = file.path(output_dir, paste0(base_name, ".png")),
    width    = 15, height = 12, dpi = FIGURE_DPI, bg = "white"
)
cat("Figure saved to:",
    file.path(output_dir, paste0(base_name, ".png")), "\n")

write.csv(brazil_ts,
          file.path(output_dir, paste0(base_name, "_brazil.csv")),
          row.names = FALSE)
write.csv(state_ts,
          file.path(output_dir, paste0(base_name, "_state.csv")),
          row.names = FALSE)

caption <- paste0(
"Figure S5. Annual GeneXpert (rapid molecular test) coverage among notified ",
"TB cases across the analytic sample of Brazilian municipalities, ",
YEAR_START, "-", YEAR_END, ".\n\n",

"Coverage is the proportion of notified TB cases (SINAN, TEST_MOLEC variable) for ",
"which a rapid molecular test result was recorded - i.e. TEST_MOLEC coded as ",
"\"Detectable - sensitive to rifampicin\", \"Detectable - resistant to ",
"rifampicin\", \"Not detectable\", or \"Inconclusive\". Cases with TEST_MOLEC ",
"coded \"Not performed\" or missing are treated as not covered. Aggregation ",
"is case-weighted (sum of cases with a recorded result divided by sum of ",
"notified cases within each year-scope), not an unweighted mean of ",
"municipality-level proportions.\n\n",

"(A) Brazil overall - national case-weighted coverage across all ",
sprintf("%d ", n_munis),
"sampled municipalities, by calendar year.\n\n",

"(B) One small multiple per state, showing the case-weighted coverage across ",
"municipalities in that state.\n\n",

"GeneXpert (Xpert MTB/RIF) was rolled out in the Brazilian public TB ",
"diagnostic network from 2014 onward, which is reflected in the rise in ",
"coverage from that point. The analytic sample is the same as in Figure S1.\n"
)

caption_file <- file.path(output_dir, paste0(base_name, "_caption.txt"))
writeLines(caption, caption_file, useBytes = TRUE)
cat("Caption saved to:", caption_file, "\n")
