# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-06-15
# Title: Supplementary Figure - GFED vs QFED high-exposure (exceedance) days
# ---------------------------------------------------------------------------- #
# Description:
# Head-to-head comparison of the two fire-attributable PM2.5 inventories -
# GFED4.1s (primary exposure) and QFED2.5 (sensitivity, "wildfire" in the run
# scripts) - on HIGH-EXPOSURE DAYS, i.e. the count of days per month/year with
# fire-PM2.5 above 15 / 25 / 35 microg/m^3, across the analytic sample,
# 2003-2023. 25 microg/m^3 is the study's primary exceedance threshold.
#   Panel A: Brazil-wide population-weighted mean days per year above each
#            threshold (15, 25, 35), one line per inventory, over years.
#   Panel B: Paired municipality agreement - mean annual days per year above
#            25 microg/m^3, GFED (x) vs QFED (y), coloured by biome, with the
#            1:1 line and Pearson / Spearman correlations (sqrt axes).
#   Panel C: Population-weighted mean days per year above 25 microg/m^3 by IBGE
#            biome, faceted, one line per inventory, over years.
#
# National and biome aggregates are population-weighted (identical weights for
# both inventories, so the comparison is unbiased). The scatter is unweighted
# (one point per municipality).
# ============================================================================ #

source(here::here("00_config/init.R"))

suppressPackageStartupMessages({
    library(patchwork)
    library(tidyr)
})

# ==============================================================================
# 0. CONFIG
# ==============================================================================
YEAR_START <- 2003
YEAR_END   <- 2023

# Inventory colours: GFED4.1s (primary) = project-wide dark pink COLOR_PRIMARY
# (config.R); QFED2.5 = teal-blue.
INV_LEVELS <- c("GFED", "QFED")
INV_LABELS <- c(GFED = "GFED4.1s (primary)", QFED = "QFED2.5")
INV_COLORS <- c(GFED = COLOR_PRIMARY, QFED = "#1F6F8B")

# Threshold facet labels (primary threshold = 25)
THRESH_LEVELS <- c("days_above_15", "days_above_25", "days_above_35")
THRESH_LABELS <- c(
    days_above_15 = "Days/yr > 15 µg/m³",
    days_above_25 = "Days/yr > 25 µg/m³",
    days_above_35 = "Days/yr > 35 µg/m³"
)

GFED_MUNI_FILE <- file.path(DATA_PROCESSED, "GFED_pm25",
                            "pm25_gfed_municip_monthly.rds")
QFED_MUNI_FILE <- file.path(DATA_PROCESSED, "QFED_pm25",
                            "pm25_qfed_municip_monthly.rds")

panel_file <- file.path(
    DATA_PROCESSED, "panel_regression_data",
    "brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds"
)

# ==============================================================================
# 1. LOAD DATA
# ==============================================================================
panel_df       <- readRDS(panel_file)
analytic_codes <- unique(as.numeric(panel_df$code_municip7))
rm(panel_df)

load_fire <- function(path, inv) {
    d <- as.data.frame(readRDS(path))
    d <- d[d$year >= YEAR_START & d$year <= YEAR_END &
               d$code_municip7 %in% analytic_codes,
           c("code_municip7", "year", "days_above_15",
             "days_above_25", "days_above_35")]
    d$inventory <- inv
    tibble::as_tibble(d)
}
gfed <- load_fire(GFED_MUNI_FILE, "GFED")
qfed <- load_fire(QFED_MUNI_FILE, "QFED")

# Municipality x year exceedance totals (sum of monthly exceedance counts).
muni_year <- bind_rows(gfed, qfed) %>%
    group_by(inventory, code_municip7, year) %>%
    summarise(
        days_above_15 = sum(days_above_15, na.rm = TRUE),
        days_above_25 = sum(days_above_25, na.rm = TRUE),
        days_above_35 = sum(days_above_35, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    mutate(inventory = factor(inventory, levels = INV_LEVELS))

pop_municip <- readRDS(file.path(DATA_PROCESSED, "population_data",
                                 POPULATION_MUNICIP_DATA)) %>%
    transmute(
        code_municip7 = as.numeric(code_municip7),
        year          = as.integer(year),
        population
    )

biome_lookup <- readRDS(file.path(DATA_PROCESSED, "biomes",
                                  "municipality_biome_lookup.rds")) %>%
    transmute(
        code_municip6 = as.numeric(code_municip),
        biome         = factor(biome, levels = BIOME_LEVELS)
    )

muni_year_pop <- muni_year %>%
    left_join(pop_municip, by = c("code_municip7", "year")) %>%
    filter(!is.na(population), population > 0)

# ==============================================================================
# 2. PANEL A - NATIONAL POP-WEIGHTED DAYS/YEAR BY THRESHOLD
# ==============================================================================
nat_year <- muni_year_pop %>%
    group_by(inventory, year) %>%
    summarise(
        across(all_of(THRESH_LEVELS),
               ~ sum(.x * population) / sum(population)),
        .groups = "drop"
    ) %>%
    pivot_longer(all_of(THRESH_LEVELS),
                 names_to = "threshold", values_to = "days") %>%
    mutate(threshold = factor(threshold, levels = THRESH_LEVELS))

# ==============================================================================
# 3. PANEL B - PAIRED MUNICIPALITY SCATTER (mean annual days > 25)
# ==============================================================================
muni_d25 <- muni_year %>%
    group_by(inventory, code_municip7) %>%
    summarise(d25 = mean(days_above_25), .groups = "drop")

paired25 <- muni_d25 %>%
    pivot_wider(names_from = inventory, values_from = d25) %>%
    rename(gfed = GFED, qfed = QFED) %>%
    mutate(code_municip6 = floor(code_municip7 / 10)) %>%
    left_join(biome_lookup, by = "code_municip6") %>%
    filter(!is.na(gfed), !is.na(qfed))

r_pearson  <- cor(paired25$gfed, paired25$qfed)
r_spearman <- cor(paired25$gfed, paired25$qfed, method = "spearman")

# ==============================================================================
# 4. PANEL C - BIOME POP-WEIGHTED DAYS/YEAR > 25
# ==============================================================================
biome_year <- muni_year_pop %>%
    mutate(code_municip6 = floor(code_municip7 / 10)) %>%
    left_join(biome_lookup, by = "code_municip6") %>%
    filter(!is.na(biome)) %>%
    group_by(inventory, biome, year) %>%
    summarise(d25 = sum(days_above_25 * population) / sum(population),
              .groups = "drop")

# ==============================================================================
# 5. SHARED AESTHETICS
# ==============================================================================
year_breaks <- seq(YEAR_START, YEAR_END, by = 4)

theme_cmp <- theme_classic(base_size = 13) +
    theme(
        strip.background = element_rect(fill = "grey95", color = NA),
        strip.text       = element_text(face = "bold", size = 11),
        axis.title       = element_text(size = 13),
        axis.text        = element_text(size = 11),
        panel.grid       = element_blank(),
        axis.line        = element_line(colour = "black"),
        legend.position  = "top",
        legend.title     = element_blank(),
        legend.text      = element_text(size = 12),
        plot.margin      = margin(4, 6, 4, 6)
    )

# ==============================================================================
# 6. PANEL A PLOT - national days/year by threshold
# ==============================================================================
p_national <- ggplot(nat_year,
                     aes(x = year, y = days, color = inventory)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.1) +
    facet_wrap(~ threshold, nrow = 1, scales = "free_y",
               labeller = labeller(threshold = THRESH_LABELS)) +
    scale_color_manual(values = INV_COLORS, labels = INV_LABELS) +
    scale_x_continuous(breaks = year_breaks) +
    scale_y_continuous(limits = c(0, NA),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = "Population-weighted days per year") +
    theme_cmp

# ==============================================================================
# 7. PANEL B PLOT - paired scatter, mean annual days > 25 (sqrt axes)
# ==============================================================================
lim_hi    <- max(c(paired25$gfed, paired25$qfed))
sqrt_brk  <- c(0, 5, 25, 75, 150, 250)
sqrt_brk  <- sqrt_brk[sqrt_brk <= lim_hi * 1.05]

corr_label <- sprintf("Pearson r = %.2f\nSpearman = %.2f",
                      r_pearson, r_spearman)

p_scatter <- ggplot(paired25, aes(x = gfed, y = qfed)) +
    geom_abline(slope = 1, intercept = 0,
                linetype = "dashed", color = "grey25", linewidth = 0.5) +
    geom_point(aes(color = biome), alpha = 0.55, size = 1.1) +
    annotate("text", x = 0, y = lim_hi,
             label = corr_label, hjust = 0, vjust = 1,
             size = 4, color = "grey15") +
    scale_color_manual(values = BIOME_COLORS, drop = FALSE, name = NULL,
                       na.value = "grey70") +
    scale_x_continuous(trans = "sqrt", breaks = sqrt_brk,
                       limits = c(0, lim_hi)) +
    scale_y_continuous(trans = "sqrt", breaks = sqrt_brk,
                       limits = c(0, lim_hi)) +
    coord_fixed() +
    labs(
        x = expression("GFED4.1s mean days/yr >" ~ 25 ~ mu * "g/m"^3),
        y = expression("QFED2.5 mean days/yr >" ~ 25 ~ mu * "g/m"^3)
    ) +
    guides(color = guide_legend(override.aes = list(alpha = 1, size = 2.5))) +
    theme_cmp +
    theme(legend.position = "right",
          legend.text     = element_text(size = 10))

# ==============================================================================
# 8. PANEL C PLOT - per-biome days/year > 25, two inventories
# ==============================================================================
p_biome <- ggplot(biome_year,
                  aes(x = year, y = d25, color = inventory)) +
    geom_line(linewidth = 0.6) +
    facet_wrap(~ biome, ncol = 2, scales = "free_y") +
    scale_color_manual(values = INV_COLORS, labels = INV_LABELS) +
    scale_x_continuous(breaks = year_breaks) +
    scale_y_continuous(limits = c(0, NA),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL,
         y = expression("Population-weighted days/yr >" ~ 25 ~ mu * "g/m"^3)) +
    theme_cmp

# ==============================================================================
# 9. COMPOSITE  (A full width top; B bottom-left, C bottom-right)
# ==============================================================================
layout <- c(
    patchwork::area(t = 1, l = 1, b = 3, r = 8),   # A national threshold facets
    patchwork::area(t = 4, l = 1, b = 9, r = 3),   # B scatter
    patchwork::area(t = 4, l = 4, b = 9, r = 8)    # C biome facets
)

composite <- p_national + p_scatter + p_biome +
    plot_layout(design = layout) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "plain", size = 16))

# ==============================================================================
# 10. SAVE FIGURE + CAPTION + UNDERLYING DATA
# ==============================================================================
base_name  <- "FigS_GFED_QFED_exceedance_comparison"
output_dir <- file.path(FIGURES, "manuscript", "Supplementary", base_name)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(
    plot     = composite,
    filename = file.path(output_dir, paste0(base_name, ".png")),
    width    = 13, height = 12, dpi = FIGURE_DPI, bg = "white"
)
cat("Figure saved to:",
    file.path(output_dir, paste0(base_name, ".png")), "\n")

write.csv(nat_year,
          file.path(output_dir, paste0(base_name, "_national_yearly.csv")),
          row.names = FALSE)
write.csv(biome_year,
          file.path(output_dir, paste0(base_name, "_biome_yearly_above25.csv")),
          row.names = FALSE)
write.csv(
    paired25 %>% select(code_municip7, biome,
                        gfed_mean_days_above_25 = gfed,
                        qfed_mean_days_above_25 = qfed),
    file.path(output_dir, paste0(base_name, "_municip_above25.csv")),
    row.names = FALSE
)
write.csv(
    data.frame(
        statistic = c("n_municipalities", "pearson_r", "spearman_r",
                      "national_mean_days_above25_gfed",
                      "national_mean_days_above25_qfed"),
        value     = c(nrow(paired25), r_pearson, r_spearman,
                      mean(paired25$gfed), mean(paired25$qfed))
    ),
    file.path(output_dir, paste0(base_name, "_scatter_stats.csv")),
    row.names = FALSE
)

# ==============================================================================
# 11. CAPTION
# ==============================================================================
n_muni <- format(length(analytic_codes), big.mark = ",")
caption <- paste0(
"Figure SX. Comparison of high-exposure (exceedance) days from the two fire-",
"emissions inventories used in the study - GFED4.1s (primary exposure) and ",
"QFED2.5 (sensitivity analysis) - across the analytic sample, ",
"Jan 1, 2003 - Dec 31, 2023. High-exposure days are days on which ",
"fire-attributable PM2.5 exceeds a threshold; 25 microg/m^3 is the study's ",
"primary exceedance threshold.\n\n",

"(A) Brazil-wide population-weighted mean number of days per year exceeding ",
"15, 25, and 35 microg/m^3 for each inventory, by calendar year. For each ",
"municipality-year the monthly exceedance-day counts were summed to an annual ",
"total; the national value is the population-weighted average of these annual ",
sprintf("totals across the analytic sample (n = %s municipalities). ", n_muni),
"Weights are annual IBGE municipality population estimates, identical for both ",
"inventories. Y-axes are independent across thresholds (note scales).\n\n",

"(B) Paired municipality-level agreement in the mean annual number of days ",
"above 25 microg/m^3 (averaged over 2003-2023): GFED4.1s (x-axis) vs QFED2.5 ",
"(y-axis); both axes are on a square-root scale. Each point is one ",
"municipality, coloured by IBGE biome. The dashed line is the 1:1 line. ",
sprintf("Across %s municipalities the Pearson correlation is %.2f and the ",
        format(nrow(paired25), big.mark = ","), r_pearson),
sprintf("Spearman rank correlation is %.2f. ", r_spearman),
sprintf("On average a municipality records %.1f days/yr above 25 microg/m^3 ",
        mean(paired25$gfed)),
sprintf("under GFED4.1s versus %.1f under QFED2.5; ", mean(paired25$qfed)),
"the predominance of points above the 1:1 line shows QFED2.5 systematically ",
"assigns more high-exposure days than GFED4.1s, while the high rank ",
"correlation indicates the inventories order municipalities similarly.\n\n",

"(C) Population-weighted mean days per year above 25 microg/m^3 by IBGE biome ",
"(Amazonia, Cerrado, Caatinga, Mata Atlantica, Pampa, Pantanal) for each ",
"inventory, by calendar year. Y-axes are independent across biome panels ",
"(note scales).\n\n",

"Data sources: GFED4.1s and QFED2.5 fire-attributable PM2.5 from Hu et al. ",
"2025 (https://doi.org/10.5194/essd-17-3741-2025; GFED Zenodo ",
"https://doi.org/10.5281/zenodo.15493914, QFED Zenodo ",
"https://doi.org/10.5281/zenodo.15496596); municipality population estimates ",
"from IBGE; biome assignments from IBGE (2019 classification); analytic sample ",
"defined in Figure S1.\n"
)

caption_file <- file.path(output_dir, paste0(base_name, "_caption.txt"))
writeLines(caption, caption_file, useBytes = TRUE)
cat("Caption saved to:", caption_file, "\n")
