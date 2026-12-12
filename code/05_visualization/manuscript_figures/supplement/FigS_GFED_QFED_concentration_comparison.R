# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-06-15
# Title: Supplementary Figure - GFED vs QFED fire-PM2.5 concentration comparison
# ---------------------------------------------------------------------------- #
# Description:
# Head-to-head comparison of the two fire-attributable PM2.5 inventories used in
# the study - GFED4.1s (primary exposure) and QFED2.5 (sensitivity, "wildfire"
# in the run scripts) - on the CONCENTRATIONS themselves, across the analytic
# sample, 2003-2023.
#   Panel A: Brazil-wide monthly mean fire-PM2.5 (population-weighted across
#            analytic-sample municipalities), one line per inventory.
#   Panel B: Paired municipality x month agreement - GFED (x) vs QFED (y)
#            monthly mean fire-PM2.5, hexbin density on log-log axes with the
#            1:1 line and Pearson / Spearman correlations.
#   Panel C: Monthly mean fire-PM2.5 by IBGE biome (population-weighted),
#            faceted, one line per inventory.
#
# National and biome aggregates are population-weighted to give an exposure-
# relevant mean; the weighting is identical for both inventories, so it does
# not bias the comparison. The scatter is unweighted (one point per
# municipality-month).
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

# Inventory aesthetics: GFED4.1s (manuscript primary) in the project-wide dark
# pink COLOR_PRIMARY (config.R, used across the Fig5 PAF / DLNM figures); QFED2.5
# in teal-blue. GFED listed first as the primary exposure.
INV_LEVELS <- c("GFED", "QFED")
INV_LABELS <- c(GFED = "GFED4.1s (primary)", QFED = "QFED2.5")
INV_COLORS <- c(GFED = COLOR_PRIMARY, QFED = "#1F6F8B")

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
# Analytic sample (municipality codes used in the primary TB panel)
panel_df       <- readRDS(panel_file)
analytic_codes <- unique(as.numeric(panel_df$code_municip7))
rm(panel_df)

# Inventory loader: restrict to analytic sample + study window, keep the
# concentration columns only, tag the inventory.
load_fire <- function(path, inv) {
    d <- as.data.frame(readRDS(path))
    d <- d[d$year >= YEAR_START & d$year <= YEAR_END &
               d$code_municip7 %in% analytic_codes,
           c("code_municip7", "date_month", "year", "avg_pm25")]
    d$inventory <- inv
    tibble::as_tibble(d)
}
gfed <- load_fire(GFED_MUNI_FILE, "GFED")
qfed <- load_fire(QFED_MUNI_FILE, "QFED")

fire_long <- bind_rows(gfed, qfed) %>%
    mutate(inventory = factor(inventory, levels = INV_LEVELS))

# Population (annual municipality estimates) for exposure-relevant weighting.
# Keyed on 7-digit code to match the fire files. NA-population muni-years are
# dropped (these are newly-created municipalities without an IBGE estimate).
pop_municip <- readRDS(file.path(DATA_PROCESSED, "population_data",
                                 POPULATION_MUNICIP_DATA)) %>%
    transmute(
        code_municip7 = as.numeric(code_municip7),
        year          = as.integer(year),
        population
    )

# Biome lookup keyed on 6-digit code; derive it from the 7-digit fire code.
biome_lookup <- readRDS(file.path(DATA_PROCESSED, "biomes",
                                  "municipality_biome_lookup.rds")) %>%
    transmute(
        code_municip6 = as.numeric(code_municip),
        biome         = factor(biome, levels = BIOME_LEVELS)
    )

# ==============================================================================
# 2. PANEL A - NATIONAL POPULATION-WEIGHTED MONTHLY MEAN
# ==============================================================================
nat_monthly <- fire_long %>%
    left_join(pop_municip, by = c("code_municip7", "year")) %>%
    filter(!is.na(avg_pm25), !is.na(population), population > 0) %>%
    group_by(inventory, date_month) %>%
    summarise(avg_pm25 = sum(avg_pm25 * population) / sum(population),
              .groups = "drop")

# ==============================================================================
# 3. PANEL B - PAIRED MUNICIPALITY x MONTH SCATTER
# ==============================================================================
paired <- gfed %>%
    select(code_municip7, date_month, gfed = avg_pm25) %>%
    inner_join(
        qfed %>% select(code_municip7, date_month, qfed = avg_pm25),
        by = c("code_municip7", "date_month")
    ) %>%
    filter(is.finite(gfed), is.finite(qfed), gfed > 0, qfed > 0)

r_pearson  <- cor(paired$gfed, paired$qfed)
r_spearman <- cor(paired$gfed, paired$qfed, method = "spearman")

# ==============================================================================
# 4. PANEL C - BIOME POPULATION-WEIGHTED MONTHLY MEAN
# ==============================================================================
biome_monthly <- fire_long %>%
    mutate(code_municip6 = floor(code_municip7 / 10)) %>%
    left_join(pop_municip,  by = c("code_municip7", "year")) %>%
    left_join(biome_lookup, by = "code_municip6") %>%
    filter(!is.na(avg_pm25), !is.na(population), population > 0,
           !is.na(biome)) %>%
    group_by(inventory, biome, date_month) %>%
    summarise(avg_pm25 = sum(avg_pm25 * population) / sum(population),
              .groups = "drop")

# ==============================================================================
# 5. SHARED AESTHETICS
# ==============================================================================
year_breaks <- seq(YEAR_START, YEAR_END, by = 4)
date_breaks <- as.Date(paste0(year_breaks, "-01-01"))

y_lab <- expression("Monthly mean fire " * PM[2.5] ~ "(" * mu * "g/m"^3 * ")")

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
# 6. PANEL A PLOT
# ==============================================================================
p_national <- ggplot(nat_monthly,
                     aes(x = date_month, y = avg_pm25, color = inventory)) +
    geom_line(linewidth = 0.6) +
    scale_color_manual(values = INV_COLORS, labels = INV_LABELS) +
    scale_x_date(breaks = date_breaks, labels = year_breaks,
                 expand = expansion(mult = 0.01)) +
    scale_y_continuous(limits = c(0, NA),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = y_lab) +
    theme_cmp

# ==============================================================================
# 7. PANEL B PLOT (log-log hexbin, 1:1 line)
# ==============================================================================
# Axes are floored at 0.05 microg/m^3: a small fraction of municipality-months
# have near-zero monthly means in one inventory (down to ~1e-8) which, on a log
# scale, would stretch the axes across ~10 empty decades and squeeze the
# informative cloud into a corner. Correlations (Section 3) use ALL positive
# pairs; only the hexbin display is floored.
lim_lo  <- 0.05
lim_hi  <- ceiling(max(c(paired$gfed, paired$qfed)) / 10) * 10
log_brk <- c(0.1, 1, 10, 100)

paired_hex <- paired %>% filter(gfed >= lim_lo, qfed >= lim_lo)
n_floored  <- nrow(paired) - nrow(paired_hex)

corr_label <- sprintf("Pearson r = %.2f\nSpearman = %.2f",
                      r_pearson, r_spearman)

p_scatter <- ggplot(paired_hex, aes(x = gfed, y = qfed)) +
    geom_hex(bins = 70) +
    geom_abline(slope = 1, intercept = 0,
                linetype = "dashed", color = "grey25", linewidth = 0.5) +
    annotate("text", x = lim_lo, y = lim_hi,
             label = corr_label, hjust = 0, vjust = 1,
             size = 4, color = "grey15") +
    scale_fill_viridis_c(trans = "log10", name = "Count",
                         labels = scales::label_number(big.mark = ",")) +
    scale_x_log10(limits = c(lim_lo, lim_hi), breaks = log_brk) +
    scale_y_log10(limits = c(lim_lo, lim_hi), breaks = log_brk) +
    coord_fixed() +
    labs(
        x = expression("GFED4.1s monthly mean fire " * PM[2.5] ~
                            "(" * mu * "g/m"^3 * ")"),
        y = expression("QFED2.5 monthly mean fire " * PM[2.5] ~
                            "(" * mu * "g/m"^3 * ")")
    ) +
    theme_cmp +
    theme(legend.position = "right",
          legend.title    = element_text(size = 11),
          legend.key.height = unit(1.1, "cm"))

# ==============================================================================
# 8. PANEL C PLOT (per-biome time series, two inventories)
# ==============================================================================
p_biome <- ggplot(biome_monthly,
                  aes(x = date_month, y = avg_pm25, color = inventory)) +
    geom_line(linewidth = 0.5) +
    facet_wrap(~ biome, ncol = 3, scales = "free_y") +
    scale_color_manual(values = INV_COLORS, labels = INV_LABELS) +
    scale_x_date(breaks = date_breaks, labels = year_breaks,
                 expand = expansion(mult = 0.01)) +
    scale_y_continuous(limits = c(0, NA),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = y_lab) +
    theme_cmp

# ==============================================================================
# 9. COMPOSITE  (A | B  on top, C full width below)
# ==============================================================================
layout <- c(
    patchwork::area(t = 1, l = 1, b = 3, r = 4),   # A national TS
    patchwork::area(t = 1, l = 5, b = 3, r = 8),   # B scatter
    patchwork::area(t = 4, l = 1, b = 8, r = 8)    # C biome facets
)

composite <- p_national + p_scatter + p_biome +
    plot_layout(design = layout) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "plain", size = 16))

# ==============================================================================
# 10. SAVE FIGURE + CAPTION + UNDERLYING DATA
# ==============================================================================
base_name  <- "FigS_GFED_QFED_concentration_comparison"
output_dir <- file.path(FIGURES, "manuscript", "Supplementary", base_name)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(
    plot     = composite,
    filename = file.path(output_dir, paste0(base_name, ".png")),
    width    = 14, height = 13, dpi = FIGURE_DPI, bg = "white"
)
cat("Figure saved to:",
    file.path(output_dir, paste0(base_name, ".png")), "\n")

# Underlying series
write.csv(nat_monthly,
          file.path(output_dir, paste0(base_name, "_national_monthly.csv")),
          row.names = FALSE)
write.csv(biome_monthly,
          file.path(output_dir, paste0(base_name, "_biome_monthly.csv")),
          row.names = FALSE)
write.csv(
    data.frame(
        statistic = c("n_paired_municipality_months", "pearson_r", "spearman_r"),
        value     = c(nrow(paired), r_pearson, r_spearman)
    ),
    file.path(output_dir, paste0(base_name, "_scatter_stats.csv")),
    row.names = FALSE
)

# ==============================================================================
# 11. CAPTION
# ==============================================================================
n_muni <- format(length(analytic_codes), big.mark = ",")
caption <- paste0(
"Figure SX. Comparison of fire-attributable PM2.5 concentrations from the two ",
"fire-emissions inventories used in the study - GFED4.1s (primary exposure) ",
"and QFED2.5 (sensitivity analysis) - across the analytic sample, ",
"Jan 1, 2003 - Dec 31, 2023.\n\n",

"(A) Brazil-wide monthly mean fire-PM2.5 (microg/m^3) for each inventory, ",
"computed as the population-weighted average of municipality monthly means ",
sprintf("across the analytic sample (n = %s municipalities). ", n_muni),
"Weights are annual IBGE municipality population estimates and are identical ",
"for both inventories.\n\n",

"(B) Paired agreement between the inventories at the municipality-month level: ",
"each cell shades the number of municipality-months (log scale) at a given ",
"combination of GFED4.1s (x-axis) and QFED2.5 (y-axis) monthly mean fire-PM2.5; ",
"both axes are on a log scale. The dashed line is the 1:1 line. ",
sprintf("Across %s paired municipality-months, the Pearson correlation is ",
        format(nrow(paired), big.mark = ",")),
sprintf("%.2f and the Spearman rank correlation is %.2f. ",
        r_pearson, r_spearman),
"Mass above the 1:1 line indicates QFED2.5 tends to assign higher fire-PM2.5 ",
"than GFED4.1s for the same municipality-month. Correlations are computed over ",
"all municipality-months with a positive monthly mean in both inventories; ",
sprintf("for display the axes are floored at 0.05 microg/m^3 (%s of %s ",
        format(n_floored, big.mark = ","),
        format(nrow(paired), big.mark = ",")),
"municipality-months fall below this floor in one inventory and are omitted ",
"from the hexbin only).\n\n",

"(C) Monthly mean fire-PM2.5 by IBGE biome (Amazonia, Cerrado, Caatinga, Mata ",
"Atlantica, Pampa, Pantanal) for each inventory, computed as the population-",
"weighted average of municipality monthly means across analytic-sample ",
"municipalities assigned to each biome. Y-axes are independent across biome ",
"panels (note scales).\n\n",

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
