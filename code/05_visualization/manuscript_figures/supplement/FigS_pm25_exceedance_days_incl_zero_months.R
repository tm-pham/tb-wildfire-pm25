# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - high-exposure days by biome, including months without exposure
# ---------------------------------------------------------------------------- #
# Description:
#   Companion to main Fig. 2B (reviewer comment R3-7b). Main Fig. 2B shows how
#   the high-exposure DAYS of each biome are distributed, which leaves out
#   municipality-months without any high-exposure day. This figure shows how
#   often high exposure occurs at all, and how much accumulates over the study
#   period.
#
#     (A) Share of ALL municipality-months in each category of high-exposure
#         days (0, 1-5, 6-10, 11-20, >=21), by biome. Same categories as main
#         Fig. 2B plus the zero category.
#     (B) Cumulative number of high-exposure days per municipality over the
#         study period, by biome (boxplots; one value per municipality).
#
# Inputs (same as main Fig. 2B):
#   data/processed/GFED_pm25/fire_pm25_monthly_municipality.rds (fire_exceed_25)
#   data/processed/biomes/municipality_biome_lookup.rds
# Outputs (FIGURES/manuscript/Supplementary/FigS_pm25_exceedance_days_incl_zero_months/):
#   FigS_pm25_exceedance_days_incl_zero_months.png
#   ..._data_months.csv, ..._data_cumulative.csv
#   ..._caption.txt (results-free), ..._accompanying_text.txt (numbers)
# ============================================================================ #

source(here::here("00_config/init.R"))
suppressPackageStartupMessages({
  library(patchwork)
  library(colorspace)
})

BASE_NAME  <- "FigS_pm25_exceedance_days_incl_zero_months"
OUTPUT_DIR <- file.path(FIGURES, "manuscript", "Supplementary", BASE_NAME)
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

YEAR_START <- 2003
YEAR_END   <- 2023
THRESHOLD  <- 25
ZERO_COLOR <- "grey85"

# Categories: main Fig. 2B bins plus zero
bin_breaks <- c(0, 1, 6, 11, 21, Inf)
bin_labels <- c("0", "1-5", "6-10", "11-20", "≥21")

# ==============================================================================
# DATA
# ==============================================================================
pm <- readRDS(file.path(DATA_PROCESSED, "GFED_pm25", "fire_pm25_monthly_municipality.rds")) %>%
  mutate(code_municip = as.numeric(substr(as.character(code_muni), 1, 6)),
         year = as.integer(year)) %>%
  filter(year >= YEAR_START, year <= YEAR_END) %>%
  rename(exceed_days = all_of(paste0("fire_exceed_", THRESHOLD))) %>%
  select(code_municip, year, month, exceed_days)

biome_lookup <- readRDS(file.path(DATA_PROCESSED, "biomes", "municipality_biome_lookup.rds")) %>%
  mutate(code_municip = as.numeric(code_municip))

pm <- pm %>%
  left_join(biome_lookup, by = "code_municip") %>%
  filter(!is.na(biome), !is.na(exceed_days)) %>%
  mutate(biome = factor(biome, levels = BIOME_LEVELS))

n_years <- YEAR_END - YEAR_START + 1

# --- (A) share of all municipality-months per category ---------------------------
months_df <- pm %>%
  mutate(bin = cut(exceed_days, breaks = bin_breaks, labels = bin_labels,
                   right = FALSE, include.lowest = TRUE)) %>%
  count(biome, bin, name = "n_muni_months", .drop = FALSE) %>%
  group_by(biome) %>%
  mutate(share = n_muni_months / sum(n_muni_months)) %>%
  ungroup()

# Same per-biome intensity ramp as main Fig. 2B for the non-zero categories
make_biome_seq <- function(base, n = length(bin_labels) - 1) {
  colorRampPalette(c(lighten(base, 0.78), base, darken(base, 0.20)))(n)
}
BIN_COLORS <- unlist(lapply(BIOME_LEVELS, function(b) {
  setNames(c(ZERO_COLOR, make_biome_seq(BIOME_COLORS[[b]])), paste(b, bin_labels, sep = "|"))
}))
months_df$biome_bin <- paste(months_df$biome, months_df$bin, sep = "|")
months_df$label <- ifelse(months_df$n_muni_months == 0, "0%",
                   ifelse(months_df$share < 0.0005, "<0.1%",
                          sprintf("%.1f%%", 100 * months_df$share)))

# --- (B) cumulative high-exposure days per municipality --------------------------
cum_df <- pm %>%
  group_by(biome, code_municip) %>%
  summarise(cum_days = sum(exceed_days), n_months = dplyr::n(), .groups = "drop")

# ==============================================================================
# PANELS
# ==============================================================================
theme_fig <- theme_classic(base_size = 12) +
  theme(strip.background = element_blank(),
        strip.text       = element_text(face = "bold"),
        panel.grid       = element_blank(),
        axis.line        = element_line(colour = "black"),
        plot.background  = element_rect(fill = "white", color = NA))

p_months <- ggplot(months_df, aes(x = bin, y = share, fill = biome_bin)) +
  geom_col(width = 0.7, color = "black") +
  geom_text(aes(label = label), vjust = -0.4, size = 3, color = "grey20") +
  facet_wrap(~ biome, nrow = 2, axes = "all_x") +
  scale_fill_manual(values = BIN_COLORS, guide = "none") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1),
                     expand = expansion(mult = c(0, 0.1))) +
  labs(x = sprintf("High-exposure days in the municipality-month (PM2.5 > %d µg/m³)", THRESHOLD),
       y = "Proportion of all municipality-months in the biome") +
  theme_fig

y_breaks <- c(0, 10, 30, 100, 300, 1000, 3000)
p_cum <- ggplot(cum_df, aes(x = biome, y = cum_days, fill = biome)) +
  geom_boxplot(width = 0.6, outlier.size = 0.5, outlier.alpha = 0.4, color = "black",
               linewidth = 0.4) +
  scale_fill_manual(values = BIOME_COLORS, guide = "none") +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 5, base = 10),
                     breaks = y_breaks, labels = scales::comma) +
  labs(x = NULL,
       y = sprintf("Cumulative high-exposure days per municipality,\n%d-%d", YEAR_START, YEAR_END)) +
  theme_fig +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

composite <- p_months + p_cum +
  plot_layout(widths = c(2.4, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "plain", size = 14))

png_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, ".png"))
ggsave(png_path, composite, width = 14, height = 6.5, dpi = FIGURE_DPI, bg = "white")

# ==============================================================================
# DATA CSVs
# ==============================================================================
csv_months <- file.path(OUTPUT_DIR, paste0(BASE_NAME, "_data_months.csv"))
write.csv(months_df %>% transmute(biome, bin = as.character(bin), n_muni_months,
                                  share_pct = round(100 * share, 2)),
          csv_months, row.names = FALSE)

cum_summary <- cum_df %>%
  group_by(biome) %>%
  summarise(n_municipalities   = dplyr::n(),
            never_exposed_pct  = round(100 * mean(cum_days == 0), 1),
            median_cum_days    = median(cum_days),
            q25_cum_days       = quantile(cum_days, 0.25),
            q75_cum_days       = quantile(cum_days, 0.75),
            max_cum_days       = max(cum_days),
            mean_days_per_year = round(mean(cum_days) / n_years, 2),
            .groups = "drop")
csv_cum <- file.path(OUTPUT_DIR, paste0(BASE_NAME, "_data_cumulative.csv"))
write.csv(cum_summary, csv_cum, row.names = FALSE)

# ==============================================================================
# CAPTION (results-free) + ACCOMPANYING TEXT
# ==============================================================================
caption <- paste0(
  "Supplementary Fig. X. Frequency and cumulative duration of high wildfire-related ",
  "PM2.5 exposure by biome, Jan 1, ", YEAR_START, " - Dec 31, ", YEAR_END, ". ",
  "(A) Percentage of all municipality-months in each biome by number of high-exposure ",
  "days (days with wildfire-related PM2.5 above ", THRESHOLD, " µg/m³) in the month. ",
  "Unlike main Fig. 2B, months without a high-exposure day are included (grey bars), ",
  "and the denominator is all municipality-months in the biome, so the bars sum to ",
  "100% within a biome. (B) Cumulative number of high-exposure days per municipality ",
  "over the study period, by biome. Each box summarizes one value per municipality: ",
  "the centre line is the median, the box the interquartile range, the whiskers extend ",
  "to the most extreme value within 1.5 times the interquartile range, and points are ",
  "municipalities beyond the whiskers. The y-axis is on a pseudo-logarithmic scale that ",
  "includes zero."
)
caption_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, "_caption.txt"))
writeLines(caption, caption_path)

exposed <- months_df %>% group_by(biome) %>%
  summarise(any_pct = 100 * sum(share[bin != "0"]), .groups = "drop")
acc <- c(
  "Share of municipality-months with at least one high-exposure day, by biome:",
  paste0("  ", sprintf("%s %.1f%%", exposed$biome, exposed$any_pct), collapse = "\n"),
  "Cumulative high-exposure days per municipality over the study period, median (IQR); share never exposed; mean days per year:",
  paste0("  ", sprintf("%s: %g (%g-%g); %.1f%% never exposed; %.2f days/year",
                       cum_summary$biome, cum_summary$median_cum_days, cum_summary$q25_cum_days,
                       cum_summary$q75_cum_days, cum_summary$never_exposed_pct,
                       cum_summary$mean_days_per_year), collapse = "\n")
)
acc_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, "_accompanying_text.txt"))
writeLines(acc, acc_path)
cat(acc, sep = "\n")
cat("\nSaved:\n  ", paste(c(png_path, csv_months, csv_cum, caption_path, acc_path), collapse = "\n  "), "\n")
