# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - biome-specific exposure contrasts
# ---------------------------------------------------------------------------- #
# Description:
#   Supplement figure for Reviewer 4, comment 3: is the uniform 14-day contrast
#   appropriate in biomes where 14 high-exposure days in a month are rare?
#   The biome-stratified estimates of main Fig. 3C,D (per +14 high-exposure
#   days) are re-expressed for a contrast taken from each biome group's own
#   exposure distribution: the difference between the 95th and 25th percentiles
#   of the monthly number of high-exposure days among municipality-months with
#   at least one such day. The model is linear in the day-count, so this is an
#   exact rescaling of the saved biome fit (no refit):
#       rr_contrast = rr^(contrast_days / SCALE_PER).
#   The main figure keeps the uniform 14-day contrast.
#
#     (A) Empirical cumulative distribution of monthly high-exposure days among
#         exposed municipality-months, by biome group; points mark P25 and P95,
#         the dashed line the uniform 14-day contrast.
#     (B) Average monthly effect by biome group for the uniform 14-day contrast
#         (open) and the biome-specific contrast (filled), 80%/95% CI.
#     (C) Lag-response curves by biome group for the biome-specific contrast.
#
# Inputs (override before sourcing if needed):
#   BIOME_RUN_DIR -- biome-stratified run (cumulative_effects.rds,
#                    lag_response_pm25_*.rds, fit_metadata.rds)
#   GFED municipality-month exposure file + municipality biome lookup
# Outputs (OUTPUT_DIR; default
#          FIGURES/manuscript/Supplementary/FigS_biome_specific_contrast):
#   FigS_biome_specific_contrast.{pdf,png}
#   FigS_biome_specific_contrast_effects.csv
#   FigS_biome_specific_contrast_lag_response.csv
#   FigS_biome_specific_contrast_caption.txt           (results-free)
#   FigS_biome_specific_contrast_accompanying_text.txt (with numbers)
# ============================================================================ #

source(here::here("00_config/init.R"))
library(patchwork)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

if (!exists("BIOME_RUN_DIR")) {
  BIOME_RUN_DIR <- file.path(
    PANEL_RESULTS, "biome_stratified",
    "20261123_183230_GFED_fire_biome_biome_exceed25_penalized_k8_lag1_24_merged3_nono2_phaseFE"
  )
}
if (!exists("EXPOSURE_YEARS")) EXPOSURE_YEARS <- c(2003, 2023)
if (!exists("P_LOW"))          P_LOW          <- 0.25
if (!exists("P_HIGH"))         P_HIGH         <- 0.95
if (!exists("OUTPUT_DIR"))     OUTPUT_DIR     <- file.path(
  FIGURES, "manuscript", "Supplementary", "FigS_biome_specific_contrast")

results_dir <- file.path(BIOME_RUN_DIR, "results")
stopifnot(dir.exists(results_dir))
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

fit_meta     <- readRDS(file.path(results_dir, "fit_metadata.rds"))
GROUP_LEVELS <- fit_meta$GROUP_LEVELS
region_clean <- fit_meta$region_clean
SCALE_PER    <- fit_meta$SCALE_PER
THRESHOLD    <- fit_meta$THRESHOLD
MIN_LAG      <- fit_meta$MIN_LAG
MAX_LAG      <- fit_meta$MAX_LAG
n_lags       <- length(fit_meta$lags)
stopifnot(identical(fit_meta$PM25_SOURCE, "GFED_fire"))

GROUP_COLORS <- fit_meta$GROUP_COLORS
if (is.null(GROUP_COLORS)) {
  GROUP_COLORS <- vapply(GROUP_LEVELS, function(gl) {
    if (gl %in% names(BIOME_COLORS)) return(BIOME_COLORS[[gl]])
    first <- trimws(strsplit(gl, "\\+")[[1]][1])
    if (first %in% names(BIOME_COLORS)) return(BIOME_COLORS[[first]])
    "grey50"
  }, character(1))
  names(GROUP_COLORS) <- GROUP_LEVELS
}

# ==============================================================================
# EXPOSURE DISTRIBUTION BY BIOME GROUP (exposed municipality-months)
# ==============================================================================
expo <- readRDS(file.path(DATA_PROCESSED, "GFED_pm25",
                          "fire_pm25_monthly_municipality.rds")) %>%
  filter(year >= EXPOSURE_YEARS[1], year <= EXPOSURE_YEARS[2]) %>%
  transmute(
    code_municip = as.numeric(substr(as.character(code_muni), 1, 6)),
    exceed_days  = .data[[paste0("fire_exceed_", THRESHOLD)]]
  ) %>%
  inner_join(
    readRDS(file.path(DATA_PROCESSED, "biomes",
                      "municipality_biome_lookup.rds")) %>%
      mutate(code_municip = as.numeric(as.character(code_municip))) %>%
      select(code_municip, biome),
    by = "code_municip")

# Map the six biomes onto the fitted (merged) groups via the group labels.
for (gl in GROUP_LEVELS) {
  for (part in trimws(strsplit(gl, "\\+")[[1]])) {
    expo$biome[expo$biome == part] <- gl
  }
}
stopifnot(all(expo$biome %in% GROUP_LEVELS))
n_ge_ref_total <- sum(expo$exceed_days >= SCALE_PER)

contrast_df <- expo %>%
  group_by(group = biome) %>%
  summarise(
    n_muni_months      = n(),
    n_exposed_months   = sum(exceed_days > 0),
    p_low_days         = unname(quantile(exceed_days[exceed_days > 0], P_LOW)),
    p_high_days        = unname(quantile(exceed_days[exceed_days > 0], P_HIGH)),
    n_ge_ref           = sum(exceed_days >= SCALE_PER),
    pct_exposed_ge_ref = 100 * mean(exceed_days[exceed_days > 0] >= SCALE_PER),
    .groups = "drop"
  ) %>%
  mutate(contrast_days = p_high_days - p_low_days,
         rescale       = contrast_days / SCALE_PER)
contrast_df <- contrast_df[match(GROUP_LEVELS, contrast_df$group), ]
cat("Biome-specific contrasts (exposed municipality-months):\n")
print(as.data.frame(contrast_df))

# ECDF of monthly high-exposure days among exposed municipality-months.
ecdf_df <- expo %>%
  filter(exceed_days > 0) %>%
  count(group = biome, exceed_days) %>%
  group_by(group) %>%
  arrange(exceed_days, .by_group = TRUE) %>%
  mutate(cum_pct = 100 * cumsum(n) / sum(n)) %>%
  ungroup() %>%
  mutate(group = factor(group, levels = GROUP_LEVELS))
rm(expo)

ecdf_marks <- contrast_df %>%
  select(group, p_low_days, p_high_days) %>%
  tidyr::pivot_longer(c(p_low_days, p_high_days), values_to = "exceed_days") %>%
  rowwise() %>%
  mutate(cum_pct = {
    d <- ecdf_df[ecdf_df$group == group & ecdf_df$exceed_days <= exceed_days, ]
    max(d$cum_pct)
  }) %>%
  ungroup() %>%
  mutate(group = factor(group, levels = GROUP_LEVELS))

# ==============================================================================
# EFFECTS: uniform contrast vs biome-specific contrast (rescaled, no refit)
# ==============================================================================
cum_eff <- readRDS(file.path(results_dir, "cumulative_effects.rds")) %>%
  filter(pollutant == "PM2.5")
stopifnot(all(c("beta", "se") %in% names(cum_eff)),
          setequal(cum_eff$group, GROUP_LEVELS))

avg_pct <- function(beta, se, f, z = 0) (exp((beta + z * se) * f / n_lags) - 1) * 100
z95 <- qnorm(0.975)
z80 <- qnorm(0.90)

label_ref <- sprintf("Uniform contrast (+%g days)", SCALE_PER)
label_own <- "Biome-specific contrast"

effects_df <- bind_rows(
  cum_eff %>% mutate(contrast = label_ref, contrast_days = SCALE_PER),
  cum_eff %>% mutate(contrast = label_own,
                     contrast_days = contrast_df$contrast_days[
                       match(group, contrast_df$group)])
) %>%
  mutate(
    f       = contrast_days / SCALE_PER,
    avg     = avg_pct(beta, se, f),
    avg_lo  = avg_pct(beta, se, f, -z95),
    avg_hi  = avg_pct(beta, se, f,  z95),
    avg_lo80 = avg_pct(beta, se, f, -z80),
    avg_hi80 = avg_pct(beta, se, f,  z80),
    contrast = factor(contrast, levels = c(label_ref, label_own))
  )

lag_df <- bind_rows(lapply(seq_along(GROUP_LEVELS), function(i) {
  f <- contrast_df$rescale[i]
  readRDS(file.path(results_dir,
                    paste0("lag_response_pm25_", region_clean[i], ".rds"))) %>%
    transmute(
      group            = GROUP_LEVELS[i],
      contrast_days    = contrast_df$contrast_days[i],
      lag,
      pct_change       = ((1 + pct_change       / 100)^f - 1) * 100,
      pct_change_lower = ((1 + pct_change_lower / 100)^f - 1) * 100,
      pct_change_upper = ((1 + pct_change_upper / 100)^f - 1) * 100
    )
})) %>%
  mutate(group = factor(group, levels = GROUP_LEVELS))

# ==============================================================================
# SHARED THEME (project style: white bg, no grid, black panel border, plain text)
# ==============================================================================
theme_fig <- theme_template() +
  theme(
    panel.background  = element_rect(fill = "white", color = NA),
    plot.background   = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid        = element_blank(),
    panel.border      = element_rect(fill = NA, color = "black", linewidth = 0.5),
    axis.line         = element_blank(),
    axis.title        = element_text(size = 13, face = "plain"),
    axis.text         = element_text(size = 12, face = "plain"),
    legend.title      = element_blank(),
    legend.text       = element_text(size = 11)
  )

# ==============================================================================
# PANEL A - ECDF of monthly high-exposure days (exposed municipality-months)
# ==============================================================================
p_ecdf <- ggplot(ecdf_df, aes(x = exceed_days, y = cum_pct, color = group)) +
  geom_vline(xintercept = SCALE_PER, linetype = "dashed", color = "gray40") +
  geom_step(linewidth = 0.9) +
  geom_point(data = ecdf_marks, shape = 21, fill = "white", size = 2.8,
             stroke = 1.1) +
  scale_color_manual(values = GROUP_COLORS) +
  scale_x_continuous(breaks = c(1, 7, 14, 21, 28), limits = c(1, 31)) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(
    x = "High-exposure days in the month",
    y = "Cumulative % of municipality-months\nwith at least one high-exposure day"
  ) +
  theme_fig +
  theme(
    legend.position      = c(0.98, 0.03),
    legend.justification = c(1, 0),
    legend.key.height    = unit(0.45, "cm")
  )

# ==============================================================================
# PANEL B - average monthly effect: uniform vs biome-specific contrast
# ==============================================================================
forest_labels <- setNames(
  sprintf("%s\n(+%g days)", GROUP_LEVELS, contrast_df$contrast_days),
  GROUP_LEVELS)
effects_df$group_lab <- factor(forest_labels[effects_df$group],
                               levels = rev(forest_labels))
forest_colors <- setNames(GROUP_COLORS[GROUP_LEVELS], forest_labels)
DODGE <- position_dodge(width = 0.55)

p_forest <- ggplot(effects_df,
                   aes(x = avg, y = group_lab, color = group_lab,
                       shape = contrast, group = contrast)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbar(aes(xmin = avg_lo, xmax = avg_hi), position = DODGE,
                width = 0.16, linewidth = 0.6, orientation = "y") +
  geom_linerange(aes(xmin = avg_lo80, xmax = avg_hi80), position = DODGE,
                 linewidth = 1.8) +
  geom_point(position = DODGE, size = 3.2, fill = "white", stroke = 1.0) +
  scale_color_manual(values = forest_colors, guide = "none") +
  scale_shape_manual(values = setNames(c(21, 16), c(label_ref, label_own)),
                     guide = guide_legend(reverse = TRUE,
                                          override.aes = list(color = "black"))) +
  labs(x = "Avg monthly % change in TB notification rate", y = NULL) +
  theme_fig +
  theme(
    axis.text.y           = element_text(size = 11),
    legend.position       = "bottom",
    legend.background     = element_blank(),
    legend.box.background = element_blank()
  )

# ==============================================================================
# PANEL C - lag-response curves for the biome-specific contrast
# ==============================================================================
facet_labels <- setNames(
  sprintf("%s (+%g days)", GROUP_LEVELS, contrast_df$contrast_days),
  GROUP_LEVELS)

p_lag <- ggplot(lag_df, aes(x = lag)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper,
                  fill = group), alpha = 0.15) +
  geom_line(aes(y = pct_change, color = group), linewidth = 1.0) +
  geom_point(aes(y = pct_change, color = group), size = 1.3) +
  scale_color_manual(values = GROUP_COLORS, guide = "none") +
  scale_fill_manual(values = GROUP_COLORS, guide = "none") +
  scale_x_continuous(breaks = seq(MIN_LAG, MAX_LAG, by = 4)) +
  facet_wrap(~ group, nrow = 1, scales = "free_y",
             labeller = as_labeller(facet_labels)) +
  labs(
    x = "Lag (months)",
    y = "% change in TB notification rate\nfor the biome-specific contrast"
  ) +
  theme_fig +
  theme(
    strip.background = element_rect(fill = "gray95", color = "black",
                                    linewidth = 0.4),
    strip.text       = element_text(face = "plain", size = 11),
    panel.spacing    = unit(0.6, "lines")
  )

# ==============================================================================
# COMPOSE + SAVE (plain non-bold panel tags; no in-plot titles)
# ==============================================================================
composite <- (p_ecdf | p_forest) / p_lag +
  plot_layout(heights = c(1.15, 1)) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      plot.tag        = element_text(face = "plain", size = 14),
      plot.background = element_rect(fill = "white", color = NA)
    )
  )

pdf_path <- file.path(OUTPUT_DIR, "FigS_biome_specific_contrast.pdf")
png_path <- file.path(OUTPUT_DIR, "FigS_biome_specific_contrast.png")
ggsave(pdf_path, composite, width = 14, height = 9.5, device = cairo_pdf, bg = "white")
ggsave(png_path, composite, width = 14, height = 9.5, dpi = 300, bg = "white")

# ==============================================================================
# CSV OUTPUTS
# ==============================================================================
effects_csv <- effects_df %>%
  left_join(contrast_df %>%
              select(group, n_exposed_months, p_low_days, p_high_days,
                     pct_exposed_ge_ref),
            by = "group") %>%
  transmute(group, contrast = as.character(contrast), contrast_days,
            p_low_days, p_high_days, n_exposed_months,
            pct_exposed_ge_ref = round(pct_exposed_ge_ref, 2),
            avg_pct = round(avg, 2),
            ci95_lo = round(avg_lo, 2), ci95_hi = round(avg_hi, 2),
            ci80_lo = round(avg_lo80, 2), ci80_hi = round(avg_hi80, 2))
csv_path <- file.path(OUTPUT_DIR, "FigS_biome_specific_contrast_effects.csv")
write.csv(effects_csv, csv_path, row.names = FALSE)

lag_csv_path <- file.path(OUTPUT_DIR, "FigS_biome_specific_contrast_lag_response.csv")
write.csv(lag_df %>% mutate(across(starts_with("pct_change"), ~ round(.x, 3))),
          lag_csv_path, row.names = FALSE)

# ==============================================================================
# CAPTION (results-free)
# ==============================================================================
caption <- paste0(
  "Supplementary Fig. X. Biome-specific exposure contrasts for the association ",
  "between wildfire-related PM2.5 and TB notification rates, Jan 1, 2005 - ",
  "Dec 31, 2023. (A) Empirical cumulative distribution of the monthly number ",
  "of high-exposure days (days with wildfire-related PM2.5 above ", THRESHOLD,
  " µg/m³) among municipality-months with at least one such day, by biome ",
  "group (exposure period Jan 1, 2003 - Dec 31, 2023). Open points mark the ",
  "25th and 95th percentiles of each biome group; the dashed vertical line ",
  "marks the uniform contrast of ", SCALE_PER, " high-exposure days used in ",
  "the main analysis. (B) Average monthly percent change in TB notification ",
  "rate by biome group, for the uniform contrast of ", SCALE_PER, " additional ",
  "high-exposure days (open circles, as in main Fig. 3C) and for the ",
  "biome-specific contrast (filled circles), defined as the difference ",
  "between the 95th and 25th percentiles shown in (A) and given in ",
  "parentheses next to each biome group. Points are the geometric mean of ",
  "lag-specific rate ratios across lags ", MIN_LAG, "-", MAX_LAG, " months, ",
  "expressed as percent change; thick bars are 80% and thin bars 95% ",
  "confidence intervals from Conley spatial HAC standard errors (300 km ",
  "cutoff). (C) Lag-response curves by biome group for the biome-specific ",
  "contrast; lines are point estimates and shaded bands pointwise 95% ",
  "confidence intervals. All estimates come from the biome-stratified model ",
  "of main Fig. 3C,D. Because the number of high-exposure days enters the ",
  "model linearly, the biome-specific estimates are a rescaling of the same ",
  "fit. Dashed lines at zero indicate no effect."
)
caption_path <- file.path(OUTPUT_DIR, "FigS_biome_specific_contrast_caption.txt")
writeLines(caption, caption_path)

# ==============================================================================
# ACCOMPANYING TEXT (with numbers)
# ==============================================================================
fmt_eff <- function(g, lab) {
  r <- effects_df[effects_df$group == g & effects_df$contrast == lab, ]
  sprintf("%+.1f%% (95%% CI %+.1f to %+.1f)", r$avg, r$avg_lo, r$avg_hi)
}
pct_ge_ref_top3 <- 100 * sum(contrast_df$n_ge_ref[contrast_df$pct_exposed_ge_ref >= 5]) /
  n_ge_ref_total

acc <- c(
  paste0(
    "Supplementary analysis: biome-specific exposure contrasts. Effect ",
    "estimates in the main analysis are reported per ", SCALE_PER, " additional ",
    "high-exposure days in all biome groups. Months with that many ",
    "high-exposure days were not equally common in every biome. Among ",
    "municipality-months with at least one high-exposure day, the proportion with ",
    SCALE_PER, " or more was ",
    paste(sprintf("%.1f%% in %s", contrast_df$pct_exposed_ge_ref, contrast_df$group),
          collapse = ", "),
    ". Biome groups in which this proportion was at least 5% contained ",
    sprintf("%.0f%%", pct_ge_ref_top3), " of all municipality-months with ",
    SCALE_PER, " or more high-exposure days."
  ),
  "",
  paste0(
    "We therefore re-expressed the biome-stratified estimates for a contrast ",
    "taken from each biome group's own exposure distribution: the difference ",
    "between the 95th and 25th percentiles of the monthly number of ",
    "high-exposure days among municipality-months with at least one such day. ",
    "This contrast was ",
    paste(sprintf("%g days in %s (%g to %g)", contrast_df$contrast_days,
                  contrast_df$group, contrast_df$p_low_days,
                  contrast_df$p_high_days), collapse = ", "),
    ". Because the number of high-exposure days enters the model linearly, ",
    "these estimates are a rescaling of the same fit."
  ),
  "",
  paste0(
    "Results. For the biome-specific contrast, the average monthly effect was ",
    paste(sprintf("%s in %s", vapply(GROUP_LEVELS, fmt_eff, character(1),
                                     lab = label_own), GROUP_LEVELS),
          collapse = ", "),
    ". Per ", SCALE_PER, " additional high-exposure days, the estimates were ",
    paste(sprintf("%s in %s", vapply(GROUP_LEVELS, fmt_eff, character(1),
                                     lab = label_ref), GROUP_LEVELS),
          collapse = ", "),
    "."
  )
)
acc_path <- file.path(OUTPUT_DIR, "FigS_biome_specific_contrast_accompanying_text.txt")
writeLines(acc, acc_path)

cat("\nFig S (biome-specific contrast) saved:\n")
cat(paste(c(pdf_path, png_path, csv_path, lag_csv_path, caption_path, acc_path),
          collapse = "\n"), "\n")
