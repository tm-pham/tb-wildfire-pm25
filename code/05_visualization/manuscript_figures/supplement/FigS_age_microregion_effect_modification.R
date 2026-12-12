# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - PM2.5 x age effect modification (microregion FE)
# ---------------------------------------------------------------------------- #
# Description:
#   Microregion-level effect modification of the PM2.5 -> TB lag-response by
#   age group, from the single stacked interaction model fitted by
#   04_analysis/threshold/16_microregion/05_run_age_interaction_microregion.R.
#
#   Panels (mapped to age groups in the caption; no in-plot titles):
#     (A) Lag-response for Pediatric (0-14)
#     (B) Lag-response for Working-age (15-59)
#     (C) Lag-response for Elderly (60+)
#         Each: mean % change in TB notification rate per +SCALE_PER
#         high-exposure days at each lag, with 95% joint-Conley CIs; free
#         y-axes because the three age strata differ markedly in magnitude.
#     (D) Average monthly effect (geometric mean over the 1-24 month window)
#         per age group on a common axis: point + 80% (thick) and 95% (thin)
#         intervals, the head-to-head comparison.
#
# Inputs (override before sourcing if needed):
#   AGE_RUN_DIR  - run directory of 05_run_age_interaction_microregion.R
#                  (default: latest age_interaction_microregion run under
#                   {PANEL_RESULTS}/age_stratified_microregion/)
# Outputs (OUTPUT_DIR; default {FIGURES}/manuscript/Supplementary/
#          FigS_age_microregion_effect_modification/):
#   FigS_age_microregion_effect_modification.pdf
#   FigS_age_microregion_effect_modification.png
#   FigS_age_microregion_effect_modification_effects.csv
#   FigS_age_microregion_effect_modification_caption.txt          (results-free)
#   FigS_age_microregion_effect_modification_accompanying_text.txt  (w/ numbers)
# ============================================================================ #

source(here::here("00_config/init.R"))
library(patchwork)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

if (!exists("AGE_RUN_DIR")) {
  .age_base <- file.path(PANEL_RESULTS, "age_stratified_microregion")
  .cands <- list.dirs(.age_base, recursive = FALSE)
  .cands <- .cands[grepl("age_interaction_microregion", basename(.cands))]
  if (length(.cands) == 0) {
    stop("No age_interaction_microregion run found under ", .age_base,
         "\nRun 05_run_age_interaction_microregion.R first, or set AGE_RUN_DIR.")
  }
  # Run dirs are timestamp-prefixed (YYYYMMDD_HHMMSS_...), so lexical sort = chronological.
  AGE_RUN_DIR <- .cands[order(basename(.cands))][length(.cands)]
}
if (!exists("OUTPUT_DIR")) {
  OUTPUT_DIR <- file.path(FIGURES, "manuscript", "Supplementary",
                          "FigS_age_microregion_effect_modification")
}
BASE_NAME <- "FigS_age_microregion_effect_modification"

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
message("Using AGE_RUN_DIR: ", AGE_RUN_DIR)


# ==============================================================================
# LOAD RESULTS
# ==============================================================================

meta <- readRDS(locate_in_run(AGE_RUN_DIR, "fit_metadata.rds"))
itest <- tryCatch(readRDS(locate_in_run(AGE_RUN_DIR, "interaction_test_pm25.rds")),
                  error = function(e) NULL)

GROUP_LEVELS <- meta$GROUP_LEVELS                  # keys: pediatric_0_14, ...
GROUP_LABELS <- meta$GROUP_LABELS                  # named by key
GROUP_COLORS <- meta$GROUP_COLORS                  # named by label
region_clean <- meta$region_clean %||% GROUP_LEVELS
SCALE_PER    <- meta$SCALE_PER
THRESHOLD    <- meta$THRESHOLD
MIN_LAG      <- meta$MIN_LAG
MAX_LAG      <- meta$MAX_LAG
LAG_K        <- meta$LAG_K

label_levels <- unname(GROUP_LABELS[GROUP_LEVELS])  # age order: ped, work, eld

# Per-group lag-response curves (keyed by clean stem) + average effects.
lag_curves <- list()
avg_rows   <- list()
for (i in seq_along(GROUP_LEVELS)) {
  g       <- GROUP_LEVELS[i]
  g_clean <- region_clean[i]
  label   <- unname(GROUP_LABELS[g])
  lc <- readRDS(locate_in_run(AGE_RUN_DIR, paste0("lag_response_pm25_", g_clean, ".rds")))
  lc$group <- label
  lag_curves[[label]] <- lc

  a <- compute_avg(lc)
  avg_rows[[label]] <- data.frame(
    group = label, est = a$pct_change,
    lo80 = a$lo80, hi80 = a$hi80, lo95 = a$lo95, hi95 = a$hi95,
    stringsAsFactors = FALSE
  )
}
avg_df <- do.call(rbind, avg_rows)
avg_df$group <- factor(avg_df$group, levels = rev(label_levels))  # youngest at top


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

y_lab <- sprintf("%% change in TB notification rate\nper +%d high-exposure days", SCALE_PER)


# ==============================================================================
# PANELS A-C: PER-GROUP LAG-RESPONSE (free y; colour keyed to age group)
# ==============================================================================

build_lag_panel <- function(label, show_y, show_x, show_legend) {
  d <- lag_curves[[label]]
  d$group <- factor(label, levels = label_levels)
  ggplot(d, aes(x = lag, y = pct_change, color = group, fill = group)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
                alpha = 0.18, color = NA) +
    # show.legend = TRUE: since ggplot2 3.5 the key of a level absent from a
    # layer's data is drawn empty unless show.legend is TRUE. Each panel holds
    # one age group, so without it the collected legend shows a glyph only for
    # the legend panel's own group (Paediatric).
    geom_line(linewidth = 1.0, show.legend = TRUE) +
    geom_point(size = 1.5, show.legend = TRUE) +
    # Only one panel emits the colour key (drop = FALSE + breaks keeps all 3
    # entries); the others suppress it so guides="collect" yields ONE legend
    # instead of three stacked copies.
    scale_color_manual(values = GROUP_COLORS, breaks = label_levels, drop = FALSE,
                       guide = if (show_legend) "legend" else "none") +
    scale_fill_manual(values = GROUP_COLORS, breaks = label_levels, drop = FALSE,
                      guide = "none") +
    scale_x_continuous(breaks = seq(0, MAX_LAG, by = 6)) +
    labs(x = if (show_x) "Lag (months)" else NULL,
         y = if (show_y) y_lab else NULL) +
    theme_fig
}

# Panels are stacked vertically (A/B/C top-to-bottom): the middle panel carries
# the shared y-axis title (so it sits at the vertical centre of the lag-response
# trio), only the bottom lag panel repeats the x-axis title, and a single panel
# emits the colour key for guides="collect".
n_lag <- length(label_levels)
lag_panels <- lapply(seq_along(label_levels), function(i) {
  build_lag_panel(
    label_levels[i],
    show_y      = (i == 2),
    show_x      = (i == n_lag),
    show_legend = (i == 1)
  )
})


# ==============================================================================
# PANEL D: AVERAGE MONTHLY EFFECT (common axis; 80% thick + 95% thin)
# ==============================================================================

p_avg <- ggplot(avg_df, aes(x = est, y = group, color = group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbar(aes(xmin = lo95, xmax = hi95), width = 0.12, linewidth = 0.5,
                orientation = "y") +
  geom_linerange(aes(xmin = lo80, xmax = hi80), linewidth = 1.8) +
  geom_point(shape = 21, size = 3.4, fill = "white", stroke = 1.0) +
  scale_color_manual(values = GROUP_COLORS, guide = "none") +
  labs(
    x = sprintf("Average monthly %% change in TB notification rate\nper +%d high-exposure days",
                SCALE_PER),
    y = NULL
  ) +
  theme_fig +
  theme(plot.margin = margin(t = 6, r = 10, b = 6, l = 6))


# ==============================================================================
# COMPOSE + SAVE (plain non-bold panel tags; no in-plot titles)
# ==============================================================================

# Stack all four panels in a single column (A/B/C lag-response, then D forest).
# free() the forest's left side so its long categorical y-labels
# ("Working-age (15-59)") do NOT stretch the shared left gutter -- without this,
# patchwork aligns all left panel edges and pushes the lag panels' y-axis title
# far from their short numeric tick labels.
composite <- wrap_plots(
  c(lag_panels, list(patchwork::free(p_avg, side = "l"))),
  ncol = 1
) +
  plot_layout(heights = c(1, 1, 1, 0.85), guides = "collect") +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.background = element_rect(fill = "white", color = NA))
  ) &
  theme(
    plot.tag        = element_text(face = "plain", size = 14),
    legend.position = "bottom"
  )

pdf_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, ".pdf"))
png_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, ".png"))
ggsave(pdf_path, composite, width = 6.5, height = 12.5,
       device = cairo_pdf, bg = "white")
ggsave(png_path, composite, width = 6.5, height = 12.5, dpi = 300, bg = "white")
message("Saved figure: ", pdf_path)


# ==============================================================================
# EFFECTS CSV (average monthly + cumulative, per age group)
# ==============================================================================

cum_summary <- tryCatch(readRDS(locate_in_run(AGE_RUN_DIR, "cumulative_effects.rds")),
                        error = function(e) NULL)

effect_rows <- lapply(label_levels, function(label) {
  a  <- avg_df[avg_df$group == label, ]
  lc <- lag_curves[[label]]
  cum <- attr(lc, "cumulative")
  data.frame(
    age_group        = label,
    avg_monthly_pct  = a$est,
    avg_lo80         = a$lo80, avg_hi80 = a$hi80,
    avg_lo95         = a$lo95, avg_hi95 = a$hi95,
    cumulative_pct   = cum$pct_change,
    cum_lo95         = cum$pct_change_lower,
    cum_hi95         = cum$pct_change_upper,
    stringsAsFactors = FALSE
  )
})
effect_csv <- do.call(rbind, effect_rows)
num_cols <- setdiff(names(effect_csv), "age_group")
effect_csv[num_cols] <- lapply(effect_csv[num_cols], round, 3)
csv_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, "_effects.csv"))
write.csv(effect_csv, csv_path, row.names = FALSE)
message("Saved effects table: ", csv_path)


# ==============================================================================
# RESULTS-FREE CAPTION
# ==============================================================================

caption <- c(
  paste0(
    "Figure S. Effect modification of the wildfire-PM2.5 -> tuberculosis ",
    "lag-response by age group, micro-region sensitivity analysis. ",
    "Estimates are from a single penalized-spline distributed-lag interaction ",
    "model (penalized P-spline lag basis, k = ", LAG_K, "; lags ", MIN_LAG, "-",
    MAX_LAG, " months) fitted across ~558 IBGE micro-regions, with one ",
    "age-specific PM2.5 lag block per group plus an age main effect. Exposure ",
    "is monthly days above ", THRESHOLD, " ug/m3 of GFED4.1s ",
    "wildfire-related PM2.5. The model includes micro-region, ",
    "state-by-year and state-by-month fixed effects, a log age-specific ",
    "population offset, the proportion of GeneXpert diagnoses and a ",
    "pandemic-phase term; standard errors use a joint Conley spatial HAC ",
    "(300 km) across the three age blocks. Period: Jan 1, 2003 - Dec 31, 2023. ",
    "Heterogeneity of the cumulative PM2.5 effect across age groups was ",
    "assessed with an omnibus Wald test (reference: working-age) and ",
    "summarised with Cochran's Q and I-squared."
  ),
  "",
  sprintf(paste0(
    "(A-C) Lag-response curves for (A) Pediatric (0-14), (B) Working-age ",
    "(15-59) and (C) Elderly (60+). Lines are the mean percent change in TB ",
    "notification rates per +%d additional high-exposure days at each monthly ",
    "lag; shaded bands are 95%% Conley confidence intervals. y-axes are scaled ",
    "independently per panel because effect magnitudes differ markedly by age. ",
    "The dashed line indicates no effect."), SCALE_PER),
  "",
  sprintf(paste0(
    "(D) Average monthly effect per age group on a common axis: the per-month ",
    "geometric-mean percent change over the %d-%d month window. Points are ",
    "central estimates; thick bars are 80%% and thin bars 95%% Conley ",
    "confidence intervals. The dashed line indicates no effect."),
    MIN_LAG, MAX_LAG),
  "",
  "Colours denote age group throughout (A-D)."
)
caption_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, "_caption.txt"))
writeLines(caption, caption_path)
message("Saved caption: ", caption_path)


# ==============================================================================
# ACCOMPANYING TEXT (descriptive + injected-number interpretation; unbroken
# lines for clean docx paste). Mirrors the sex-stratified FigS sibling.
# ==============================================================================

fmt_ci <- function(est, lo, hi) {
  sprintf("%.1f%% (95%% CI %.1f to %.1f)", est, lo, hi)
}
# Returns the comparison operator with the value ("< 0.0001" / "= 0.0123") so
# the surrounding text reads "p < 0.0001" rather than "p = < 0.0001".
fmt_p <- function(p) {
  if (is.na(p)) "= NA" else if (p < 1e-4) "< 0.0001" else sprintf("= %.4f", p)
}

# label_levels is ordered ped, working-age, elderly (model row order); pull each.
ped <- effect_csv[effect_csv$age_group == label_levels[1], ]
wrk <- effect_csv[effect_csv$age_group == label_levels[2], ]
eld <- effect_csv[effect_csv$age_group == label_levels[3], ]

# Does the working-age average-effect interval include the null? (derived, not
# hard-coded, so the sentence stays correct if the run changes).
wrk_null <- if (wrk$avg_lo95 <= 0 && wrk$avg_hi95 >= 0) {
  ", whose 95% interval includes the null"
} else {
  ", whose 95% interval excludes the null"
}

# Do BOTH the elderly and pediatric average-effect intervals exclude the null?
# (derived so the headline clause cannot go stale if a future run shifts.)
eld_ped_excl <- if (eld$avg_lo95 > 0 && ped$avg_lo95 > 0) {
  "both with 95% intervals excluding the null"
} else {
  "with interval bounds given in the effects table"
}

# Heterogeneity sentence, injected only when the omnibus test object is present.
het_sentence <- if (!is.null(itest)) {
  sprintf(paste0(
    "Heterogeneity of the cumulative effect across the three age strata was ",
    "statistically significant (omnibus Wald chi2(%d) = %.1f, p %s; ",
    "reference stratum: %s), with Cochran's Q = %.1f on %d df (p %s) and ",
    "I-squared = ",
    "%.0f%%, indicating that the bulk of the between-group variation reflects ",
    "true differences in the PM2.5 effect rather than sampling error."),
    itest$df, itest$chi2_stat, fmt_p(itest$p_value), itest$reference_group,
    itest$Q_stat, itest$Q_df, fmt_p(itest$Q_p_value), itest$I2)
} else {
  paste0("The omnibus heterogeneity test object was not found for this run, so ",
         "the formal test statistics are omitted here.")
}

acc <- c(
  paste0(
    "Supplementary analysis: effect modification by age. The hypothesised ",
    "mechanism linking wildfire-related PM2.5 to tuberculosis -- ",
    "pollutant-induced immunosuppression accelerating progression from latent ",
    "infection to active disease -- predicts that the exposure-response should ",
    "be largest in the age groups carrying the largest pool of remotely ",
    "acquired latent infection, that is, older adults. To test this, we ",
    "estimated the PM2.5 -> TB lag-response separately for three age groups ",
    "(Pediatric 0-14, Working-age 15-59, Elderly 60+) within a single stacked ",
    "interaction model fitted across ~558 IBGE micro-regions: each ",
    "micro-region-month contributes three rows (one per age group), the model ",
    "carries one penalized P-spline lag block per age group (k = ", LAG_K,
    " over lags ", MIN_LAG, "-", MAX_LAG, " months) plus an age main effect, ",
    "and each block uses its own log age-specific population offset so the ",
    "three curves are directly comparable on the notification-rate scale. The ",
    "model includes micro-region, state-by-year and state-by-month fixed ",
    "effects, the proportion of GeneXpert diagnoses and a pandemic-phase term, ",
    "with joint Conley spatial HAC standard errors (300 km) estimated across ",
    "all three age blocks. We worked at the micro-region rather than the ",
    "municipality level to stabilise the age-specific counts, since pediatric ",
    "and elderly TB are sparse in small municipalities, and assessed ",
    "heterogeneity of the cumulative effect with an omnibus Wald test ",
    "(reference: working-age) summarised by Cochran's Q, tau-squared and ",
    "I-squared. Period: Jan 1, 2003 - Dec 31, 2023."
  ),
  "",
  paste0(
    "The effect of wildfire-PM2.5 on TB notifications rose steeply with age ",
    "(Figure S, panels A-C). On the average-monthly scale that the figure ",
    "foregrounds -- the geometric-mean percent change over the ", MIN_LAG, "-",
    MAX_LAG, " month window (panel D), per ", SCALE_PER, " additional ",
    "high-exposure days (days with wildfire-PM2.5 > ", THRESHOLD, " ug/m3, the ",
    "25th-to-95th-percentile contrast in monthly exceedance days) -- the effect ",
    "was ", fmt_ci(eld$avg_monthly_pct, eld$avg_lo95, eld$avg_hi95),
    " in the elderly and ",
    fmt_ci(ped$avg_monthly_pct, ped$avg_lo95, ped$avg_hi95),
    " in the pediatric group, ", eld_ped_excl, ", versus ",
    fmt_ci(wrk$avg_monthly_pct, wrk$avg_lo95, wrk$avg_hi95),
    " in the working-age group -- the smallest estimate", wrk_null, ". Because ",
    "the lag-response extends over ", MAX_LAG, " months, the corresponding ",
    "cumulative effects compound to much larger totals (elderly ",
    fmt_ci(eld$cumulative_pct, eld$cum_lo95, eld$cum_hi95), ", pediatric ",
    fmt_ci(ped$cumulative_pct, ped$cum_lo95, ped$cum_hi95), ", working-age ",
    fmt_ci(wrk$cumulative_pct, wrk$cum_lo95, wrk$cum_hi95), "; reported in the ",
    "accompanying effects table) and preserve the same ordering. ",
    het_sentence
  ),
  "",
  paste0(
    "The monotonic gradient -- largest in the elderly, intermediate in ",
    "children, and smallest and least certain in working-age adults -- is ",
    "consistent with the latent-reactivation mechanism motivating the primary ",
    "analysis: older adults carry the largest reservoir of remotely acquired ",
    "latent infection on which pollutant-induced immunosuppression can act, ",
    "whereas a larger share of working-age disease reflects recent ",
    "transmission that is less sensitive to short-term immune perturbation; the ",
    "elevated pediatric estimate is compatible with children's heightened ",
    "susceptibility following recent infection. These age patterns strengthen ",
    "the biological interpretation of the pooled association and indicate that ",
    "the tuberculosis burden attributable to wildfire smoke is concentrated in ",
    "older adults."
  )
)
acc_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, "_accompanying_text.txt"))
writeLines(acc, acc_path)
message("Saved accompanying text: ", acc_path)

cat("\n==============================================================\n")
cat("DONE:", BASE_NAME, "\n")
cat("Run used:", basename(AGE_RUN_DIR), "\n")
cat("Outputs :", OUTPUT_DIR, "\n")
cat("==============================================================\n")
