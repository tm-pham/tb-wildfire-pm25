# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - local fire activity (fire vs smoke) sensitivity
# ---------------------------------------------------------------------------- #
# Description:
#   Supplement figure testing whether the headline penalized-DLM PM2.5 -> TB
#   lag-response reflects smoke itself or the non-smoke consequences of fire in
#   the municipality (livelihood, food supply; Reviewer 3, comment 1; Editor).
#   The sensitivity model is the IDENTICAL Stage B specification with local fire
#   activity (Global Fire Atlas, log(1 + % of municipality area burned)) ADDED
#   as a 1-24 month natural-spline distributed-lag cross-basis (df=3).
#
#     (A) Overlaid lag-response curves (main vs local-fire-adjusted), per +14
#         high-exposure days, with Conley 95% CIs.
#     (B) Average monthly effect for each model (point + 80%/95% CI).
#     (C) Posterior peak-lag month distribution for each model (half-boxplot +
#         jitter beside it).
#
#   Baseline = the 2026-10-25 k=8 Stage B run (panel version 2), fitted on the same panel
#   as the fire add-on, so the two fits differ only by the local fire term.
#
# Inputs (override before sourcing if needed):
#   MAIN_RUN_DIR  -- headline Stage B run (lag_response_stageB.rds)
#   FIRE_RUN_DIR  -- local-fire add-on run (lag_response_pm25_fire_addon.rds);
#                    defaults to the most recent burned-area ("firearea") run
#                    under spline_dlm_threshold_penalized_local_fire
# Outputs (OUTPUT_DIR; default FIGURES/manuscript/Supplementary/FigS_local_fire):
#   FigS_local_fire_sensitivity.{pdf,png}
#   FigS_local_fire_sensitivity_effects.csv
#   FigS_local_fire_sensitivity_peak_lag.csv
#   FigS_local_fire_sensitivity_caption.txt          (results-free)
#   FigS_local_fire_sensitivity_accompanying_text.txt (with numbers)
# ============================================================================ #

source(here::here("00_config/init.R"))
library(patchwork)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

if (!exists("MAIN_RUN_DIR")) {
  MAIN_RUN_DIR <- file.path(
    PANEL_RESULTS, "spline_dlm_threshold_penalized",
    "20261122_210802_GFED_fire_penalized_poisson_exceed25_k8_lag1_24_feSY_SM_phaseFE"
  )
}
if (!exists("FIRE_RUN_DIR")) {
  base <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_local_fire")
  runs <- list.dirs(base, recursive = FALSE)
  runs <- runs[grepl("firearea", basename(runs)) &
               file.exists(file.path(runs, "results", "lag_response_pm25_fire_addon.rds"))]
  if (length(runs) == 0) stop("No completed burned-area fire run directories found under ", base)
  FIRE_RUN_DIR <- runs[which.max(file.info(runs)$mtime)]   # most recent
}
if (!exists("MAIN_RESPONSE")) MAIN_RESPONSE <- "lag_response_stageB.rds"
if (!exists("FIRE_RESPONSE"))  FIRE_RESPONSE <- "lag_response_pm25_fire_addon.rds"
if (!exists("SCALE_PER"))     SCALE_PER     <- 14
if (!exists("THRESHOLD"))     THRESHOLD     <- 25
if (!exists("MIN_LAG"))       MIN_LAG       <- 1
if (!exists("MAX_LAG"))       MAX_LAG       <- 24
if (!exists("CONLEY_CUTOFF")) CONLEY_CUTOFF <- 300
# Peak-lag posterior simulation (defaults match Fig3_threshold_comparison.R so
# the main-analysis peak-lag distribution here is identical to Fig 3's).
if (!exists("N_SIM"))            N_SIM            <- 10000
if (!exists("SEED"))             SEED             <- 42
if (!exists("PEAK_SEARCH_LAGS")) PEAK_SEARCH_LAGS <- c(3, 22)   # interior argmax
if (!exists("PEAK_PROMINENCE_RATIO")) PEAK_PROMINENCE_RATIO <- 1.0
if (!exists("OUTPUT_DIR"))    OUTPUT_DIR    <- file.path(FIGURES, "manuscript",
                                                         "Supplementary",
                                                         "FigS_local_fire")

MAIN_LABEL <- "Main analysis"
FIRE_LABEL <- "Local fire adjusted"
MODEL_LEVELS <- c(MAIN_LABEL, FIRE_LABEL)
MODEL_COLORS <- setNames(c(COLOR_PRIMARY, COLOR_HIGHLIGHT), MODEL_LEVELS)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# LOAD LAG-RESPONSES
# ==============================================================================

lc_main <- readRDS(locate_in_run(MAIN_RUN_DIR, MAIN_RESPONSE))
lc_fire <- readRDS(locate_in_run(FIRE_RUN_DIR, FIRE_RESPONSE))

# Both must be on the same per-month exposure contrast for the overlay to be
# meaningful. scale_per is stored as an attribute by extract_lag_response_bam().
sp_main <- attr(lc_main, "scale_per"); sp_fire <- attr(lc_fire, "scale_per")
if (!is.null(sp_main) && !is.null(sp_fire) && !isTRUE(all.equal(sp_main, sp_fire))) {
  stop(sprintf("scale_per mismatch: main=%s, fire=%s -- curves are not comparable.",
               sp_main, sp_fire))
}

cum_main <- attr(lc_main, "cumulative")
cum_fire <- attr(lc_fire, "cumulative")
avg_main <- compute_avg(lc_main, ci_levels = c(0.80, 0.95))  # pct_change, lo80/hi80, lo95/hi95
avg_fire <- compute_avg(lc_fire, ci_levels = c(0.80, 0.95))

pk_main <- lc_main$lag[which.max(lc_main$pct_change)]
pk_fire <- lc_fire$lag[which.max(lc_fire$pct_change)]

cat(sprintf("Main       : cumulative %+.1f%% [%+.1f, %+.1f], peak lag %d\n",
            cum_main$pct_change, cum_main$pct_change_lower, cum_main$pct_change_upper, pk_main))
cat(sprintf("Fire-adj.  : cumulative %+.1f%% [%+.1f, %+.1f], peak lag %d\n",
            cum_fire$pct_change, cum_fire$pct_change_lower, cum_fire$pct_change_upper, pk_fire))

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
# PANEL A - overlaid lag-response curves
# ==============================================================================
curve_df <- rbind(
  transform(lc_main[, c("lag", "pct_change", "pct_change_lower", "pct_change_upper")],
            model = MAIN_LABEL),
  transform(lc_fire[, c("lag", "pct_change", "pct_change_lower", "pct_change_upper")],
            model = FIRE_LABEL)
)
curve_df$model <- factor(curve_df$model, levels = MODEL_LEVELS)

p_curve <- ggplot(curve_df, aes(x = lag, y = pct_change,
                                color = model, fill = model)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
              alpha = 0.18, color = NA) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 1.6) +
  scale_color_manual(values = MODEL_COLORS, drop = FALSE) +
  scale_fill_manual(values = MODEL_COLORS, drop = FALSE) +
  scale_x_continuous(breaks = seq(min(curve_df$lag), max(curve_df$lag), by = 3)) +
  labs(
    x = "Lag (months)",
    y = sprintf("%% change in TB notification rate\nper +%d high-exposure days", SCALE_PER)
  ) +
  theme_fig +
  theme(
    # ggplot2 >= 3.5/4.0: inside legends need the dedicated *.inside elements;
    # a numeric legend.position no longer honours legend.justification, so the
    # legend would center on (0.98, 0.98) and clip past the top/right edge.
    legend.position             = "inside",
    legend.position.inside      = c(0.98, 0.98),
    legend.justification.inside = c(1, 1),
    legend.key.height           = unit(0.45, "cm"),
    plot.margin                 = margin(t = 6, r = 10, b = 6, l = 8)
  )

# short x labels so the two categories don't crowd the narrow panels
short_lab <- setNames(c("Main", "Local fire\nadjusted"), MODEL_LEVELS)

# ==============================================================================
# PANEL B - average monthly effect (point + 80%/95% CI), both models
# ==============================================================================
# avg_* is the geometric-mean per-month rate ratio over the 24-month lag window
# (compute_avg, with 80% and 95% CIs), expressed as percent change -- same
# quantity as Fig 3A.
avg_df <- rbind(
  data.frame(model = MAIN_LABEL, est = avg_main$pct_change,
             lo80 = avg_main$lo80, hi80 = avg_main$hi80,
             lo95 = avg_main$lo95, hi95 = avg_main$hi95),
  data.frame(model = FIRE_LABEL, est = avg_fire$pct_change,
             lo80 = avg_fire$lo80, hi80 = avg_fire$hi80,
             lo95 = avg_fire$lo95, hi95 = avg_fire$hi95)
)
avg_df$model <- factor(avg_df$model, levels = MODEL_LEVELS)

p_avg <- ggplot(avg_df, aes(x = model, y = est, color = model)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0.12, linewidth = 0.5) +  # 95% thin outer
  geom_linerange(aes(ymin = lo80, ymax = hi80), linewidth = 1.8) +               # 80% thick inner
  geom_point(shape = 21, size = 3.4, fill = "white", stroke = 1.0) +             # white-filled point
  scale_color_manual(values = MODEL_COLORS, guide = "none") +
  scale_x_discrete(labels = short_lab) +
  labs(x = NULL, y = "Avg monthly change in\nTB notification rate (%)") +
  theme_fig +
  theme(plot.margin = margin(t = 6, r = 8, b = 4, l = 6))

# ==============================================================================
# PANEL C - peak-lag month distribution (posterior), both models
# Half-boxplot with the jitter cloud BESIDE the box (Fig 3 panel B convention).
# ==============================================================================
peak_main <- simulate_peaks(lc_main, N_SIM, SEED, PEAK_SEARCH_LAGS, PEAK_PROMINENCE_RATIO)
peak_fire <- simulate_peaks(lc_fire, N_SIM, SEED, PEAK_SEARCH_LAGS, PEAK_PROMINENCE_RATIO)
peak_main$model <- MAIN_LABEL
peak_fire$model <- FIRE_LABEL

for (nm in c(MAIN_LABEL, FIRE_LABEL)) {
  pd <- if (nm == MAIN_LABEL) peak_main else peak_fire
  cat(sprintf("%-30s peak-lag draws dropped (low prominence): %d / %d (%.1f%%)\n",
              nm, sum(pd$low_prominence), nrow(pd),
              100 * mean(pd$low_prominence)))
}
peak_df <- rbind(peak_main, peak_fire)
peak_df <- peak_df[!peak_df$low_prominence, , drop = FALSE]
peak_df$model <- factor(peak_df$model, levels = MODEL_LEVELS)
peak_df$x_num <- as.numeric(peak_df$model)

# Box stats: median + IQR box, whiskers at the 2.5/97.5 percentiles (matches
# Fig 3's peak-lag boxplot convention rather than the default 1.5*IQR whiskers).
BOX_MIN_HEIGHT <- 0.4
box_stats <- do.call(rbind, lapply(split(peak_df, peak_df$model), function(d) {
  qs   <- quantile(d$peak_lag, c(0.025, 0.25, 0.5, 0.75, 0.975), names = FALSE)
  ylo  <- qs[2]; ymid <- qs[3]; yhi <- qs[4]
  if (yhi - ylo < BOX_MIN_HEIGHT) {
    ylo <- ymid - BOX_MIN_HEIGHT / 2; yhi <- ymid + BOX_MIN_HEIGHT / 2
  }
  data.frame(model = d$model[1], x_num = d$x_num[1],
             ymin = qs[1], ylo = ylo, ymid = ymid, yhi = yhi, ymax = qs[5])
}))
box_stats$model <- factor(box_stats$model, levels = MODEL_LEVELS)

JIT_N <- 800
set.seed(SEED + 1L)
jit_df <- do.call(rbind, lapply(split(peak_df, peak_df$model), function(d) {
  if (nrow(d) > JIT_N) d[sample.int(nrow(d), JIT_N), ] else d
}))

# Box sits left of each category centre; jitter cloud sits to its right.
BOX_HALF_WIDTH <- 0.10
BOX_GAP        <- 0.03
BOX_CENTER     <- -(BOX_HALF_WIDTH + BOX_GAP)
JIT_CENTER     <-  (BOX_HALF_WIDTH + BOX_GAP)
JIT_HALF_WIDTH <- 0.05
CAP_HALF       <- BOX_HALF_WIDTH * 0.45
y_lo <- 1                              # y-axis starts at lag 1
y_hi <- PEAK_SEARCH_LAGS[2] + 0.5

p_peak <- ggplot() +
  # whisker + caps
  geom_segment(data = box_stats,
    aes(x = x_num + BOX_CENTER, xend = x_num + BOX_CENTER,
        y = ymin, yend = ymax, color = model), linewidth = 0.5) +
  geom_segment(data = box_stats,
    aes(x = x_num + BOX_CENTER - CAP_HALF, xend = x_num + BOX_CENTER + CAP_HALF,
        y = ymin, yend = ymin, color = model), linewidth = 0.5) +
  geom_segment(data = box_stats,
    aes(x = x_num + BOX_CENTER - CAP_HALF, xend = x_num + BOX_CENTER + CAP_HALF,
        y = ymax, yend = ymax, color = model), linewidth = 0.5) +
  # IQR box + median
  geom_rect(data = box_stats,
    aes(xmin = x_num + BOX_CENTER - BOX_HALF_WIDTH,
        xmax = x_num + BOX_CENTER + BOX_HALF_WIDTH,
        ymin = ylo, ymax = yhi, fill = model),
    color = "gray25", linewidth = 0.4, alpha = 0.9) +
  geom_segment(data = box_stats,
    aes(x = x_num + BOX_CENTER - BOX_HALF_WIDTH,
        xend = x_num + BOX_CENTER + BOX_HALF_WIDTH,
        y = ymid, yend = ymid), color = "gray15", linewidth = 0.7) +
  # jitter cloud beside the box
  geom_jitter(data = jit_df,
    aes(x = x_num + JIT_CENTER, y = peak_lag, color = model),
    width = JIT_HALF_WIDTH, height = 0.25, alpha = 0.30, size = 0.55) +
  scale_color_manual(values = MODEL_COLORS, guide = "none") +
  scale_fill_manual(values = MODEL_COLORS, guide = "none") +
  scale_x_continuous(
    breaks = seq_along(MODEL_LEVELS), labels = short_lab[MODEL_LEVELS],
    limits = c(0.5, length(MODEL_LEVELS) + 0.5), expand = expansion(mult = 0)) +
  scale_y_continuous(breaks = sort(unique(c(1, seq(3, max(lc_main$lag), by = 3))))) +
  coord_cartesian(ylim = c(y_lo, y_hi)) +
  labs(x = NULL, y = "Peak lag (months)") +
  theme_fig +
  theme(plot.margin = margin(t = 4, r = 8, b = 6, l = 6))

# Peak-lag summary (median + 95% interval) for the CSV.
peak_summary <- do.call(rbind, lapply(split(peak_df, peak_df$model), function(d) {
  qs <- quantile(d$peak_lag, c(0.025, 0.5, 0.975), names = FALSE)
  data.frame(model = as.character(d$model[1]), n_draws = nrow(d),
             median_peak_lag = qs[2], peak_lag_lo95 = qs[1], peak_lag_hi95 = qs[3])
}))
cat("\nPeak-lag summary (median [95% interval], months):\n")
for (i in seq_len(nrow(peak_summary))) {
  cat(sprintf("  %-30s %.0f [%.0f, %.0f]\n", peak_summary$model[i],
              peak_summary$median_peak_lag[i], peak_summary$peak_lag_lo95[i],
              peak_summary$peak_lag_hi95[i]))
}

# ==============================================================================
# COMPOSE + SAVE (plain non-bold panel tags; no in-plot titles)
# ==============================================================================
right_col <- (p_avg / p_peak) + plot_layout(heights = c(1, 1.15))
composite <- (p_curve | right_col) +
  plot_layout(widths = c(2.1, 1)) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      plot.tag        = element_text(face = "plain", size = 14),
      plot.background = element_rect(fill = "white", color = NA)
    )
  )

pdf_path <- file.path(OUTPUT_DIR, "FigS_local_fire_sensitivity.pdf")
png_path <- file.path(OUTPUT_DIR, "FigS_local_fire_sensitivity.png")
ggsave(pdf_path, composite, width = 13, height = 6.2, device = cairo_pdf, bg = "white")
ggsave(png_path, composite, width = 13, height = 6.2, dpi = 300, bg = "white")

# ==============================================================================
# CSV OUTPUTS (average monthly effect + peak lag; no cumulative)
# ==============================================================================
# (i) Peak-lag distribution summary (panel C).
peak_csv <- transform(peak_summary,
  median_peak_lag = round(median_peak_lag, 1),
  peak_lag_lo95 = round(peak_lag_lo95, 1), peak_lag_hi95 = round(peak_lag_hi95, 1))
peak_csv_path <- file.path(OUTPUT_DIR, "FigS_local_fire_sensitivity_peak_lag.csv")
write.csv(peak_csv, peak_csv_path, row.names = FALSE)

# (ii) Average monthly effect (panel B).
effect_csv <- rbind(
  data.frame(model = MAIN_LABEL, metric = "Average monthly",
             pct_change = avg_main$pct_change, ci95_lo = avg_main$lo95, ci95_hi = avg_main$hi95),
  data.frame(model = FIRE_LABEL, metric = "Average monthly",
             pct_change = avg_fire$pct_change, ci95_lo = avg_fire$lo95, ci95_hi = avg_fire$hi95)
)
effect_csv[, 3:5] <- round(effect_csv[, 3:5], 3)
csv_path <- file.path(OUTPUT_DIR, "FigS_local_fire_sensitivity_effects.csv")
write.csv(effect_csv, csv_path, row.names = FALSE)

# ==============================================================================
# CAPTION (results-free: describes the figure, reports no effect estimates)
# ==============================================================================
caption <- c(
  paste0(
    "Figure S. Robustness of the wildfire-related PM2.5 to tuberculosis ",
    "lag-response to adjustment for local fire activity. Penalized-spline ",
    "distributed-lag model (PM2.5 > ", THRESHOLD, " ug/m3 exceedance days, ",
    "GFED4.1s wildfire-related PM2.5), Brazil, Jan 1, 2003 - Dec 31, 2023, with ",
    "municipality, state x year, and state x month fixed effects, a ",
    "log-population offset, the proportion of GeneXpert diagnoses, a state ",
    "pandemic-phase covariate, and Conley spatial HAC standard errors (cutoff ",
    CONLEY_CUTOFF, " km). The main analysis adjusts for temperature and ",
    "precipitation, each as a ", MIN_LAG, "-", MAX_LAG, " month natural-spline ",
    "distributed-lag term; the sensitivity analysis additionally adjusts for ",
    "fire activity within the municipality itself, measured as the monthly ",
    "burned area (Global Fire Atlas, MODIS-based; log of one plus the percentage ",
    "of municipality area burned) and entered in the same form. The two ",
    "analyses share the same fixed effects, offset, lag basis, exposure ",
    "definition, and Conley standard errors; only the local fire term differs."
  ),
  "",
  sprintf(paste0(
    "(A) Lag-response curves for the main analysis and the local-fire-",
    "adjusted sensitivity analysis. Lines are the mean percent change in the TB ",
    "notification rate per +%d additional high-exposure days (days above %d ",
    "ug/m3) at each lag from %d to %d months; shaded bands are 95%% Conley ",
    "confidence intervals. The dashed line indicates no effect."),
    SCALE_PER, THRESHOLD, MIN_LAG, MAX_LAG),
  "",
  sprintf(paste0(
    "(B) Average monthly effect for each model: the geometric mean of the ",
    "per-month rate ratios across the %d-%d month lag window, expressed as ",
    "percent change in the TB notification rate per +%d high-exposure days. ",
    "The white point is the central estimate; thick bars show the 80%% ",
    "interval and thin bars the 95%% interval, both from Conley spatial HAC ",
    "standard errors. The dashed line indicates no effect."),
    MIN_LAG, MAX_LAG, SCALE_PER),
  "",
  sprintf(paste0(
    "(C) Posterior distribution of the lag at which the effect peaks, for each ",
    "model. Peak lags are obtained by Monte Carlo sampling (N=%d) of the ",
    "model coefficients, reconstructing the lag-response curve for each draw, ",
    "and taking the argmax over lags %d-%d months; draws whose within-window ",
    "mean of the lag-response was non-positive (no interior peak) were ",
    "dropped. Boxplots show the median and interquartile range with whiskers ",
    "at the 2.5th and 97.5th percentiles; points are a subsample of retained ",
    "draws."),
    N_SIM, PEAK_SEARCH_LAGS[1], PEAK_SEARCH_LAGS[2]),
  "",
  paste0(
    "Average monthly effects and median peak lags with intervals are reported ",
    "in the accompanying CSV files and in the Supplementary text."
  )
)
caption_path <- file.path(OUTPUT_DIR, "FigS_local_fire_sensitivity_caption.txt")
writeLines(caption, caption_path)

# ==============================================================================
# ACCOMPANYING TEXT (brief, past tense; with numbers)
# ==============================================================================
fire_effect <- read.csv(file.path(FIRE_RUN_DIR, "results", "pm25_effect_fire_addon.csv"))
fire_cor    <- read.csv(file.path(FIRE_RUN_DIR, "results", "fire_collinearity.csv"))
r_fire_pm   <- fire_cor$pearson_r[fire_cor$pair == "fire vs PM2.5 exceedance"]
max_diff    <- max(abs(lc_main$pct_change - lc_fire$pct_change))
pk_main_row <- peak_summary[peak_summary$model == MAIN_LABEL, ]
pk_fire_row <- peak_summary[peak_summary$model == FIRE_LABEL, ]
rel_change  <- 100 * (avg_fire$pct_change - avg_main$pct_change) / avg_main$pct_change
fire_sig    <- avg_fire$lo95 > 0
# Average monthly effect of the local fire term itself (Bayesian posterior CI;
# per +1 unit of log(1 + % area burned)) -- the direct test of the non-smoke
# fire pathway: if fire harmed health through livelihoods/food, it would be > 0.
lc_local  <- readRDS(file.path(FIRE_RUN_DIR, "results", "lag_response_local_fire.rds"))
avg_local <- compute_avg(lc_local, ci_levels = 0.95)

fmt_ci <- function(est, lo, hi) sprintf("%+.1f%% (95%% CI %+.1f to %+.1f)", est, lo, hi)
acc <- c(
  paste0(
    "Supplementary analysis: separating smoke from local fire. Fires can affect ",
    "health through pathways other than smoke, such as loss of crops, income and ",
    "food supply in the burned area. To separate these from smoke, we re-fitted ",
    "the primary model with fire activity in the municipality itself added as a ",
    MIN_LAG, "-", MAX_LAG, " month natural-spline distributed-lag term (df = 3), ",
    "the same form used for temperature and precipitation. Local fire was ",
    "measured as monthly burned area from the Global Fire Atlas (MODIS-based; ",
    "log of one plus the percentage of municipality area burned), with each fire ",
    "assigned to the municipality and month of its ignition (",
    format(fire_effect$n_obs, big.mark = ","), " municipality-months, ",
    format(fire_effect$n_municip, big.mark = ","), " municipalities). ",
    sprintf("Local fire was only weakly correlated with the PM2.5 exposure (r = %.2f in the previous month, %.2f over 1-24 months), ",
            r_fire_pm[1], r_fire_pm[2]),
    "consistent with much of the smoke reaching a municipality coming from fires elsewhere."
  ),
  "",
  paste0(
    "The average monthly effect per ", SCALE_PER, " additional high-exposure ",
    "days was ", fmt_ci(avg_main$pct_change, avg_main$lo95, avg_main$hi95),
    " in the main analysis and ",
    fmt_ci(avg_fire$pct_change, avg_fire$lo95, avg_fire$hi95),
    sprintf(" after adjustment for local fire (a relative change of %+.0f%%). ", rel_change),
    sprintf(paste0("The median peak lag was %.0f months (95%% interval %.0f-%.0f) in the ",
                   "main analysis and %.0f months (%.0f-%.0f) after adjustment"),
            pk_main_row$median_peak_lag, pk_main_row$peak_lag_lo95, pk_main_row$peak_lag_hi95,
            pk_fire_row$median_peak_lag, pk_fire_row$peak_lag_lo95, pk_fire_row$peak_lag_hi95),
    sprintf(", and the two lag-response curves differed by at most %.2f percentage points at any lag. ",
            max_diff),
    sprintf("Local fire itself %s associated with higher TB notification rates: its average monthly effect was %+.1f%% (95%% CI %+.1f to %+.1f) per unit increase in log(1 + %% area burned). ",
            if (avg_local$lo95 > 0) "was" else "was not",
            avg_local$pct_change, avg_local$lo95, avg_local$hi95),
    if (fire_sig && avg_local$lo95 <= 0) {
      paste0("The PM2.5 association was therefore not explained by the non-smoke ",
             "consequences of local fire.")
    } else if (fire_sig) {
      "The PM2.5 association remained after adjustment for local fire."
    } else {
      "The 95% CI of the local-fire-adjusted estimate included zero."
    }
  )
)
acc_path <- file.path(OUTPUT_DIR, "FigS_local_fire_sensitivity_accompanying_text.txt")
writeLines(acc, acc_path)

cat("\n==============================================================\n")
cat("Saved:\n  ", paste(c(pdf_path, png_path, peak_csv_path, csv_path,
                          caption_path, acc_path), collapse = "\n  "), "\n")
cat("==============================================================\n")
