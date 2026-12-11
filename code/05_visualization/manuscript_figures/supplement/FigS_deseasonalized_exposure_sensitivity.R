# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - de-seasonalised exposure sensitivity
# ---------------------------------------------------------------------------- #
# Description:
#   Supplement figure testing whether the headline penalized-DLM PM2.5 -> TB
#   lag-response (and its ~12-month peak) reflects residual seasonality rather
#   than a genuine lagged effect. The sensitivity model is the IDENTICAL Stage B
#   specification (temperature + precipitation natural-spline distributed-lag
#   cross-bases, penalized P-spline PM2.5 lag basis over 1-24 months, k=8,
#   municipality + state x year + state x month fixed effects, log-population
#   offset, GeneXpert proportion, pandemic-phase covariate, Conley spatial HAC
#   standard errors at 300 km) with each exposure lag replaced by its
#   de-seasonalised value: the monthly count of high-exposure days minus the
#   municipality's 2003-2023 mean for that calendar month.
#
#     (A) Overlaid lag-response curves (main vs de-seasonalised), per +14
#         high-exposure days, with Conley 95% CIs.
#     (B) Average monthly effect for each model (point + 80%/95% CI).
#     (C) Posterior peak-lag month distribution for each model (half-boxplot +
#         jitter beside it).
#
#   Baseline = the 2026-10-25 k=8 Stage B run (panel version 2, see
#   02_data_processing/create_panel_data/PANEL_BUILD_LOG.md), fitted on the same
#   panel and sample as the de-seasonalised run, so the two fits differ only by
#   the exposure transformation.
#
# Inputs (override before sourcing if needed):
#   MAIN_RUN_DIR   -- headline Stage B run (lag_response_stageB.rds)
#   DESEAS_RUN_DIR -- de-seasonalised run (lag_response_pm25_deseasonalized.rds);
#                     defaults to the most recent run under
#                     spline_dlm_threshold_penalized_deseasonalized
# Outputs (OUTPUT_DIR; default FIGURES/manuscript/Supplementary/FigS_deseasonalized):
#   FigS_deseasonalized_exposure_sensitivity.{pdf,png}
#   FigS_deseasonalized_exposure_sensitivity_effects.csv
#   FigS_deseasonalized_exposure_sensitivity_peak_lag.csv
#   FigS_deseasonalized_exposure_sensitivity_caption.txt          (results-free)
#   FigS_deseasonalized_exposure_sensitivity_accompanying_text.txt (with numbers)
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
if (!exists("DESEAS_RUN_DIR")) {
  base <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_deseasonalized")
  runs <- list.dirs(base, recursive = FALSE)
  runs <- runs[file.exists(file.path(runs, "results", "lag_response_pm25_deseasonalized.rds"))]
  if (length(runs) == 0) stop("No completed de-seasonalised run directories found under ", base)
  DESEAS_RUN_DIR <- runs[which.max(file.info(runs)$mtime)]   # most recent
}
if (!exists("MAIN_RESPONSE"))   MAIN_RESPONSE   <- "lag_response_stageB.rds"
if (!exists("DESEAS_RESPONSE")) DESEAS_RESPONSE <- "lag_response_pm25_deseasonalized.rds"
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
                                                         "FigS_deseasonalized")

MAIN_LABEL   <- "Main analysis"
DESEAS_LABEL <- "De-seasonalised exposure"
MODEL_LEVELS <- c(MAIN_LABEL, DESEAS_LABEL)
MODEL_COLORS <- setNames(c(COLOR_PRIMARY, COLOR_HIGHLIGHT), MODEL_LEVELS)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# LOAD LAG-RESPONSES
# ==============================================================================

lc_main   <- readRDS(locate_in_run(MAIN_RUN_DIR, MAIN_RESPONSE))
lc_deseas <- readRDS(locate_in_run(DESEAS_RUN_DIR, DESEAS_RESPONSE))

# Both must be on the same per-month exposure contrast for the overlay to be
# meaningful. scale_per is stored as an attribute by extract_lag_response_bam().
sp_main <- attr(lc_main, "scale_per"); sp_deseas <- attr(lc_deseas, "scale_per")
if (!is.null(sp_main) && !is.null(sp_deseas) && !isTRUE(all.equal(sp_main, sp_deseas))) {
  stop(sprintf("scale_per mismatch: main=%s, de-seasonalised=%s -- curves are not comparable.",
               sp_main, sp_deseas))
}

avg_main   <- compute_avg(lc_main, ci_levels = c(0.80, 0.95))  # pct_change, lo80/hi80, lo95/hi95
avg_deseas <- compute_avg(lc_deseas, ci_levels = c(0.80, 0.95))

pk_main   <- lc_main$lag[which.max(lc_main$pct_change)]
pk_deseas <- lc_deseas$lag[which.max(lc_deseas$pct_change)]

cat(sprintf("Main            : avg monthly %+.2f%% [%+.2f, %+.2f], peak lag %d\n",
            avg_main$pct_change, avg_main$lo95, avg_main$hi95, pk_main))
cat(sprintf("De-seasonalised : avg monthly %+.2f%% [%+.2f, %+.2f], peak lag %d\n",
            avg_deseas$pct_change, avg_deseas$lo95, avg_deseas$hi95, pk_deseas))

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
  transform(lc_deseas[, c("lag", "pct_change", "pct_change_lower", "pct_change_upper")],
            model = DESEAS_LABEL)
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
short_lab <- setNames(c("Main", "De-\nseasonalised"), MODEL_LEVELS)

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
  data.frame(model = DESEAS_LABEL, est = avg_deseas$pct_change,
             lo80 = avg_deseas$lo80, hi80 = avg_deseas$hi80,
             lo95 = avg_deseas$lo95, hi95 = avg_deseas$hi95)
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
peak_main   <- simulate_peaks(lc_main, N_SIM, SEED, PEAK_SEARCH_LAGS, PEAK_PROMINENCE_RATIO)
peak_deseas <- simulate_peaks(lc_deseas, N_SIM, SEED, PEAK_SEARCH_LAGS, PEAK_PROMINENCE_RATIO)
peak_main$model   <- MAIN_LABEL
peak_deseas$model <- DESEAS_LABEL

for (nm in c(MAIN_LABEL, DESEAS_LABEL)) {
  pd <- if (nm == MAIN_LABEL) peak_main else peak_deseas
  cat(sprintf("%-30s peak-lag draws dropped (low prominence): %d / %d (%.1f%%)\n",
              nm, sum(pd$low_prominence), nrow(pd),
              100 * mean(pd$low_prominence)))
}
peak_df <- rbind(peak_main, peak_deseas)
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

# Peak-lag summary (median, IQR, 95% interval, and share of draws peaking at
# exactly 12 months -- the lag a residual annual cycle would favour) for the CSV.
peak_summary <- do.call(rbind, lapply(split(peak_df, peak_df$model), function(d) {
  qs <- quantile(d$peak_lag, c(0.025, 0.25, 0.5, 0.75, 0.975), names = FALSE)
  data.frame(model = as.character(d$model[1]), n_draws = nrow(d),
             median_peak_lag = qs[3], peak_lag_q25 = qs[2], peak_lag_q75 = qs[4],
             peak_lag_lo95 = qs[1], peak_lag_hi95 = qs[5],
             share_peak_lag12 = mean(d$peak_lag == 12))
}))
cat("\nPeak-lag summary (median [IQR] [95% interval], months; share at lag 12):\n")
for (i in seq_len(nrow(peak_summary))) {
  cat(sprintf("  %-30s %.0f [%.0f-%.0f] [%.0f, %.0f]; %.1f%%\n", peak_summary$model[i],
              peak_summary$median_peak_lag[i], peak_summary$peak_lag_q25[i],
              peak_summary$peak_lag_q75[i], peak_summary$peak_lag_lo95[i],
              peak_summary$peak_lag_hi95[i], 100 * peak_summary$share_peak_lag12[i]))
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

pdf_path <- file.path(OUTPUT_DIR, "FigS_deseasonalized_exposure_sensitivity.pdf")
png_path <- file.path(OUTPUT_DIR, "FigS_deseasonalized_exposure_sensitivity.png")
ggsave(pdf_path, composite, width = 13, height = 6.2, device = cairo_pdf, bg = "white")
ggsave(png_path, composite, width = 13, height = 6.2, dpi = 300, bg = "white")

# ==============================================================================
# CSV OUTPUTS (average monthly effect + peak lag; no cumulative)
# ==============================================================================
# (i) Peak-lag distribution summary (panel C).
peak_csv <- transform(peak_summary,
  median_peak_lag = round(median_peak_lag, 1),
  peak_lag_q25 = round(peak_lag_q25, 1), peak_lag_q75 = round(peak_lag_q75, 1),
  peak_lag_lo95 = round(peak_lag_lo95, 1), peak_lag_hi95 = round(peak_lag_hi95, 1),
  share_peak_lag12 = round(share_peak_lag12, 3))
peak_csv_path <- file.path(OUTPUT_DIR, "FigS_deseasonalized_exposure_sensitivity_peak_lag.csv")
write.csv(peak_csv, peak_csv_path, row.names = FALSE)

# (ii) Average monthly effect (panel B).
effect_csv <- rbind(
  data.frame(model = MAIN_LABEL, metric = "Average monthly",
             pct_change = avg_main$pct_change, ci95_lo = avg_main$lo95, ci95_hi = avg_main$hi95),
  data.frame(model = DESEAS_LABEL, metric = "Average monthly",
             pct_change = avg_deseas$pct_change, ci95_lo = avg_deseas$lo95, ci95_hi = avg_deseas$hi95)
)
effect_csv[, 3:5] <- round(effect_csv[, 3:5], 3)
csv_path <- file.path(OUTPUT_DIR, "FigS_deseasonalized_exposure_sensitivity_effects.csv")
write.csv(effect_csv, csv_path, row.names = FALSE)

# ==============================================================================
# CAPTION (results-free: describes the figure, reports no effect estimates)
# ==============================================================================
caption <- c(
  paste0(
    "Figure S. Robustness of the wildfire-related PM2.5 to tuberculosis ",
    "lag-response to removing the seasonal cycle from the exposure. ",
    "Penalized-spline distributed-lag model (PM2.5 > ", THRESHOLD, " ug/m3 ",
    "exceedance days, GFED4.1s wildfire-related PM2.5), Brazil, Jan 1, 2003 - ",
    "Dec 31, 2023, with municipality, state x year, and state x month fixed ",
    "effects, a log-population offset, the proportion of GeneXpert diagnoses, ",
    "a state pandemic-phase covariate, temperature and precipitation each as a ",
    MIN_LAG, "-", MAX_LAG, " month natural-spline distributed-lag term, and ",
    "Conley spatial HAC standard errors (cutoff ", CONLEY_CUTOFF, " km). The ",
    "main analysis uses the monthly number of high-exposure days; the ",
    "sensitivity analysis uses the de-seasonalised exposure, i.e., the monthly ",
    "number of high-exposure days minus the municipality's Jan 1, 2003 - ",
    "Dec 31, 2023 average for the same calendar month, computed separately for ",
    "each lag. The two analyses share the same sample, fixed effects, ",
    "covariates, offset, lag basis, and Conley standard errors; only the ",
    "exposure differs."
  ),
  "",
  sprintf(paste0(
    "(A) Lag-response curves for the main analysis and the de-seasonalised ",
    "sensitivity analysis. Lines are the mean percent change in the TB ",
    "notification rate per +%d additional high-exposure days (days above %d ",
    "ug/m3; for the de-seasonalised exposure, relative to the municipality's ",
    "calendar-month average) at each lag from %d to %d months; shaded bands are ",
    "95%% Conley confidence intervals. The dashed line indicates no effect."),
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
caption_path <- file.path(OUTPUT_DIR, "FigS_deseasonalized_exposure_sensitivity_caption.txt")
writeLines(caption, caption_path)

# ==============================================================================
# ACCOMPANYING TEXT (brief, past tense; with numbers)
# ==============================================================================
deseas_effect <- read.csv(file.path(DESEAS_RUN_DIR, "results", "pm25_effect_deseasonalized.csv"))

# Exposure SDs (pooled over the 24 lag columns, before fixed effects) and the
# raw-vs-de-seasonalised lag-12 correlation, as logged by the run script.
log_lines <- readLines(list.files(file.path(DESEAS_RUN_DIR, "log"), full.names = TRUE)[1])
sd_line   <- grep("Exposure SD across lag columns", log_lines, value = TRUE)
cor_line  <- grep("Corr\\(raw lag12, anomaly lag12\\)", log_lines, value = TRUE)
sd_vals   <- as.numeric(regmatches(sd_line, gregexpr("[0-9]+\\.[0-9]+", sd_line))[[1]][1:2])
cor_lag12 <- as.numeric(sub(".*= *", "", cor_line))
var_share <- sd_vals[2]^2 / sd_vals[1]^2

max_diff  <- max(abs(lc_main$pct_change - lc_deseas$pct_change))
pk_main_row   <- peak_summary[peak_summary$model == MAIN_LABEL, ]
pk_deseas_row <- peak_summary[peak_summary$model == DESEAS_LABEL, ]
rel_change    <- 100 * (avg_deseas$pct_change - avg_main$pct_change) / avg_main$pct_change
deseas_sig    <- avg_deseas$lo95 > 0

fmt_ci   <- function(est, lo, hi) sprintf("%+.1f%% (95%% CI %+.1f to %+.1f)", est, lo, hi)
fmt_peak <- function(r) sprintf("%.0f months (IQR %.0f-%.0f; 95%% interval %.0f-%.0f)",
                                r$median_peak_lag, r$peak_lag_q25, r$peak_lag_q75,
                                r$peak_lag_lo95, r$peak_lag_hi95)
acc <- c(
  paste0(
    "Supplementary analysis: de-seasonalised exposure. Wildfire smoke and TB ",
    "notifications both follow annual cycles, so a lag-response peaking near 12 ",
    "months could partly reflect residual seasonality that the state x month ",
    "fixed effects did not absorb, for example because the timing of the fire ",
    "season differs between municipalities within a state. To test this, we ",
    "replaced each lag of the exposure by its de-seasonalised value: the ",
    "number of high-exposure days in that month minus the municipality's ",
    "Jan 1, 2003 - Dec 31, 2023 average for the same calendar month. All other ",
    "model terms and the sample were unchanged (",
    format(deseas_effect$n_obs, big.mark = ","), " municipality-months, ",
    format(deseas_effect$n_municip, big.mark = ","), " municipalities). ",
    sprintf(paste0("The de-seasonalised exposure retained about %.0f%% of the total ",
                   "variance of the original exposure (SD %.2f vs %.2f days, pooled across ",
                   "lags), and its correlation with the original exposure at lag 12 was %.2f."),
            100 * var_share, sd_vals[2], sd_vals[1], cor_lag12)
  ),
  "",
  paste0(
    "The average monthly effect per ", SCALE_PER, " additional high-exposure ",
    "days was ", fmt_ci(avg_main$pct_change, avg_main$lo95, avg_main$hi95),
    " in the main analysis and ",
    fmt_ci(avg_deseas$pct_change, avg_deseas$lo95, avg_deseas$hi95),
    sprintf(" with the de-seasonalised exposure (a relative change of %+.0f%%). ", rel_change),
    "The median peak lag was ", fmt_peak(pk_main_row), " in the main analysis and ",
    fmt_peak(pk_deseas_row), " with the de-seasonalised exposure; ",
    sprintf(paste0("the share of posterior draws peaking at exactly 12 months was ",
                   "%.0f%% and %.0f%%, respectively"),
            100 * pk_main_row$share_peak_lag12, 100 * pk_deseas_row$share_peak_lag12),
    sprintf(". The two lag-response curves differed by at most %.2f percentage points at any lag. ",
            max_diff),
    if (deseas_sig) {
      paste0("The association and its timing were therefore not explained by ",
             "residual seasonality in the exposure.")
    } else {
      "The 95% CI of the de-seasonalised estimate included zero."
    }
  )
)
acc_path <- file.path(OUTPUT_DIR, "FigS_deseasonalized_exposure_sensitivity_accompanying_text.txt")
writeLines(acc, acc_path)

cat("\n==============================================================\n")
cat("Saved:\n  ", paste(c(pdf_path, png_path, peak_csv_path, csv_path,
                          caption_path, acc_path), collapse = "\n  "), "\n")
cat("==============================================================\n")
