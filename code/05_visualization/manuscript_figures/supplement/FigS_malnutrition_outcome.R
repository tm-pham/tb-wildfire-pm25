# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - malnutrition hospitalisations as an alternative-pathway outcome
# ---------------------------------------------------------------------------- #
# Description:
#   Supplement figure for Reviewer 3, comment 1 (fire -> livelihood / food
#   system -> nutrition -> TB). Compares the headline penalized-DLM PM2.5 -> TB
#   lag-response with the SAME model re-fitted on monthly SIH-RD admissions
#   with a principal diagnosis of protein-energy malnutrition (ICD-10 E40-E46).
#   Both fits use the TB analytic sample, fixed effects, offset, covariates
#   (GeneXpert coverage and pandemic phase are kept in the malnutrition fit),
#   lag basis and Conley SEs; only the outcome count differs.
#
#     (A) Lag-response curves in stacked facets (TB above, malnutrition below)
#         on a shared y-axis, per +14 high-exposure days, Conley 95% CIs.
#     (B) Average monthly effect for each outcome (point + 80%/95% CI).
#     (C) Posterior peak-lag distribution for each outcome.
#
#   Malnutrition is NOT a negative-control outcome: wildfire can plausibly
#   raise it through crop loss, income loss and food-system disruption. It
#   probes the pathway itself. A smoke-associated rise in malnutrition admissions
#   at lags comparable to TB would mean the nutrition pathway could carry part
#   of the TB signal; a null argues against it. Admissions capture only severe
#   malnutrition, so a null is weak evidence on its own.
#   Caption is results-free; numbers go to the CSVs and accompanying text.
#
# Inputs (override before sourcing if needed):
#   MAIN_RUN_DIR    -- headline v3 threshold run (lag_response_stageB.rds)
#   MALNUT_RUN_DIR  -- malnutrition run (lag_response_pm25_malnutrition.rds),
#                      from code/04_analysis/threshold/24_malnutrition/
#                      run_malnutrition_outcome.R (defaults to the most recent
#                      production run with MALNUT_OUTCOME = principal)
# Outputs (OUTPUT_DIR; default FIGURES/manuscript/Supplementary/FigS_malnutrition_outcome):
#   FigS_malnutrition_outcome.{pdf,png}
#   FigS_malnutrition_outcome_effects.csv      (average monthly effect)
#   FigS_malnutrition_outcome_peak_lag.csv
#   FigS_malnutrition_outcome_caption.txt      (results-free)
#   FigS_malnutrition_outcome_accompanying_text.txt (with numbers)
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
# Most recent production run (timestamped names sort chronologically). The
# regex skips _smoke_tests/ and the adult / any-diagnosis variants.
if (!exists("MALNUT_RUN_DIR")) {
  malnut_root <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_malnutrition")
  runs <- if (dir.exists(malnut_root)) list.dirs(malnut_root, recursive = FALSE) else character()
  runs <- runs[grepl("^[0-9]{8}_[0-9]{6}_.*_malnut_principal_", basename(runs))]
  if (length(runs) == 0) {
    stop("No malnutrition (principal) run found under ", malnut_root, "\n",
         "Run code/04_analysis/threshold/24_malnutrition/run_malnutrition_outcome.R first.")
  }
  MALNUT_RUN_DIR <- runs[order(basename(runs), decreasing = TRUE)][1]
  message("Using malnutrition run: ", basename(MALNUT_RUN_DIR))
}
if (!exists("MAIN_RESPONSE"))   MAIN_RESPONSE   <- "lag_response_stageB.rds"
if (!exists("MALNUT_RESPONSE")) MALNUT_RESPONSE <- "lag_response_pm25_malnutrition.rds"
if (!exists("SCALE_PER"))       SCALE_PER       <- 14
if (!exists("THRESHOLD"))       THRESHOLD       <- 25
if (!exists("CONLEY_CUTOFF"))   CONLEY_CUTOFF   <- 300
# Peak-lag posterior simulation (same defaults as Fig 3 and the NCO figures).
if (!exists("N_SIM"))            N_SIM            <- 10000
if (!exists("SEED"))             SEED             <- 42
if (!exists("PEAK_SEARCH_LAGS")) PEAK_SEARCH_LAGS <- c(3, 22)
if (!exists("PEAK_PROMINENCE_RATIO")) PEAK_PROMINENCE_RATIO <- 1.0
if (!exists("OUTPUT_DIR"))      OUTPUT_DIR      <- file.path(FIGURES, "manuscript",
                                                             "Supplementary",
                                                             "FigS_malnutrition_outcome")
FIG_BASE <- "FigS_malnutrition_outcome"

MAIN_LABEL   <- "Tuberculosis notifications"
MALNUT_LABEL <- "Malnutrition admissions"
MODEL_LEVELS <- c(MAIN_LABEL, MALNUT_LABEL)
MODEL_COLORS <- setNames(c(COLOR_PRIMARY, COLOR_HIGHLIGHT), MODEL_LEVELS)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# LOAD LAG-RESPONSES
# ==============================================================================

lc_main   <- readRDS(locate_in_run(MAIN_RUN_DIR, MAIN_RESPONSE))
lc_malnut <- readRDS(locate_in_run(MALNUT_RUN_DIR, MALNUT_RESPONSE))

sp_main <- attr(lc_main, "scale_per"); sp_malnut <- attr(lc_malnut, "scale_per")
if (!is.null(sp_main) && !is.null(sp_malnut) && !isTRUE(all.equal(sp_main, sp_malnut))) {
  stop(sprintf("scale_per mismatch: main=%s, malnutrition=%s -- not comparable.",
               sp_main, sp_malnut))
}
if (!identical(lc_main$lag, lc_malnut$lag)) {
  stop("Lag grids differ between the TB and malnutrition runs.")
}

avg_main   <- compute_avg(lc_main,   ci_levels = c(0.80, 0.95))
avg_malnut <- compute_avg(lc_malnut, ci_levels = c(0.80, 0.95))

cat(sprintf("TB          : avg monthly %+.2f%% [%+.2f, %+.2f]\n",
            avg_main$pct_change, avg_main$lo95, avg_main$hi95))
cat(sprintf("Malnutrition: avg monthly %+.2f%% [%+.2f, %+.2f]\n",
            avg_malnut$pct_change, avg_malnut$lo95, avg_malnut$hi95))

# ==============================================================================
# SHARED THEME (project style: white bg, no grid, black panel border, plain text)
# ==============================================================================
theme_fig <- theme_template() +
  theme(
    panel.background      = element_rect(fill = "white", color = NA),
    plot.background       = element_rect(fill = "white", color = NA),
    legend.background     = element_rect(fill = "white", color = NA),
    legend.box.background = element_blank(),
    legend.key            = element_rect(fill = "white", color = NA),
    panel.grid            = element_blank(),
    panel.border          = element_rect(fill = NA, color = "black", linewidth = 0.5),
    axis.line             = element_blank(),
    axis.title            = element_text(size = 13, face = "plain"),
    axis.title.y          = element_text(size = 15, face = "plain"),
    axis.text             = element_text(size = 12, face = "plain"),
    legend.title          = element_blank(),
    legend.text           = element_text(size = 11)
  )

# ==============================================================================
# PANEL A - lag-response curves, stacked facets (TB above, malnutrition below)
# Shared y-axis so the malnutrition curve is read directly against the TB
# signal. Each curve is the % change in that outcome's own rate.
# ==============================================================================
curve_cols <- c("lag", "pct_change", "pct_change_lower", "pct_change_upper")
curve_df <- rbind(
  transform(lc_main[, curve_cols],   model = MAIN_LABEL),
  transform(lc_malnut[, curve_cols], model = MALNUT_LABEL)
)
curve_df$model <- factor(curve_df$model, levels = MODEL_LEVELS)

p_curve <- ggplot(curve_df, aes(x = lag, y = pct_change,
                                color = model, fill = model)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
              alpha = 0.18, color = NA) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 1.6) +
  facet_wrap(~ model, ncol = 1) +
  scale_color_manual(values = MODEL_COLORS, drop = FALSE, guide = "none") +
  scale_fill_manual(values = MODEL_COLORS, drop = FALSE, guide = "none") +
  scale_x_continuous(breaks = seq(min(curve_df$lag), max(curve_df$lag), by = 3)) +
  labs(
    x = "Lag (months)",
    y = sprintf("%% change in outcome rate\nper +%d high-exposure days", SCALE_PER)
  ) +
  theme_fig +
  theme(
    legend.position  = "none",
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text       = element_text(size = 12, face = "plain"),
    plot.margin      = margin(t = 6, r = 10, b = 6, l = 8)
  )

short_lab <- setNames(c("TB", "Malnutrition"), MODEL_LEVELS)

# ==============================================================================
# PANEL B - average monthly effect (point + 80%/95% CI)
# ==============================================================================
avg_df <- rbind(
  data.frame(model = MAIN_LABEL, est = avg_main$pct_change,
             lo80 = avg_main$lo80, hi80 = avg_main$hi80,
             lo95 = avg_main$lo95, hi95 = avg_main$hi95),
  data.frame(model = MALNUT_LABEL, est = avg_malnut$pct_change,
             lo80 = avg_malnut$lo80, hi80 = avg_malnut$hi80,
             lo95 = avg_malnut$lo95, hi95 = avg_malnut$hi95)
)
avg_df$model <- factor(avg_df$model, levels = MODEL_LEVELS)

p_avg <- ggplot(avg_df, aes(x = model, y = est, color = model)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0.12, linewidth = 0.5) +
  geom_linerange(aes(ymin = lo80, ymax = hi80), linewidth = 1.8) +
  geom_point(shape = 21, size = 3.4, fill = "white", stroke = 1.0) +
  scale_color_manual(values = MODEL_COLORS, guide = "none") +
  scale_x_discrete(labels = short_lab) +
  labs(x = NULL, y = "Avg monthly change (%)") +
  theme_fig +
  theme(plot.margin = margin(t = 6, r = 8, b = 4, l = 6))

# ==============================================================================
# PANEL C - posterior peak-lag distribution (half-boxplot + jitter beside it)
# Draws with a non-positive within-window mean have no interior peak and are
# dropped, so a near-null outcome keeps few draws by construction.
# ==============================================================================
peak_main   <- simulate_peaks(lc_main,   N_SIM, SEED, PEAK_SEARCH_LAGS, PEAK_PROMINENCE_RATIO)
peak_malnut <- simulate_peaks(lc_malnut, N_SIM, SEED, PEAK_SEARCH_LAGS, PEAK_PROMINENCE_RATIO)
peak_main$model   <- MAIN_LABEL
peak_malnut$model <- MALNUT_LABEL

drop_share <- c(mean(peak_main$low_prominence), mean(peak_malnut$low_prominence))
names(drop_share) <- MODEL_LEVELS
for (nm in MODEL_LEVELS) {
  cat(sprintf("%-28s peak-lag draws dropped (no interior peak): %.1f%%\n",
              nm, 100 * drop_share[[nm]]))
}
peak_df <- rbind(peak_main, peak_malnut)
peak_df <- peak_df[!peak_df$low_prominence, , drop = FALSE]
peak_df$model <- factor(peak_df$model, levels = MODEL_LEVELS)
peak_df$x_num <- as.numeric(peak_df$model)

# Median + IQR box, whiskers at the 2.5/97.5 percentiles (Fig 3 convention).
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

BOX_HALF_WIDTH <- 0.10
BOX_GAP        <- 0.03
BOX_CENTER     <- -(BOX_HALF_WIDTH + BOX_GAP)
JIT_CENTER     <-  (BOX_HALF_WIDTH + BOX_GAP)
JIT_HALF_WIDTH <- 0.05
CAP_HALF       <- BOX_HALF_WIDTH * 0.45
y_lo <- 1
y_hi <- PEAK_SEARCH_LAGS[2] + 0.5

p_peak <- ggplot() +
  geom_segment(data = box_stats,
    aes(x = x_num + BOX_CENTER, xend = x_num + BOX_CENTER,
        y = ymin, yend = ymax, color = model), linewidth = 0.5) +
  geom_segment(data = box_stats,
    aes(x = x_num + BOX_CENTER - CAP_HALF, xend = x_num + BOX_CENTER + CAP_HALF,
        y = ymin, yend = ymin, color = model), linewidth = 0.5) +
  geom_segment(data = box_stats,
    aes(x = x_num + BOX_CENTER - CAP_HALF, xend = x_num + BOX_CENTER + CAP_HALF,
        y = ymax, yend = ymax, color = model), linewidth = 0.5) +
  geom_rect(data = box_stats,
    aes(xmin = x_num + BOX_CENTER - BOX_HALF_WIDTH,
        xmax = x_num + BOX_CENTER + BOX_HALF_WIDTH,
        ymin = ylo, ymax = yhi, fill = model),
    color = "gray25", linewidth = 0.4, alpha = 0.9) +
  geom_segment(data = box_stats,
    aes(x = x_num + BOX_CENTER - BOX_HALF_WIDTH,
        xend = x_num + BOX_CENTER + BOX_HALF_WIDTH,
        y = ymid, yend = ymid), color = "gray15", linewidth = 0.7) +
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

peak_summary <- do.call(rbind, lapply(split(peak_df, peak_df$model), function(d) {
  qs <- quantile(d$peak_lag, c(0.025, 0.25, 0.5, 0.75, 0.975), names = FALSE)
  data.frame(model = as.character(d$model[1]), n_draws = nrow(d),
             pct_draws_dropped = round(100 * drop_share[[as.character(d$model[1])]], 1),
             median_peak_lag = qs[3], peak_lag_q25 = qs[2], peak_lag_q75 = qs[4],
             peak_lag_lo95 = qs[1], peak_lag_hi95 = qs[5])
}))
cat("\nPeak-lag summary (median [IQR], months):\n")
for (i in seq_len(nrow(peak_summary))) {
  cat(sprintf("  %-28s %.0f [%.0f, %.0f]\n", peak_summary$model[i],
              peak_summary$median_peak_lag[i], peak_summary$peak_lag_q25[i],
              peak_summary$peak_lag_q75[i]))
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

pdf_path <- file.path(OUTPUT_DIR, paste0(FIG_BASE, ".pdf"))
png_path <- file.path(OUTPUT_DIR, paste0(FIG_BASE, ".png"))
ggsave(pdf_path, composite, width = 13, height = 6.2, device = cairo_pdf, bg = "white")
ggsave(png_path, composite, width = 13, height = 6.2, dpi = 300, bg = "white")

# ==============================================================================
# CSV OUTPUTS (average monthly effect + peak lag; no cumulative effect)
# ==============================================================================
peak_csv <- peak_summary
num_cols <- grep("peak_lag", names(peak_csv))
peak_csv[num_cols] <- lapply(peak_csv[num_cols], round, 1)
peak_csv_path <- file.path(OUTPUT_DIR, paste0(FIG_BASE, "_peak_lag.csv"))
write.csv(peak_csv, peak_csv_path, row.names = FALSE)

effect_csv <- data.frame(
  model      = MODEL_LEVELS,
  metric     = "Average monthly",
  pct_change = c(avg_main$pct_change, avg_malnut$pct_change),
  ci80_lo    = c(avg_main$lo80, avg_malnut$lo80),
  ci80_hi    = c(avg_main$hi80, avg_malnut$hi80),
  ci95_lo    = c(avg_main$lo95, avg_malnut$lo95),
  ci95_hi    = c(avg_main$hi95, avg_malnut$hi95)
)
effect_csv[, 3:7] <- round(effect_csv[, 3:7], 3)
csv_path <- file.path(OUTPUT_DIR, paste0(FIG_BASE, "_effects.csv"))
write.csv(effect_csv, csv_path, row.names = FALSE)

# ==============================================================================
# CAPTION (results-free)
# ==============================================================================
caption <- c(
  paste0(
    "Supplementary Fig. X. Malnutrition hospital admissions as an ",
    "alternative-pathway outcome for the wildfire-related PM2.5 to ",
    "tuberculosis lag-response. Penalized-spline distributed-lag model ",
    "(PM2.5 > ", THRESHOLD, " ug/m3 exceedance days, GFED4.1s), Brazil, ",
    "Jan 1, 2005 - Dec 31, 2023, with municipality, state x year, and state x ",
    "month fixed effects, a log-population offset, GeneXpert diagnostic ",
    "coverage, state pandemic phase, temperature and precipitation ",
    "distributed-lag terms, and Conley spatial HAC standard errors (cutoff ",
    CONLEY_CUTOFF, " km). The primary analysis uses all notified TB cases; ",
    "the comparison analysis re-fits the identical model, on the same ",
    "municipality-months, to monthly counts of hospital admissions with a ",
    "principal diagnosis of protein-energy malnutrition (SIH-RD, ICD-10 ",
    "E40-E46). Only the outcome count differs between the two analyses."
  ),
  "",
  sprintf(paste0(
    "(A) Lag-response curves for tuberculosis (upper panel) and malnutrition ",
    "admissions (lower panel), shown as stacked facets on a shared y-axis. ",
    "Each line is the mean percent change in that outcome's own rate per %d ",
    "additional high-exposure days (days above %d ug/m3) at each lag from 1 to ",
    "24 months; shaded bands are 95%% Conley confidence intervals. The dashed ",
    "line indicates no effect."),
    SCALE_PER, THRESHOLD),
  "",
  sprintf(paste0(
    "(B) Average monthly effect for each outcome: the geometric mean of the ",
    "per-month rate ratios across the 1-24 month lag window, expressed as ",
    "percent change in the outcome's rate per %d additional high-exposure ",
    "days. The white point is the central estimate; thick bars show the 80%% ",
    "interval and thin bars the 95%% interval, both from Conley spatial HAC ",
    "standard errors. The dashed line indicates no effect."),
    SCALE_PER),
  "",
  sprintf(paste0(
    "(C) Posterior distribution of the peak lag for each outcome, obtained by ",
    "Monte Carlo sampling (N=%s) of the model coefficients, reconstructing the ",
    "lag-response curve for each draw, and taking the argmax over lags %d-%d ",
    "months. Draws without an interior peak (non-positive mean over the ",
    "window) were dropped. Boxplots show the median and interquartile range, ",
    "with whiskers at the 2.5th and 97.5th percentiles; points are a ",
    "subsample of retained draws."),
    format(N_SIM, big.mark = " "), PEAK_SEARCH_LAGS[1], PEAK_SEARCH_LAGS[2])
)
caption_path <- file.path(OUTPUT_DIR, paste0(FIG_BASE, "_caption.txt"))
writeLines(caption, caption_path)

# ==============================================================================
# ACCOMPANYING TEXT (with numbers; sample size parsed from the fit log)
# ==============================================================================
malnut_log <- readLines(list.files(file.path(MALNUT_RUN_DIR, "log"),
                                   pattern = "\\.txt$", full.names = TRUE)[1])
n_adm <- sub(".*admissions covered: ([0-9,]+).*", "\\1",
             grep("admissions covered", malnut_log, value = TRUE)[1])
n_mun <- sub(".*Municipalities: ([0-9,]+).*", "\\1",
             grep("Municipalities: ", malnut_log, value = TRUE)[1])

pk_main   <- peak_summary[peak_summary$model == MAIN_LABEL, ]
pk_malnut <- peak_summary[peak_summary$model == MALNUT_LABEL, ]
fmt_ci <- function(est, lo, hi) sprintf("%+.1f%% (95%% CI %+.1f to %+.1f)", est, lo, hi)

acc <- c(
  paste0(
    "The malnutrition analysis included ", n_adm, " admissions across ", n_mun,
    " municipalities. The average monthly effect per ", SCALE_PER,
    " additional high-exposure days was ",
    fmt_ci(avg_malnut$pct_change, avg_malnut$lo95, avg_malnut$hi95),
    " for malnutrition admissions, compared with ",
    fmt_ci(avg_main$pct_change, avg_main$lo95, avg_main$hi95),
    " for TB notifications. ",
    sprintf(paste0("The TB effect peaked at %.0f months (IQR %.0f-%.0f). For ",
                   "malnutrition, %.0f%% of posterior draws had no interior peak; ",
                   "among the remainder the median peak lag was %.0f months ",
                   "(IQR %.0f-%.0f)."),
            pk_main$median_peak_lag, pk_main$peak_lag_q25, pk_main$peak_lag_q75,
            pk_malnut$pct_draws_dropped,
            pk_malnut$median_peak_lag, pk_malnut$peak_lag_q25, pk_malnut$peak_lag_q75)
  )
)
acc_path <- file.path(OUTPUT_DIR, paste0(FIG_BASE, "_accompanying_text.txt"))
writeLines(acc, acc_path)

cat("\n==============================================================\n")
cat("Saved:\n  ", paste(c(pdf_path, png_path, peak_csv_path, csv_path,
                          caption_path, acc_path), collapse = "\n  "), "\n")
cat("==============================================================\n")
