# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - burning-season sensitivity (month of TB notification)
# ---------------------------------------------------------------------------- #
# Description:
#   Supplement figure for Reviewer 4, comment 5: do the effects differ, or are
#   they more pronounced, when the analysis is restricted to the burning season?
#   Uses the OUTCOME split of 27_burning_season/run_burning_season.R: the full
#   exposure history is kept and the single PM2.5 lag term of the headline model
#   is replaced by two penalized lag terms fitted jointly, one for TB notified
#   in burning-season months and one for TB notified in all other months.
#   The burning season is the state-specific window of 4 consecutive calendar
#   months holding the largest share of the state's 2003-2023 high-exposure days.
#
#   The EXPOSURE split (burning-season vs off-season exposure days) is not
#   shown: ~97% of high-exposure days fall in the burning season, so that split
#   restates the main analysis and its off-season term is not estimable. The
#   share is reported in the accompanying text instead.
#
#   Reading the curves: for TB notified in burning-season months, exposure is
#   non-zero only at lags of about 1-3, 9-15 and 21-24 months (exposure month
#   also in the burning season); the curve at the other lags is spline
#   interpolation.
#
#     (A) Lag-response curves, one facet per notification-month group with the
#         main analysis repeated as reference, per +14 high-exposure days,
#         Conley 95% CI.
#     (B) Average monthly effect for each curve (point + 80%/95% CI).
#     (C) Posterior peak-lag distribution for each curve.
#
# Inputs (override before sourcing if needed):
#   MAIN_RUN_DIR      -- headline Stage B run (lag_response_stageB.rds)
#   OUTCOME_RUN_DIR   -- outcome-split run (default: latest COMPLETE run)
# Outputs (OUTPUT_DIR; default FIGURES/manuscript/Supplementary/FigS_burning_season):
#   FigS_burning_season_sensitivity.{pdf,png}
#   FigS_burning_season_sensitivity_effects.csv
#   FigS_burning_season_sensitivity_peak_lag.csv
#   FigS_burning_season_sensitivity_windows.csv           (state windows)
#   FigS_burning_season_sensitivity_caption.txt           (results-free)
#   FigS_burning_season_sensitivity_accompanying_text.txt (with numbers)
# ============================================================================ #

source(here::here("00_config/init.R"))
library(patchwork)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

SEASON_BASE <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_burning_season")

# Latest run of a split that actually finished (a run still fitting has a
# README and the windows file but no effect table).
latest_complete_run <- function(split) {
  dirs <- sort(list.dirs(SEASON_BASE, recursive = FALSE), decreasing = TRUE)
  dirs <- dirs[grepl(sprintf("_burning_season_%s_split_", split), basename(dirs))]
  done <- dirs[file.exists(file.path(dirs, "results", "pm25_effect_burning_season.csv"))]
  if (!length(done)) stop("No complete burning-season run for split: ", split)
  if (!identical(done[1], dirs[1])) {
    message(sprintf("NOTE (%s split): newest run folder is incomplete (%s); using %s",
                    split, basename(dirs[1]), basename(done[1])))
  }
  done[1]
}

if (!exists("MAIN_RUN_DIR")) {
  MAIN_RUN_DIR <- file.path(
    PANEL_RESULTS, "spline_dlm_threshold_penalized",
    "20261122_210802_GFED_fire_penalized_poisson_exceed25_k8_lag1_24_feSY_SM_phaseFE"
  )
}
if (!exists("OUTCOME_RUN_DIR"))  OUTCOME_RUN_DIR  <- latest_complete_run("outcome")
if (!exists("SCALE_PER"))     SCALE_PER     <- 14
if (!exists("THRESHOLD"))     THRESHOLD     <- 25
if (!exists("MIN_LAG"))       MIN_LAG       <- 1
if (!exists("MAX_LAG"))       MAX_LAG       <- 24
if (!exists("CONLEY_CUTOFF")) CONLEY_CUTOFF <- 300
if (!exists("N_SIM"))            N_SIM            <- 10000
if (!exists("SEED"))             SEED             <- 42
if (!exists("PEAK_SEARCH_LAGS")) PEAK_SEARCH_LAGS <- c(3, 22)
if (!exists("PEAK_PROMINENCE_RATIO")) PEAK_PROMINENCE_RATIO <- 1.0
if (!exists("OUTPUT_DIR"))    OUTPUT_DIR    <- file.path(FIGURES, "manuscript",
                                                         "Supplementary",
                                                         "FigS_burning_season")

MAIN_LABEL <- "Main analysis"
OUT_IN     <- "TB notified in burning-season months"
OUT_OFF    <- "TB notified in other months"
MODEL_LEVELS <- c(MAIN_LABEL, OUT_IN, OUT_OFF)
MODEL_COLORS <- setNames(c(COLOR_PRIMARY, "#D9822BFF", COLOR_NEUTRAL),
                         MODEL_LEVELS)
short_lab <- setNames(c("Main",
                        "Notified in\nburning season", "Notified in\nother months"), MODEL_LEVELS)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
BASE <- "FigS_burning_season_sensitivity"

# ==============================================================================
# LOAD LAG-RESPONSES
# ==============================================================================

curves <- list(
  readRDS(locate_in_run(MAIN_RUN_DIR, "lag_response_stageB.rds")),
  readRDS(file.path(OUTCOME_RUN_DIR,  "results", "lag_response_pm25_inseason.rds")),
  readRDS(file.path(OUTCOME_RUN_DIR,  "results", "lag_response_pm25_offseason.rds"))
)
names(curves) <- MODEL_LEVELS

sp <- vapply(curves, function(x) attr(x, "scale_per"), numeric(1))
stopifnot(length(unique(sp)) == 1)

avgs <- lapply(curves, compute_avg, ci_levels = c(0.80, 0.95))

con_out  <- read.csv(file.path(OUTCOME_RUN_DIR,  "results", "contrast_inseason_vs_offseason.csv"))
windows  <- read.csv(file.path(OUTCOME_RUN_DIR,  "results", "burning_season_windows.csv"))

for (nm in MODEL_LEVELS) {
  cat(sprintf("%-38s avg monthly %+.2f%% [%+.2f, %+.2f]\n", nm,
              avgs[[nm]]$pct_change, avgs[[nm]]$lo95, avgs[[nm]]$hi95))
}

# ==============================================================================
# SHARED THEME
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
# PANEL A - lag-response curves, one facet per sensitivity curve, with the main
# analysis repeated in every facet as the reference
# ==============================================================================
SENS_LEVELS <- setdiff(MODEL_LEVELS, MAIN_LABEL)
get_curve <- function(nm) curves[[nm]][, c("lag", "pct_change", "pct_change_lower", "pct_change_upper")]
curve_df <- do.call(rbind, lapply(SENS_LEVELS, function(nm) {
  rbind(transform(get_curve(MAIN_LABEL), model = MAIN_LABEL, facet = nm),
        transform(get_curve(nm),         model = nm,         facet = nm))
}))
curve_df$model <- factor(curve_df$model, levels = MODEL_LEVELS)
curve_df$facet <- factor(curve_df$facet, levels = SENS_LEVELS)

p_curve <- ggplot(curve_df, aes(x = lag, y = pct_change, color = model, fill = model)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
              alpha = 0.18, color = NA) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 1.4) +
  facet_wrap(~ facet, nrow = 1) +
  scale_color_manual(values = MODEL_COLORS, drop = FALSE) +
  scale_fill_manual(values = MODEL_COLORS, drop = FALSE) +
  scale_x_continuous(breaks = seq(MIN_LAG, MAX_LAG, by = 3)) +
  labs(
    x = "Lag (months)",
    y = sprintf("%% change in TB notification rate\nper +%d high-exposure days", SCALE_PER)
  ) +
  theme_fig +
  theme(
    legend.position       = "top",
    legend.key.height     = unit(0.45, "cm"),
    legend.box.background = element_blank(),
    legend.margin         = margin(b = 0),
    strip.background      = element_blank(),
    strip.text            = element_text(size = 12, face = "plain"),
    panel.spacing         = unit(0.9, "lines"),
    plot.margin           = margin(t = 6, r = 10, b = 6, l = 8)
  )

# ==============================================================================
# PANEL B - average monthly effect (point + 80%/95% CI)
# ==============================================================================
avg_df <- do.call(rbind, lapply(MODEL_LEVELS, function(nm) {
  a <- avgs[[nm]]
  data.frame(model = nm, est = a$pct_change, lo80 = a$lo80, hi80 = a$hi80,
             lo95 = a$lo95, hi95 = a$hi95)
}))
avg_df$model <- factor(avg_df$model, levels = MODEL_LEVELS)

p_avg <- ggplot(avg_df, aes(x = model, y = est, color = model)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0.12, linewidth = 0.5) +
  geom_linerange(aes(ymin = lo80, ymax = hi80), linewidth = 1.8) +
  geom_point(shape = 21, size = 3.4, fill = "white", stroke = 1.0) +
  scale_color_manual(values = MODEL_COLORS, guide = "none") +
  scale_x_discrete(labels = short_lab) +
  labs(x = NULL, y = "Avg monthly change in\nTB notification rate (%)") +
  theme_fig +
  theme(axis.text.x = element_text(size = 11),
        plot.margin = margin(t = 6, r = 8, b = 4, l = 6))

# ==============================================================================
# PANEL C - peak-lag distribution (posterior)
# ==============================================================================
peak_df <- do.call(rbind, lapply(MODEL_LEVELS, function(nm) {
  pd <- simulate_peaks(curves[[nm]], N_SIM, SEED, PEAK_SEARCH_LAGS, PEAK_PROMINENCE_RATIO)
  cat(sprintf("%-38s peak-lag draws dropped (low prominence): %d / %d (%.1f%%)\n",
              nm, sum(pd$low_prominence), nrow(pd), 100 * mean(pd$low_prominence)))
  pd$model <- nm
  pd
}))
peak_df <- peak_df[!peak_df$low_prominence, , drop = FALSE]
peak_df$model <- factor(peak_df$model, levels = MODEL_LEVELS)
peak_df$x_num <- as.numeric(peak_df$model)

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

BOX_HALF_WIDTH <- 0.13
BOX_GAP        <- 0.04
BOX_CENTER     <- -(BOX_HALF_WIDTH + BOX_GAP)
JIT_CENTER     <-  (BOX_HALF_WIDTH + BOX_GAP)
JIT_HALF_WIDTH <- 0.08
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
  scale_y_continuous(breaks = sort(unique(c(1, seq(3, MAX_LAG, by = 3))))) +
  coord_cartesian(ylim = c(y_lo, y_hi)) +
  labs(x = NULL, y = "Peak lag (months)") +
  theme_fig +
  theme(axis.text.x = element_text(size = 11),
        plot.margin = margin(t = 4, r = 8, b = 6, l = 6))

peak_summary <- do.call(rbind, lapply(split(peak_df, peak_df$model), function(d) {
  qs <- quantile(d$peak_lag, c(0.025, 0.5, 0.975), names = FALSE)
  data.frame(model = as.character(d$model[1]), n_draws = nrow(d),
             median_peak_lag = qs[2], peak_lag_lo95 = qs[1], peak_lag_hi95 = qs[3])
}))

# ==============================================================================
# COMPOSE + SAVE (plain non-bold panel tags; no in-plot titles)
# ==============================================================================
bottom_row <- (p_avg | p_peak) + plot_layout(widths = c(1, 1))
composite <- (p_curve / bottom_row) +
  plot_layout(heights = c(1.15, 1)) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      plot.tag        = element_text(face = "plain", size = 14),
      plot.background = element_rect(fill = "white", color = NA)
    )
  )

pdf_path <- file.path(OUTPUT_DIR, paste0(BASE, ".pdf"))
png_path <- file.path(OUTPUT_DIR, paste0(BASE, ".png"))
ggsave(pdf_path, composite, width = 11.5, height = 9.2, device = cairo_pdf, bg = "white")
ggsave(png_path, composite, width = 11.5, height = 9.2, dpi = 300, bg = "white")

# ==============================================================================
# CSV OUTPUTS (average monthly effect + peak lag; no cumulative)
# ==============================================================================
peak_csv <- transform(peak_summary,
  median_peak_lag = round(median_peak_lag, 1),
  peak_lag_lo95 = round(peak_lag_lo95, 1), peak_lag_hi95 = round(peak_lag_hi95, 1))
write.csv(peak_csv, file.path(OUTPUT_DIR, paste0(BASE, "_peak_lag.csv")), row.names = FALSE)

effect_csv <- avg_df[, c("model", "est", "lo95", "hi95")]
names(effect_csv)[2:4] <- c("avg_monthly_pct", "ci95_lo", "ci95_hi")
effect_csv[, 2:4] <- round(effect_csv[, 2:4], 3)
effect_csv$run <- c(basename(MAIN_RUN_DIR), basename(OUTCOME_RUN_DIR), basename(OUTCOME_RUN_DIR))
write.csv(effect_csv, file.path(OUTPUT_DIR, paste0(BASE, "_effects.csv")), row.names = FALSE)
write.csv(windows[, c("abbrev_state", "total_days", "season_months", "season_share", "use_own")],
          file.path(OUTPUT_DIR, paste0(BASE, "_windows.csv")), row.names = FALSE)

# ==============================================================================
# CAPTION (results-free)
# ==============================================================================
caption <- c(
  paste0(
    "Figure S. Burning-season sensitivity analysis of the lag-response ",
    "relationship between wildfire-related PM2.5 and TB notification rates. ",
    "Penalized-spline distributed-lag model (PM2.5 > ", THRESHOLD, " ug/m3 ",
    "high-exposure days, GFED4.1s), Brazil, Jan 1, 2005 - Dec 31, 2023, with ",
    "municipality, state x year, state x month, and state x pandemic-phase ",
    "fixed effects, a log-population offset, GeneXpert diagnostic coverage, ",
    "temperature and precipitation distributed-lag terms, and Conley spatial ",
    "HAC standard errors (", CONLEY_CUTOFF, " km cutoff). The burning season ",
    "of each state is the window of four consecutive calendar months with the ",
    "largest proportion of the state's high-exposure days over Jan 1, 2003 - Dec 31, ",
    "2023. The sensitivity analysis retained the full exposure history and ",
    "estimated the lag-response separately for TB notified in burning-season ",
    "months and in all other months."
  ),
  "",
  sprintf(paste0(
    "(A) Lag-response curves for TB notified in burning-season months and in ",
    "all other months, each shown with the main analysis for comparison. Lines are the mean percent change in the TB ",
    "notification rate per %d additional high-exposure days at each lag from ",
    "%d to %d months; shaded bands are 95%% Conley confidence intervals. The ",
    "dashed line indicates no effect."), SCALE_PER, MIN_LAG, MAX_LAG),
  "",
  sprintf(paste0(
    "(B) Average monthly effect for each curve: the geometric mean of the ",
    "per-month rate ratios across the %d-%d-month lag window, expressed as ",
    "percent change in the TB notification rate per %d additional ",
    "high-exposure days. The white point is the central estimate; thick bars ",
    "show the 80%% interval and thin bars the 95%% interval, both from Conley ",
    "spatial HAC standard errors. The dashed line indicates no effect."),
    MIN_LAG, MAX_LAG, SCALE_PER),
  "",
  sprintf(paste0(
    "(C) Posterior distribution of the peak lag for each curve, obtained by ",
    "Monte Carlo sampling (N = %s) of the model coefficients, reconstructing ",
    "the lag-response curve for each draw, and taking the argmax. Draws ",
    "without an interior peak (non-positive mean over the window) were ",
    "dropped. Boxplots show the median and interquartile range, with whiskers ",
    "at the 2.5th and 97.5th percentiles; points are a subsample of retained ",
    "draws."), format(N_SIM, big.mark = ","))
)
writeLines(caption, file.path(OUTPUT_DIR, paste0(BASE, "_caption.txt")))

# ==============================================================================
# ACCOMPANYING TEXT (with numbers)
# ==============================================================================
fmt_ci <- function(a) sprintf("%+.1f%% (95%% CI %+.1f to %+.1f)", a$pct_change, a$lo95, a$hi95)
pk <- function(nm) {
  r <- peak_summary[peak_summary$model == nm, ]
  sprintf("%.0f months (95%% interval %.0f-%.0f)", r$median_peak_lag, r$peak_lag_lo95, r$peak_lag_hi95)
}
own <- windows[windows$use_own, ]
win_txt <- paste(sprintf("%s: %s", names(split(own$abbrev_state, own$season_months)),
                         vapply(split(own$abbrev_state, own$season_months),
                                paste, character(1), collapse = ", ")), collapse = "; ")
# share of all high-exposure days (2003-2023, all municipalities) inside the
# state-specific windows
share_in <- with(windows[!is.na(windows$season_share), ],
                 sum(total_days * season_share) / sum(total_days))

acc <- c(
  sprintf("Runs: main %s | outcome split %s.", basename(MAIN_RUN_DIR), basename(OUTCOME_RUN_DIR)),
  "",
  sprintf(paste0(
    "Burning-season windows (states with >= 100 high-exposure days): %s. ",
    "National window (used for %s): %s. The state-specific windows contained ",
    "%.1f%% of all high-exposure days."),
    win_txt, paste(windows$abbrev_state[!windows$use_own], collapse = ", "),
    windows$season_months[!windows$use_own][1], 100 * share_in),
  "",
  sprintf(paste0(
    "Average monthly effect per %d additional high-exposure days: %s for TB ",
    "notified in burning-season months and %s for TB notified in other months ",
    "(ratio of average monthly rate ratios %.3f, 95%% CI %.3f to %.3f; p = %.2f), ",
    "vs %s in the main analysis. Median peak lag %s and %s, vs %s in the main ",
    "analysis."),
    SCALE_PER, fmt_ci(avgs[[OUT_IN]]), fmt_ci(avgs[[OUT_OFF]]),
    con_out$avg_monthly_rr_ratio, con_out$avg_monthly_rr_ratio_lo,
    con_out$avg_monthly_rr_ratio_hi, con_out$p, fmt_ci(avgs[[MAIN_LABEL]]),
    pk(OUT_IN), pk(OUT_OFF), pk(MAIN_LABEL))
)
acc_path <- file.path(OUTPUT_DIR, paste0(BASE, "_accompanying_text.txt"))
writeLines(acc, acc_path)
cat("\n", acc, sep = "\n")

cat("\n==============================================================\n")
cat("Saved to: ", OUTPUT_DIR, "\n")
cat("==============================================================\n")
