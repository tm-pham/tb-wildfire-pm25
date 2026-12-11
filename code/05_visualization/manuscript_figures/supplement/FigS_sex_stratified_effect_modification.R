# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - PM2.5 -> TB lag-response by sex (sex-stratified analysis)
# ---------------------------------------------------------------------------- #
# Description:
#   Sex-stratified summary of the wildfire-PM2.5 -> tuberculosis lag-response,
#   from the two penalized-spline distributed-lag models (one per sex) fitted by
#   04_analysis/threshold/17_sex_stratification/run_sex_stratified_penalized.R.
#
#   Both sexes are fitted with lags 1-36 (MAX_LAG=36, SEX_FIT_ORDER=male / female,
#   one run each) and SHOWN to lag 24. The 1-24 fit put the female curve's peak
#   on the window boundary (lag 24); with 36 lags the curve returns to zero by
#   lag 24, so the 1-24 rise was a boundary artefact. The average monthly
#   effect and the peak-lag search use lags 1-24 of the 36-lag fits.
#
#   Panels (mapped to content in the caption; no in-plot titles):
#     (A) Lag-response curves for male and female TB notifications overlaid on a
#         common axis: mean % change in the TB notification rate per +SCALE_PER
#         high-exposure days at each monthly lag, with 95% Conley CIs.
#     (B) Average monthly effect (geometric mean over the 1-24 month window) per
#         sex on a common axis: point + 80% (thick) and 95% (thin) intervals.
#     (C) Posterior distribution of the peak lag (argmax of the lag-response) per
#         sex: half-boxplot (2.5 / 25 / 50 / 75 / 97.5 quantiles) alongside
#         jittered posterior draws.
#
#   Unlike the age micro-region figure, the two sexes are estimated as SEPARATE
#   stratified fits (no single interaction model / formal interaction test), so
#   the framing is descriptive effect modification.
#
# Inputs (override before sourcing if needed):
#   SEX_RUN_DIRS - named character vector c(male = ..., female = ...) of run
#                  directories of run_sex_stratified_penalized.R (default: the
#                  latest *_k8_lag1_36_{male,female}Only_phaseFE run per sex
#                  under {PANEL_RESULTS}/sex_stratified/)
# Outputs (OUTPUT_DIR; default {FIGURES}/manuscript/Supplementary/
#          FigS_sex_stratified_effect_modification/):
#   FigS_sex_stratified_effect_modification.{pdf,png}
#   FigS_sex_stratified_effect_modification_effects.csv
#   FigS_sex_stratified_effect_modification_peak_lag_quantiles.csv
#   FigS_sex_stratified_effect_modification_caption.txt           (results-free)
#   FigS_sex_stratified_effect_modification_accompanying_text.txt (with numbers)
# ============================================================================ #

source(here::here("00_config/init.R"))
library(patchwork)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

if (!exists("SEX_RUN_DIRS")) {
  .sex_base <- file.path(PANEL_RESULTS, "sex_stratified")
  .all_runs <- list.dirs(.sex_base, recursive = FALSE)
  # One lag-36 run per sex (k = 8). The lag 1-24 runs and the k = 6
  # sensitivity share this folder and are not used here.
  SEX_RUN_DIRS <- vapply(c(male = "male", female = "female"), function(sx) {
    pat   <- sprintf("_sex_exceed25_penalized_k8_lag1_36_%sOnly_phaseFE$", sx)
    cands <- .all_runs[grepl(pat, basename(.all_runs))]
    if (length(cands) == 0) {
      stop("No ", sx, " lag-36 sex_stratified run found under ", .sex_base,
           "\nRun run_sex_stratified_penalized.R with MAX_LAG=36 SEX_FIT_ORDER=", sx,
           ", or set SEX_RUN_DIRS.")
    }
    # Run dirs are timestamp-prefixed (YYYYMMDD_HHMMSS_...), so lexical sort = chronological.
    cands[order(basename(cands))][length(cands)]
  }, character(1))
}
if (!exists("OUTPUT_DIR")) {
  OUTPUT_DIR <- file.path(FIGURES, "manuscript", "Supplementary",
                          "FigS_sex_stratified_effect_modification")
}
BASE_NAME <- "FigS_sex_stratified_effect_modification"

# Sex groups (keys map to lag_response_<key>.rds), labels, and colours.
SEX_KEYS   <- c("male", "female")
SEX_LABELS <- c(male = "Male", female = "Female")
SEX_COLORS <- c(Male = "#2F7F7A", Female = "#C7771A")
label_levels <- unname(SEX_LABELS[SEX_KEYS])        # Male, Female

# Fit parameters (PM2.5 > 25, penalized k = 8, lags 1-36 fitted, Conley 300 km).
# MAX_LAG is the displayed / summarised window; FIT_MAX_LAG the fitted one.
THRESHOLD   <- 25
MIN_LAG     <- 1
MAX_LAG     <- 24
FIT_MAX_LAG <- 36
LAG_K     <- 8
CONLEY_CUTOFF <- 300

# Peak-lag posterior settings (mirror FigS_threshold_peak_lag_distribution.R).
N_SIM                 <- 10000
SEED                  <- 42
PEAK_SEARCH_LAGS      <- c(3, 22)
PEAK_PROMINENCE_RATIO <- 1.0

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
message("Using SEX_RUN_DIRS:\n  ", paste(names(SEX_RUN_DIRS), SEX_RUN_DIRS, sep = ": ", collapse = "\n  "))


# ==============================================================================
# LOAD RESULTS
# ==============================================================================

lag_curves <- list()
avg_rows   <- list()
tail_rows  <- list()
peak_list  <- list()
SCALE_PER  <- NULL

for (k in SEX_KEYS) {
  label <- unname(SEX_LABELS[k])
  lc <- readRDS(locate_in_run(SEX_RUN_DIRS[[k]], paste0("lag_response_", k, ".rds")))
  stopifnot(max(lc$lag) == FIT_MAX_LAG)
  if (is.null(SCALE_PER)) SCALE_PER <- attr(lc, "scale_per")

  # Summaries over the displayed window (lags 1-24) of the 1-36 fit; the
  # unshown tail (lags 25-36) is kept for the accompanying text only.
  a  <- compute_avg(lc, lag_range = c(MIN_LAG, MAX_LAG))
  at <- compute_avg(lc, lag_range = c(MAX_LAG + 1, FIT_MAX_LAG))
  tail_curve <- lc[lc$lag > MAX_LAG, ]
  tail_rows[[label]] <- data.frame(
    group = label, avg = at$pct_change, avg_lo95 = at$lo95, avg_hi95 = at$hi95,
    end_lag = FIT_MAX_LAG,
    end_pct = tail_curve$pct_change[tail_curve$lag == FIT_MAX_LAG],
    end_lo95 = tail_curve$pct_change_lower[tail_curve$lag == FIT_MAX_LAG],
    end_hi95 = tail_curve$pct_change_upper[tail_curve$lag == FIT_MAX_LAG],
    min_tail_pct = min(tail_curve$pct_change),
    stringsAsFactors = FALSE
  )

  avg_rows[[label]] <- data.frame(
    group = label, est = a$pct_change,
    lo80 = a$lo80, hi80 = a$hi80, lo95 = a$lo95, hi95 = a$hi95,
    stringsAsFactors = FALSE
  )

  # search_range selects lags by value, so the full 1-36 curve is passed.
  pk <- simulate_peaks(lc, N_SIM, SEED,
                       search_range         = PEAK_SEARCH_LAGS,
                       prominence_threshold = PEAK_PROMINENCE_RATIO)
  pk_keep <- pk[!pk$low_prominence, , drop = FALSE]
  cat(sprintf("[%s] kept %d / %d peak draws (median peak lag = %.1f mo)\n",
              label, nrow(pk_keep), nrow(pk), median(pk_keep$peak_lag)))
  pk_keep$group <- label
  peak_list[[label]] <- pk_keep

  lc_show <- as.data.frame(lc)[lc$lag <= MAX_LAG, ]
  lc_show$group <- label
  lag_curves[[label]] <- lc_show
}
tail_df <- do.call(rbind, tail_rows)

avg_df <- do.call(rbind, avg_rows)
avg_df$group <- factor(avg_df$group, levels = rev(label_levels))  # Male at top

lag_df <- do.call(rbind, lag_curves)
lag_df$group <- factor(lag_df$group, levels = label_levels)

draws_df <- do.call(rbind, peak_list)
draws_df$group <- factor(draws_df$group, levels = label_levels)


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
    legend.text       = element_text(size = 12)
  )

y_lab <- sprintf("%% change in TB notification rate\nper +%d high-exposure days", SCALE_PER)


# ==============================================================================
# PANEL A: LAG-RESPONSE OVERLAY (male vs female, common axis)
# ==============================================================================

p_lag <- ggplot(lag_df, aes(x = lag, y = pct_change, color = group, fill = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 1.5) +
  scale_color_manual(values = SEX_COLORS, breaks = label_levels) +
  scale_fill_manual(values = SEX_COLORS, breaks = label_levels, guide = "none") +
  scale_x_continuous(breaks = seq(0, MAX_LAG, by = 6)) +
  labs(x = "Lag (months)", y = y_lab) +
  theme_fig


# ==============================================================================
# PANEL B: AVERAGE MONTHLY EFFECT (common axis; 80% thick + 95% thin)
# ==============================================================================

p_avg <- ggplot(avg_df, aes(x = est, y = group, color = group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbar(aes(xmin = lo95, xmax = hi95), width = 0.12, linewidth = 0.5,
                orientation = "y") +
  geom_linerange(aes(xmin = lo80, xmax = hi80), linewidth = 1.8) +
  geom_point(shape = 21, size = 3.4, fill = "white", stroke = 1.0) +
  scale_color_manual(values = SEX_COLORS, guide = "none") +
  labs(
    x = sprintf("Average monthly %% change in TB notification rate\nper +%d high-exposure days",
                SCALE_PER),
    y = NULL
  ) +
  theme_fig +
  theme(plot.margin = margin(t = 6, r = 10, b = 6, l = 6))


# ==============================================================================
# PANEL C: PEAK-LAG POSTERIOR DISTRIBUTION (half-boxplot + jittered draws)
# ==============================================================================

draws_df$x_num <- as.numeric(draws_df$group)

JITTER_N <- min(1000, nrow(draws_df) / length(label_levels))
draws_jitter <- do.call(rbind, lapply(
  split(draws_df, draws_df$group),
  function(d) if (nrow(d) > JITTER_N) d[sample.int(nrow(d), JITTER_N), ] else d
))

BOX_MIN_HEIGHT <- 0.4
box_stats <- do.call(rbind, lapply(
  split(draws_df, draws_df$group),
  function(d) {
    qs  <- quantile(d$peak_lag, probs = c(0.025, 0.25, 0.5, 0.75, 0.975), names = FALSE)
    ylo <- qs[2]; ymid <- qs[3]; yhi <- qs[4]
    if (yhi - ylo < BOX_MIN_HEIGHT) {
      ylo <- ymid - BOX_MIN_HEIGHT / 2
      yhi <- ymid + BOX_MIN_HEIGHT / 2
    }
    data.frame(group = d$group[1], x_num = as.numeric(d$group[1]),
               ymin = qs[1], ylo = ylo, ymid = ymid, yhi = yhi, ymax = qs[5])
  }
))
box_stats$group <- factor(box_stats$group, levels = label_levels)

BOX_HALF_WIDTH <- 0.10
BOX_GAP        <- 0.02
BOX_CENTER     <- -(BOX_HALF_WIDTH + BOX_GAP)
JIT_CENTER     <-  BOX_HALF_WIDTH + BOX_GAP
JIT_HALF_WIDTH <- 0.05
CAP_HALF       <- BOX_HALF_WIDTH * 0.45

p_peak <- ggplot() +
  geom_segment(data = box_stats,
               aes(x = x_num + BOX_CENTER, xend = x_num + BOX_CENTER,
                   y = ymin, yend = ymax, color = group), linewidth = 0.5) +
  geom_segment(data = box_stats,
               aes(x = x_num + BOX_CENTER - CAP_HALF, xend = x_num + BOX_CENTER + CAP_HALF,
                   y = ymin, yend = ymin, color = group), linewidth = 0.5) +
  geom_segment(data = box_stats,
               aes(x = x_num + BOX_CENTER - CAP_HALF, xend = x_num + BOX_CENTER + CAP_HALF,
                   y = ymax, yend = ymax, color = group), linewidth = 0.5) +
  geom_rect(data = box_stats,
            aes(xmin = x_num + BOX_CENTER - BOX_HALF_WIDTH,
                xmax = x_num + BOX_CENTER + BOX_HALF_WIDTH,
                ymin = ylo, ymax = yhi, fill = group),
            color = "gray25", linewidth = 0.4, alpha = 0.9) +
  geom_segment(data = box_stats,
               aes(x = x_num + BOX_CENTER - BOX_HALF_WIDTH,
                   xend = x_num + BOX_CENTER + BOX_HALF_WIDTH,
                   y = ymid, yend = ymid), color = "gray15", linewidth = 0.7) +
  geom_jitter(data = draws_jitter,
              aes(x = x_num + JIT_CENTER, y = peak_lag, color = group),
              width = JIT_HALF_WIDTH, height = 0.25, alpha = 0.30, size = 0.55) +
  scale_fill_manual(values = SEX_COLORS, guide = "none") +
  scale_color_manual(values = SEX_COLORS, guide = "none") +
  scale_x_continuous(breaks = seq_along(label_levels), labels = label_levels,
                     limits = c(0.5, length(label_levels) + 0.5),
                     expand = expansion(mult = 0)) +
  scale_y_continuous(breaks = pretty(c(MIN_LAG, MAX_LAG), n = 8)) +
  coord_cartesian(ylim = c(MIN_LAG - 0.5, MAX_LAG + 0.5)) +
  labs(x = NULL, y = "Peak lag (months)") +
  theme_fig +
  theme(plot.margin = margin(t = 6, r = 8, b = 6, l = 8))


# ==============================================================================
# COMPOSE + SAVE (plain non-bold panel tags; no in-plot titles)
# ==============================================================================
# (A) spans the top row; (B) average effect and (C) peak-lag share the bottom.
# free() the forest's left side so its categorical y-labels do not stretch the
# bottom row's shared y-gutter.
composite <- (p_lag / (patchwork::free(p_avg, side = "l") | p_peak)) +
  plot_layout(heights = c(1, 0.85), guides = "collect") +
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
ggsave(pdf_path, composite, width = 11, height = 8, device = cairo_pdf, bg = "white")
ggsave(png_path, composite, width = 11, height = 8, dpi = FIGURE_DPI, bg = "white")
message("Saved figure: ", pdf_path)


# ==============================================================================
# EFFECTS CSV (average monthly + peak, lags 1-24 of the 1-36 fits, per sex)
# ==============================================================================

peak_q <- do.call(rbind, lapply(label_levels, function(label) {
  d  <- draws_df[draws_df$group == label, ]
  qs <- quantile(d$peak_lag, probs = c(0.025, 0.25, 0.5, 0.75, 0.975), names = FALSE)
  data.frame(sex = label, n_draws = nrow(d),
             median_peak_lag = qs[3], q25 = qs[2], q75 = qs[4],
             q025 = qs[1], q975 = qs[5], IQR_peak_lag = qs[4] - qs[2],
             stringsAsFactors = FALSE)
}))
num_cols <- setdiff(names(peak_q), c("sex", "n_draws"))
peak_q[num_cols] <- lapply(peak_q[num_cols], round, 2)
write.csv(peak_q, file.path(OUTPUT_DIR, paste0(BASE_NAME, "_peak_lag_quantiles.csv")),
          row.names = FALSE)

effect_rows <- lapply(label_levels, function(label) {
  a   <- avg_df[avg_df$group == label, ]
  pq  <- peak_q[peak_q$sex == label, ]
  lc  <- lag_curves[[label]]
  pk  <- lc[which.max(lc$pct_change), ]
  data.frame(
    sex              = label,
    avg_monthly_pct  = a$est,
    avg_lo80 = a$lo80, avg_hi80 = a$hi80,
    avg_lo95 = a$lo95, avg_hi95 = a$hi95,
    lag_window       = sprintf("%d-%d (fitted %d-%d)", MIN_LAG, MAX_LAG, MIN_LAG, FIT_MAX_LAG),
    point_peak_lag   = pk$lag,
    peak_pct = pk$pct_change, peak_lo95 = pk$pct_change_lower, peak_hi95 = pk$pct_change_upper,
    median_peak_lag  = pq$median_peak_lag,
    peak_lag_q025    = pq$q025, peak_lag_q975 = pq$q975,
    stringsAsFactors = FALSE
  )
})
effect_csv <- do.call(rbind, effect_rows)
num_cols <- setdiff(names(effect_csv), c("sex", "lag_window"))
effect_csv[num_cols] <- lapply(effect_csv[num_cols], round, 3)
write.csv(effect_csv, file.path(OUTPUT_DIR, paste0(BASE_NAME, "_effects.csv")),
          row.names = FALSE)
message("Saved effects table.")


# ==============================================================================
# RESULTS-FREE CAPTION
# ==============================================================================

# Fitted outcome window: lags 1-36 need 36 months of exposure history from
# Jan 2003, so the first fitted month is Jan 2006 (one year later than the
# 1-24 primary model's Jan 2005).
FIT_PERIOD <- "Jan 1, 2006 – Dec 31, 2023"

caption <- c(
  paste0(
    "Figure S. Effect modification of the association between wildfire-related ",
    "PM2.5 and TB notifications by sex, Brazil, ", FIT_PERIOD, ". Estimates are ",
    "from two penalized-spline distributed-lag models fitted separately to male ",
    "and female TB notifications (penalized P-spline lag basis, k = ", LAG_K,
    "; exposure: monthly number of days with GFED4.1s wildfire-related PM2.5 > ",
    THRESHOLD, " ug/m3), each with municipality, state-by-year, state-by-month ",
    "and state-by-pandemic-phase fixed effects, temperature and precipitation lag ",
    "terms, the proportion of GeneXpert diagnoses and a log sex-specific ",
    "population offset; confidence intervals use Conley spatial HAC standard ",
    "errors (", CONLEY_CUTOFF, " km cutoff). Both models were fitted with lags ",
    MIN_LAG, "-", FIT_MAX_LAG, " months and are shown for lags ", MIN_LAG, "-",
    MAX_LAG, ". Cases with missing or indeterminate sex are excluded. ",
    sprintf(paste0(
      "(A) Lag-response for male and female notifications: percent change in the ",
      "TB notification rate per %d additional high-exposure days at each monthly ",
      "lag; shaded bands are 95%% confidence intervals. "), SCALE_PER),
    sprintf(paste0(
      "(B) Average monthly effect over lags %d-%d per sex; thick bars are 80%% and ",
      "thin bars 95%% confidence intervals. "), MIN_LAG, MAX_LAG),
    sprintf(paste0(
      "(C) Posterior distribution of the peak lag: for each sex, %s coefficient ",
      "vectors were drawn from the posterior of the fit and the peak lag of each ",
      "draw is the lag with the largest effect within lags %d-%d. Half-boxplots ",
      "show the 25th, 50th (thick line) and 75th percentiles, whiskers the 2.5th ",
      "and 97.5th percentiles; points show a subsample of the draws. "),
      format(N_SIM, big.mark = ","), PEAK_SEARCH_LAGS[1], PEAK_SEARCH_LAGS[2]),
    "The dashed line indicates no effect."
  )
)
caption_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, "_caption.txt"))
writeLines(caption, caption_path)
message("Saved caption: ", caption_path)


# ==============================================================================
# ACCOMPANYING TEXT (descriptive + injected-number interpretation; unbroken lines)
# ==============================================================================

m  <- effect_csv[effect_csv$sex == "Male", ]
f  <- effect_csv[effect_csv$sex == "Female", ]
mt <- tail_df[tail_df$group == "Male", ]
ft <- tail_df[tail_df$group == "Female", ]
# 1 decimal, no "-0.0".
pe  <- function(x) { r <- sprintf("%+.1f", x); sub("^-0\\.0$", "0.0", sub("^\\+", "+", r)) }
ci  <- function(est, lo, hi) sprintf("%s%% (95%% CI %.1f to %.1f)", pe(est), lo, hi)
ci2 <- function(est, lo, hi) sprintf("%s%%, 95%% CI %.1f to %.1f", pe(est), lo, hi)  # inside parentheses

acc <- c(
  paste0(
    "Sex. We refitted the primary model separately for male and female TB ",
    "notifications, each with a sex-specific population offset. To keep the end ",
    "of the lag window from distorting the curves, both models were fitted with ",
    "lags ", MIN_LAG, "-", FIT_MAX_LAG, " months and summarised over lags ",
    MIN_LAG, "-", MAX_LAG, " (outcome months ", FIT_PERIOD, "). The average ",
    "monthly effect per ", SCALE_PER, " additional high-exposure days was ",
    ci(m$avg_monthly_pct, m$avg_lo95, m$avg_hi95), " in men and ",
    ci(f$avg_monthly_pct, f$avg_lo95, f$avg_hi95), " in women. The lag-response ",
    "peaked at ", m$point_peak_lag, " months in men (",
    ci2(m$peak_pct, m$peak_lo95, m$peak_hi95), ") and ", f$point_peak_lag,
    " months in women (", ci2(f$peak_pct, f$peak_lo95, f$peak_hi95), "), with ",
    "posterior median peak lags of ", m$median_peak_lag, " and ", f$median_peak_lag,
    " months. The two strata were fitted separately, so we report no formal ",
    "interaction test; the estimates were similar in size, shape and timing."
  ),
  "",
  paste0(
    "Lags ", MAX_LAG + 1, "-", FIT_MAX_LAG, " (not shown) averaged ",
    ci(mt$avg, mt$avg_lo95, mt$avg_hi95), " per month in men and ",
    ci(ft$avg, ft$avg_lo95, ft$avg_hi95), " in women. Both curves rose again at ",
    "the last lags (lag ", FIT_MAX_LAG, ": men ",
    ci2(mt$end_pct, mt$end_lo95, mt$end_hi95), ", women ",
    ci2(ft$end_pct, ft$end_lo95, ft$end_hi95), "). In the lag 1-24 fits the ",
    "female curve likewise rose at lag 24, so this rise follows the end of the ",
    "fitted window and is not interpreted as a late effect."
  )
)
acc_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, "_accompanying_text.txt"))
writeLines(acc, acc_path)
message("Saved accompanying text: ", acc_path)


cat("\n==============================================================\n")
cat("DONE:", BASE_NAME, "\n")
cat("Runs used:", paste(basename(SEX_RUN_DIRS), collapse = "\n           "), "\n")
cat("Outputs :", OUTPUT_DIR, "\n")
cat("==============================================================\n")
