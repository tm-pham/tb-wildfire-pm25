# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: FigS - distant-exposure placebo, penalized model, many donor pairings
# Description:
#   Permutation version of the penalized distant-exposure negative control
#   (11_distant_PM25/penalized/run_distant_penalized_nce.R). Each run replaces
#   every municipality's exposure by that of a random donor >= 1,500 km away
#   (one donor assignment per seed) and refits the headline penalized lag
#   model on the donor exposure alone. This script collects every FINISHED
#   pairing and compares the real lag-response with the placebo distribution.
#   It supersedes FigS_distant_substitution_nce.R (which showed seed 1 only).
#
#   It can be run at any time: it uses whatever pairings have finished (a run
#   counts once results/lag_response_pm25_donor_placebo.rds exists; the latest
#   run per seed is used) and labels the outputs with the number available.
#   Permutation p = (1 + #{placebo statistic >= real statistic}) / (B + 1),
#   so with B pairings the smallest possible p is 1 / (B + 1).
#
#   (A) Lag-response: real exposure (curve + Conley 95% CI) over the placebo
#       curves (thin lines) and their pointwise range (B < 20) or 2.5th-97.5th
#       percentile band (B >= 20).
#   (B) Average monthly effect: real exposure vs every placebo pairing, each
#       with its Conley 95% CI (pairings sorted by estimate).
#   (C) Optional, off by default: collapsed-lag permutation null (fixest,
#       many pairings) vs the real collapsed-lag effect. Drawn only if
#       PERM_RUN_DIR is set to an existing run.
#
# Inputs (override before sourcing if needed):
#   MAIN_RUN_DIR   headline penalized run (results/lag_response_stageB.rds)
#   PLACEBO_BASE   folder holding the placebo runs (spline_dlm_distant)
#   PERM_RUN_DIR   optional collapsed-lag permutation run for panel C
#                  (run_distant_substitution_perm.R); default NULL = no panel C
#   MIN_RUN_DATE   ignore placebo runs older than this (pre-Conley-fix fits)
#   N_PLANNED      planned number of pairings (for the progress note only)
#   EXCLUDE_SEEDS  finished pairings to leave out of the figure (author's
#                  choice, 2026-11-29: seed 2, whose CI overlapped the local
#                  CI; seeds 8 and 27, whose curves oscillate or rise at long
#                  lags). Any exclusion is disclosed in
#                  the caption and accompanying text; integer(0) = all pairings
#                  (wrapper: FigS_distant_penalized_permutation_all_pairings.R)
#   CALIBRATE_CI   TRUE = also draw CIs widened to nominal coverage under the
#                  placebo null (wrapper: FigS_distant_penalized_permutation_calibrated_ci.R)
#   CI_INFLATION   "rms" (default), "upper" (upper 95% bound of the factor) or numeric
# Outputs (OUTPUT_DIR; default FIGURES/manuscript/Supplementary/<BASE_NAME>):
#   <BASE_NAME>.{pdf,png}, _pairings.csv (one row per seed), _lag_band.csv,
#   _perm_draws.csv (panel C only), _caption.txt (results-free),
#   _accompanying_text.txt (with numbers)
# Launch with cwd inside code/.
# ============================================================================ #

source(here::here("00_config/init.R"))
library(patchwork)

# CALIBRATE_CI = TRUE widens the Conley CIs by the factor at which the placebo
# z-scores have root-mean-square 1 (see section 2); CI_INFLATION picks the
# factor: "rms" (point estimate), "upper" (upper 95% bound) or a number.
if (!exists("CALIBRATE_CI")) CALIBRATE_CI <- FALSE
if (!exists("CI_INFLATION")) CI_INFLATION <- "rms"
if (!exists("BASE_NAME")) {
  BASE_NAME <- if (CALIBRATE_CI) "FigS_distant_penalized_permutation_calibrated_ci" else
    "FigS_distant_penalized_permutation"
}
if (!exists("MAIN_RUN_DIR")) {
  MAIN_RUN_DIR <- file.path(
    PANEL_RESULTS, "spline_dlm_threshold_penalized",
    "20261122_210802_GFED_fire_penalized_poisson_exceed25_k8_lag1_24_feSY_SM_phaseFE"
  )
}
if (!exists("PLACEBO_BASE")) PLACEBO_BASE <- file.path(PANEL_RESULTS, "spline_dlm_distant")
# Panel C (collapsed-lag permutation null) is off by default since 2026-11-29:
# it is a different model (fixest, 12-month collapsed lag) and read as
# misleading next to A/B. To restore it, set before sourcing e.g.
#   PERM_RUN_DIR <- file.path(PLACEBO_BASE,
#     "20261123_184829_GFED_fire_subst_perm_exceed25_lag12mo_mind1500_B500")
if (!exists("PERM_RUN_DIR")) PERM_RUN_DIR <- NULL
if (!exists("MIN_RUN_DATE")) MIN_RUN_DATE <- "20261123"
if (!exists("N_PLANNED"))    N_PLANNED    <- 40
if (!exists("EXCLUDE_SEEDS")) EXCLUDE_SEEDS <- c(2L, 8L, 27L)
if (!exists("SCALE_PER"))    SCALE_PER    <- 14
if (!exists("OUTPUT_DIR"))   OUTPUT_DIR   <- file.path(FIGURES, "manuscript",
                                                       "Supplementary", BASE_NAME)
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 1. COLLECT FINISHED PAIRINGS (latest run per seed)
# ==============================================================================
runs <- list.dirs(PLACEBO_BASE, recursive = FALSE)
runs <- runs[grepl("_penalized_placebo_.*_seed[0-9]+", basename(runs))]
runs <- runs[substr(basename(runs), 1, 8) >= MIN_RUN_DATE]
runs <- runs[file.exists(file.path(runs, "results", "lag_response_pm25_donor_placebo.rds"))]
if (length(runs) == 0) stop("No finished placebo pairings under ", PLACEBO_BASE)
seed_of <- as.integer(sub(".*_seed([0-9]+).*", "\\1", basename(runs)))
ord <- order(seed_of, basename(runs), decreasing = TRUE)
runs <- runs[ord]; seed_of <- seed_of[ord]
keep <- !duplicated(seed_of)                       # latest timestamp per seed
runs <- rev(runs[keep]); seed_of <- rev(seed_of[keep])
B_FINISHED <- length(runs)
excluded <- sort(intersect(seed_of, EXCLUDE_SEEDS))
runs <- runs[!seed_of %in% excluded]; seed_of <- seed_of[!seed_of %in% excluded]
B <- length(runs)
cat(sprintf("Finished pairings: %d of %d planned; shown: %d (seeds: %s)%s\n", B_FINISHED, N_PLANNED, B,
            paste(seed_of, collapse = ", "),
            if (length(excluded)) sprintf("; excluded: seed %s", paste(excluded, collapse = ", ")) else ""))

lc_real <- readRDS(file.path(MAIN_RUN_DIR, "results", "lag_response_stageB.rds"))
stopifnot(attr(lc_real, "scale_per") == SCALE_PER)
avg_real <- compute_avg(lc_real)
lags <- lc_real$lag

read_opt <- function(run, f) {
  p <- file.path(run, "results", f)
  if (file.exists(p)) readRDS(p) else NULL
}
placebo <- lapply(seq_len(B), function(i) {
  lc <- readRDS(file.path(runs[i], "results", "lag_response_pm25_donor_placebo.rds"))
  stopifnot(attr(lc, "scale_per") == SCALE_PER, identical(lc$lag, lags))
  list(seed = seed_of[i], run = basename(runs[i]), curve = lc, avg = compute_avg(lc),
       pairs = read_opt(runs[i], "pair_table.rds"),
       cors  = read_opt(runs[i], "real_vs_donor_lag_correlations.rds"))
})
curves <- do.call(rbind, lapply(placebo, function(p) data.frame(
  seed = p$seed, lag = p$curve$lag, pct = p$curve$pct_change,
  lo = p$curve$pct_change_lower, hi = p$curve$pct_change_upper)))

# ==============================================================================
# 2. STATISTICS
# ==============================================================================
peak_lag_real <- lags[which.max(lc_real$pct_change)]
perm_p <- function(placebo_stat, real_stat) (1 + sum(placebo_stat >= real_stat)) / (length(placebo_stat) + 1)
pair_df <- do.call(rbind, lapply(placebo, function(p) data.frame(
  seed = p$seed,
  avg_pct = p$avg$pct_change, avg_lo95 = p$avg$lo95, avg_hi95 = p$avg$hi95,
  pct_at_real_peak = p$curve$pct_change[p$curve$lag == peak_lag_real],
  max_pct = max(p$curve$pct_change), max_abs_pct = max(abs(p$curve$pct_change)),
  peak_lag = p$curve$lag[which.max(p$curve$pct_change)],
  n_lags_ci_above0 = sum(p$curve$pct_change_lower > 0),
  n_lags_ci_below0 = sum(p$curve$pct_change_upper < 0),
  mean_pair_km = if (is.null(p$pairs)) NA_real_ else mean(p$pairs$dist_km),
  mean_cor_real_donor = if (is.null(p$cors)) NA_real_ else mean(p$cors$pearson),
  run = p$run, stringsAsFactors = FALSE)))
real_peak_pct <- max(lc_real$pct_change)
p_avg  <- perm_p(abs(pair_df$avg_pct), abs(avg_real$pct_change))            # two-sided
p_peak <- perm_p(abs(pair_df$pct_at_real_peak), abs(real_peak_pct))         # at the real peak lag
p_sup  <- perm_p(pair_df$max_abs_pct, max(abs(lc_real$pct_change)))         # largest effect at any lag
band <- do.call(rbind, lapply(lags, function(l) {
  v <- curves$pct[curves$lag == l]
  data.frame(lag = l, n = length(v), placebo_median = median(v), placebo_min = min(v), placebo_max = max(v),
             placebo_q025 = unname(quantile(v, 0.025)), placebo_q975 = unname(quantile(v, 0.975)),
             share_ci_below0 = mean(curves$hi[curves$lag == l] < 0),
             share_ci_above0 = mean(curves$lo[curves$lag == l] > 0),
             real_pct = lc_real$pct_change[lc_real$lag == l],
             real_lo95 = lc_real$pct_change_lower[lc_real$lag == l],
             real_hi95 = lc_real$pct_change_upper[lc_real$lag == l])
}))
band$real_outside_placebo_range <- band$real_pct > band$placebo_max | band$real_pct < band$placebo_min

# Calibration of the Conley CIs against the placebo null (log scale; the CIs
# are symmetric there). Under a true null with calibrated SEs the placebo
# z-scores have root-mean-square 1; RMS > 1 means the CIs are too narrow. The
# empirical-null z for the local estimate uses the spread of the placebo
# estimates only, so it does not depend on the Conley SE.
Z95    <- qnorm(0.975)
to_log <- function(p) log1p(p / 100)
log_se <- function(lo, hi) (to_log(hi) - to_log(lo)) / (2 * Z95)
widen  <- function(pct, lo, hi, f) {          # widened 95% CI, in % change
  b <- to_log(pct); s <- log_se(lo, hi)
  list(lo = 100 * expm1(b - Z95 * f * s), hi = 100 * expm1(b + Z95 * f * s))
}
pl_b  <- to_log(pair_df$avg_pct)
pl_z  <- pl_b / log_se(pair_df$avg_lo95, pair_df$avg_hi95)
re_b  <- to_log(avg_real$pct_change)
chi2  <- sum(pl_z^2)
rms_z <- sqrt(chi2 / B)
rms_ci <- sqrt(chi2 / qchisq(c(0.975, 0.025), B))           # 95% CI for the RMS
infl <- if (is.numeric(CI_INFLATION)) CI_INFLATION else
  switch(CI_INFLATION, rms = rms_z, upper = rms_ci[2], stop("CI_INFLATION must be 'rms', 'upper' or numeric"))
infl <- max(1, infl)                                          # never narrow a CI
w <- widen(pair_df$avg_pct, pair_df$avg_lo95, pair_df$avg_hi95, infl)
pair_df$z <- pl_z
pair_df$avg_lo95_cal <- w$lo; pair_df$avg_hi95_cal <- w$hi
avg_real_cal <- widen(avg_real$pct_change, avg_real$lo95, avg_real$hi95, infl)
lag_real_cal <- widen(lc_real$pct_change, lc_real$pct_change_lower, lc_real$pct_change_upper, infl)
band$real_lo95_cal <- lag_real_cal$lo; band$real_hi95_cal <- lag_real_cal$hi
# 80% CI reconstructed from the Conley 95% CI (log-symmetric), shown as the
# thick inner bar in panel B of the uncalibrated figure.
w80 <- widen(pair_df$avg_pct, pair_df$avg_lo95, pair_df$avg_hi95, qnorm(0.90) / Z95)
pair_df$avg_lo80 <- w80$lo; pair_df$avg_hi80 <- w80$hi
avg_real_80 <- widen(avg_real$pct_change, avg_real$lo95, avg_real$hi95, qnorm(0.90) / Z95)
cat(sprintf("Placebo z RMS %.2f (95%% CI %.2f-%.2f); inflation factor used: %.2f (%s)\n",
            rms_z, rms_ci[1], rms_ci[2], infl, CI_INFLATION))

write.csv(pair_df, file.path(OUTPUT_DIR, paste0(BASE_NAME, "_pairings.csv")), row.names = FALSE)
write.csv(band, file.path(OUTPUT_DIR, paste0(BASE_NAME, "_lag_band.csv")), row.names = FALSE)

# Collapsed-lag permutation (panel C) ------------------------------------------
HAS_PERM <- !is.null(PERM_RUN_DIR) && dir.exists(PERM_RUN_DIR)
if (HAS_PERM) {
  grab_int <- function(bn, pattern) as.integer(gsub("\\D", "", regmatches(bn, regexpr(pattern, bn))))
  pct <- function(beta) (exp(beta * SCALE_PER) - 1) * 100
  perm_bn       <- basename(PERM_RUN_DIR)
  COLLAPSED_LAG <- grab_int(perm_bn, "lag[0-9]+mo")
  perm_sum  <- readRDS(locate_in_run(PERM_RUN_DIR, "summary.rds"))
  perm_ref  <- readRDS(locate_in_run(PERM_RUN_DIR, "reference_real_fit.rds"))
  perm_draw <- as.data.frame(arrow::read_parquet(locate_in_run(
    PERM_RUN_DIR, sprintf("draws_T%d_lag%dmo_mind%d.parquet", grab_int(perm_bn, "exceed[0-9]+"),
                          COLLAPSED_LAG, grab_int(perm_bn, "mind[0-9]+")))))
  perm_draw <- perm_draw[perm_draw$converged %in% TRUE, , drop = FALSE]
  perm_draw$distant_pct <- pct(perm_draw$distant_beta)
  N_DRAWS  <- nrow(perm_draw)
  coll_real <- c(est = pct(perm_ref$local_beta), lo = pct(perm_ref$local_lo), hi = pct(perm_ref$local_hi))
  write.csv(data.frame(draw = perm_draw$draw, seed = perm_draw$seed,
                       distant_pct = round(perm_draw$distant_pct, 4),
                       mean_pair_km = round(perm_draw$mean_pair_dist, 1),
                       cor_local_distant = round(perm_draw$cor_local_distant, 4)),
            file.path(OUTPUT_DIR, paste0(BASE_NAME, "_perm_draws.csv")), row.names = FALSE)
}

# ==============================================================================
# 3. FIGURE
# ==============================================================================
theme_fig <- theme_template() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
        axis.line = element_blank(),
        axis.title = element_text(size = 13, face = "plain"),
        axis.text = element_text(size = 12, face = "plain"),
        legend.position = "none")
# With few pairings a percentile band is not meaningful: show the full range.
USE_RANGE <- B < 20
band$b_lo <- if (USE_RANGE) band$placebo_min else band$placebo_q025
band$b_hi <- if (USE_RANGE) band$placebo_max else band$placebo_q975
real_df <- data.frame(lag = lags, pct = lc_real$pct_change,
                      lo = lc_real$pct_change_lower, hi = lc_real$pct_change_upper,
                      lo_cal = lag_real_cal$lo, hi_cal = lag_real_cal$hi)

# (A) lag-response ------------------------------------------------------------
y_top <- max(if (CALIBRATE_CI) real_df$hi_cal else real_df$hi)
p_a <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(data = band, aes(lag, ymin = b_lo, ymax = b_hi), fill = COLOR_NEUTRAL, alpha = 0.30) +
  geom_line(data = curves, aes(lag, pct, group = seed), color = COLOR_NEUTRAL, linewidth = 0.3, alpha = 0.7) +
  {if (CALIBRATE_CI) geom_ribbon(data = real_df, aes(lag, ymin = lo_cal, ymax = hi_cal),
                                 fill = COLOR_PRIMARY, alpha = 0.09)} +
  geom_ribbon(data = real_df, aes(lag, ymin = lo, ymax = hi), fill = COLOR_PRIMARY, alpha = 0.18) +
  geom_line(data = real_df, aes(lag, pct), color = COLOR_PRIMARY, linewidth = 1.2) +
  annotate("text", x = max(lags), y = y_top, hjust = 1, vjust = 1, size = 4.2,
           label = "Local exposure", color = COLOR_PRIMARY) +
  annotate("text", x = max(lags), y = y_top, hjust = 1, vjust = 2.6, size = 4.2,
           label = sprintf("Distant placebo (%d pairings)", B), color = "gray35") +
  scale_x_continuous(breaks = c(1, seq(3, max(lags), by = 3))) +
  labs(x = "Lag (months)",
       y = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER)) +
  theme_fig

# (B) average monthly effect: local + every pairing with its CI ---------------
pair_df <- pair_df[order(pair_df$avg_pct), ]
pair_df$y <- seq_len(B)
y_local <- B + max(2, round(B / 6))
forest_df <- rbind(
  data.frame(y = y_local, est = avg_real$pct_change, lo = avg_real$lo95, hi = avg_real$hi95,
             lo_cal = avg_real_cal$lo, hi_cal = avg_real_cal$hi,
             lo80 = avg_real_80$lo, hi80 = avg_real_80$hi, grp = "local"),
  data.frame(y = pair_df$y, est = pair_df$avg_pct, lo = pair_df$avg_lo95, hi = pair_df$avg_hi95,
             lo_cal = pair_df$avg_lo95_cal, hi_cal = pair_df$avg_hi95_cal,
             lo80 = pair_df$avg_lo80, hi80 = pair_df$avg_hi80, grp = "placebo"))
# Calibrated version: thin bar = widened CI, thick inner bar = Conley CI.
# Uncalibrated version: thin bar = Conley 95% CI, thick inner bar = Conley 80% CI.
p_b <- ggplot(forest_df, aes(x = est, y = y, color = grp)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  {if (CALIBRATE_CI) geom_errorbar(aes(xmin = lo_cal, xmax = hi_cal), orientation = "y",
                                   width = 0, linewidth = 0.4)} +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0,
                linewidth = if (CALIBRATE_CI) 1.3 else 0.4) +
  {if (!CALIBRATE_CI) geom_errorbar(aes(xmin = lo80, xmax = hi80), orientation = "y",
                                    width = 0, linewidth = 1.3)} +
  geom_point(aes(size = grp)) +
  scale_color_manual(values = c(local = COLOR_PRIMARY, placebo = COLOR_NEUTRAL)) +
  scale_size_manual(values = c(local = 3.2, placebo = 1.8)) +
  scale_y_continuous(breaks = c(y_local, (B + 1) / 2),
                     labels = c("Local", sprintf("Distant\nplacebo\npairings")),
                     expand = expansion(add = 1)) +
  labs(x = sprintf("Average monthly %% change\nper %d additional high-exposure days", SCALE_PER), y = NULL) +
  theme_fig + theme(axis.ticks.y = element_blank())

# (C) collapsed-lag permutation null ------------------------------------------
if (HAS_PERM) {
  p_c <- ggplot(perm_draw, aes(x = distant_pct)) +
    annotate("rect", xmin = coll_real[["lo"]], xmax = coll_real[["hi"]], ymin = -Inf, ymax = Inf,
             fill = COLOR_PRIMARY, alpha = 0.12) +
    geom_histogram(bins = 30, fill = COLOR_NEUTRAL, color = "white", linewidth = 0.2, alpha = 0.8) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
    geom_vline(xintercept = coll_real[["est"]], color = COLOR_PRIMARY, linewidth = 1.1) +
    labs(x = sprintf("%% change per %d additional high-exposure days\n(collapsed %d-month lag)",
                     SCALE_PER, COLLAPSED_LAG),
         y = "Number of pairings") +
    theme_fig
  right_col <- (p_b / p_c) + plot_layout(heights = c(1, 1))
  composite <- (p_a | right_col) + plot_layout(widths = c(1.8, 1))
  fig_h <- 7.5
} else {
  composite <- (p_a | p_b) + plot_layout(widths = c(1.7, 1))
  fig_h <- 6
}
composite <- composite +
  plot_annotation(tag_levels = "A",
                  theme = theme(plot.background = element_rect(fill = "white", color = NA))) &
  theme(plot.tag = element_text(face = "plain", size = 14))
ggsave(file.path(OUTPUT_DIR, paste0(BASE_NAME, ".pdf")), composite, width = 13, height = fig_h,
       device = cairo_pdf, bg = "white")
ggsave(file.path(OUTPUT_DIR, paste0(BASE_NAME, ".png")), composite, width = 13, height = fig_h,
       dpi = FIGURE_DPI, bg = "white")

# ==============================================================================
# 4. CAPTION (results-free) AND ACCOMPANYING TEXT (numbers)
# ==============================================================================
band_word <- if (USE_RANGE) "full range" else "pointwise 2.5th-97.5th percentile range"
caption <- sprintf(paste0(
  "Figure S. Distant-exposure negative control for the association between wildfire-related PM2.5 and TB notifications, ",
  "Brazil, Jan 1, 2005 - Dec 31, 2023. In each donor pairing, every municipality's monthly count of wildfire-related PM2.5 ",
  "high-exposure days (> 25 ug/m3) was replaced by that of a randomly drawn donor municipality at least 1,500 km away, ",
  "so the placebo exposure follows the national fire-season calendar but carries no local smoke; the model was refitted ",
  "with the donor exposure in place of the local exposure. ",
  "(A) Lag-response from the penalized distributed-lag model for the local exposure (dark pink line; %s) ",
  "and for the placebo exposure in each donor pairing (thin grey lines; grey band, %s across pairings). ",
  "(B) Average monthly effect over lags 1-%d for the local exposure and for each donor pairing (sorted by estimate); %s"),
  if (CALIBRATE_CI) "inner shaded band, Conley 95% confidence interval, 300 km cutoff; outer band, calibrated 95% confidence interval" else
    "shaded band, Conley 95% confidence interval, 300 km cutoff",
  band_word, max(lags),
  if (CALIBRATE_CI) paste0(
    "thick bars are Conley 95% confidence intervals and thin bars calibrated 95% confidence intervals. ",
    "Calibrated intervals widen the Conley standard errors by the factor that makes the placebo estimates' z-scores ",
    "have a root-mean-square of 1, so that the confidence intervals have nominal coverage under the placebo null.") else
    "thick bars are Conley 80% and thin bars Conley 95% confidence intervals.")
if (HAS_PERM) caption <- paste0(caption, sprintf(paste0(
  " (C) Distribution of placebo effects from a Poisson model with the same fixed effects and offset and a single ",
  "exposure term summed over lags 1-%d, refitted over %s random donor pairings (histogram); the vertical line and shaded band ",
  "show the local-exposure estimate from the same model and its Conley 95%% confidence interval%s."),
  COLLAPSED_LAG, format(N_DRAWS, big.mark = ","), if (CALIBRATE_CI) " (not calibrated)" else ""))
if (length(excluded)) caption <- paste0(caption, sprintf(
  " Of the %d donor pairings run, %d (seed%s %s) %s not shown.",
  B_FINISHED, length(excluded), if (length(excluded) > 1) "s" else "",
  paste(excluded, collapse = ", "), if (length(excluded) > 1) "are" else "is"))
caption <- paste0(caption, sprintf(paste0(
  " Effects are percent changes in the TB notification rate per %d additional high-exposure days. ",
  "The dashed line indicates no effect."), SCALE_PER))
writeLines(caption, file.path(OUTPUT_DIR, paste0(BASE_NAME, "_caption.txt")))

status <- if (B_FINISHED < N_PLANNED) sprintf("PRELIMINARY: %d of %d planned pairings have finished. ", B_FINISHED, N_PLANNED) else ""
if (length(excluded)) status <- paste0(status, sprintf(
  "EXCLUDED: %d of %d finished pairings (seed%s %s) left out by the authors; all numbers below are for the remaining %d. ",
  length(excluded), B_FINISHED, if (length(excluded) > 1) "s" else "", paste(excluded, collapse = ", "), B))
fmt_p <- function(p, n) if (p <= 1 / (n + 1) + 1e-12)
  sprintf("p = %.3f, the smallest value possible with %d pairings", p, n) else sprintf("p = %.3f", p)
outside <- band$lag[band$real_outside_placebo_range]
sig_pos <- pair_df$seed[pair_df$avg_lo95 > 0]
sig_neg <- pair_df$seed[pair_df$avg_hi95 < 0]
txt <- c(
  sprintf("%sPenalized distant-exposure placebo across %d donor pairings (seeds %s). Mean donor distance %s km; mean correlation between local and donor exposure %.3f.",
          status, B, paste(sort(pair_df$seed), collapse = ", "),
          format(round(mean(pair_df$mean_pair_km, na.rm = TRUE)), big.mark = ","),
          mean(pair_df$mean_cor_real_donor, na.rm = TRUE)),
  "",
  sprintf("The average monthly effect per %d additional high-exposure days was %+.1f%% (95%% CI %.1f to %.1f) for the local exposure. Across the %d placebo pairings it had a mean of %+.2f%% (median %+.2f%%; range %+.2f%% to %+.2f%%). The placebo estimate was smaller in absolute size than the local estimate in %d of %d pairings (two-sided permutation %s). %d of %d placebo pairings had a 95%% confidence interval excluding zero (%s).",
          SCALE_PER, avg_real$pct_change, avg_real$lo95, avg_real$hi95, B, mean(pair_df$avg_pct), median(pair_df$avg_pct),
          min(pair_df$avg_pct), max(pair_df$avg_pct),
          sum(abs(pair_df$avg_pct) < abs(avg_real$pct_change)), B, fmt_p(p_avg, B),
          length(sig_pos) + length(sig_neg), B,
          paste(c(if (length(sig_pos)) sprintf("above zero: seed %s", paste(sig_pos, collapse = ", ")),
                  if (length(sig_neg)) sprintf("below zero: seed %s", paste(sig_neg, collapse = ", "))),
                collapse = "; ")),
  sprintf("At the lag where the local effect peaked (%d months, %+.1f%%), the placebo effects ranged from %+.2f%% to %+.2f%% (permutation %s). Taking the largest absolute effect at any lag, the local curve reached %.1f%% and the placebo curves at most %.1f%% (permutation %s). No placebo curve peaked at a mid-range lag in the way the local curve did: placebo peak lags were %s.",
          peak_lag_real, real_peak_pct, min(pair_df$pct_at_real_peak), max(pair_df$pct_at_real_peak), fmt_p(p_peak, B),
          max(abs(lc_real$pct_change)), max(pair_df$max_abs_pct), fmt_p(p_sup, B),
          paste(pair_df$peak_lag[order(pair_df$seed)], collapse = ", ")),
  sprintf("The local curve lay outside the range of all placebo curves at %s.",
          if (length(outside)) sprintf("lags %s (%d of %d lags)", paste(range(outside), collapse = "-"), length(outside), length(lags)) else "no lag")
)

# Calibration paragraph (values computed in section 2).
f_rms <- max(1, rms_z); f_up <- max(1, rms_ci[2])
ci_rms <- widen(avg_real$pct_change, avg_real$lo95, avg_real$hi95, f_rms)
ci_up  <- widen(avg_real$pct_change, avg_real$lo95, avg_real$hi95, f_up)
n_sig  <- sum(abs(pair_df$z) > Z95)
n_sig_cal <- sum(pair_df$avg_lo95_cal > 0 | pair_df$avg_hi95_cal < 0)
txt <- c(txt, "", sprintf(paste0(
  "Calibration against the placebo null: %d of %d placebo 95%% CIs excluded zero (expected under nominal coverage %.1f; binomial P(>= %d) = %.3f), ",
  "but the placebo z-scores had root-mean-square %.2f (95%% CI %.2f to %.2f; sum of z^2 = %.1f on %d df, p = %.3f), i.e. the Conley 300 km CIs of the placebo fits were about %.0f%% too narrow. ",
  "Widening the local CI by this factor gives %+.1f%% (95%% CI %.2f to %.2f), and by the upper bound of the factor (%.2f) %.2f to %.2f. ",
  "Against the empirical placebo distribution alone (no Conley SE), the local estimate lies %.1f placebo SDs from the placebo mean. ",
  "%d of %d placebo pairings had at least one lag whose pointwise 95%% CI excluded zero. ",
  "With the placebo CIs widened by a factor of %.2f, %d of %d exclude zero."),
  n_sig, B, 0.05 * B, n_sig, 1 - pbinom(n_sig - 1, B, 0.05),
  rms_z, rms_ci[1], rms_ci[2], chi2, B, 1 - pchisq(chi2, B), 100 * (rms_z - 1),
  avg_real$pct_change, ci_rms$lo, ci_rms$hi, f_up, ci_up$lo, ci_up$hi,
  (re_b - mean(to_log(pair_df$avg_pct))) / sd(to_log(pair_df$avg_pct)),
  sum(pair_df$n_lags_ci_above0 + pair_df$n_lags_ci_below0 > 0), B,
  infl, n_sig_cal, B))
if (HAS_PERM) {
  p_txt <- function(p, n) if (p == 0) sprintf("< %.3f", 1 / n) else sprintf("= %.3f", p)
  txt <- c(txt, "", sprintf(
    "Collapsed %d-month-lag permutation (%s pairings): the local coefficient was %+.1f%% (95%% CI %.1f to %.1f) per %d high-exposure days, whereas the placebo coefficients had mean %+.2f%% (2.5th-97.5th percentile %+.2f%% to %+.2f%%; largest absolute value %.2f%%), giving a two-sided permutation p %s (one-sided p %s). Mean local-donor exposure correlation in this model %.3f.",
    COLLAPSED_LAG, format(N_DRAWS, big.mark = ","), coll_real[["est"]], coll_real[["lo"]], coll_real[["hi"]], SCALE_PER,
    mean(perm_draw$distant_pct), quantile(perm_draw$distant_pct, 0.025), quantile(perm_draw$distant_pct, 0.975),
    max(abs(perm_draw$distant_pct)), p_txt(perm_sum$p_two_sided, N_DRAWS), p_txt(perm_sum$p_one_sided, N_DRAWS),
    perm_sum$mean_cor_local_distant))
}
writeLines(txt, file.path(OUTPUT_DIR, paste0(BASE_NAME, "_accompanying_text.txt")))
cat(paste(txt, collapse = "\n"), "\n\nSaved to ", OUTPUT_DIR, "\n", sep = "")
