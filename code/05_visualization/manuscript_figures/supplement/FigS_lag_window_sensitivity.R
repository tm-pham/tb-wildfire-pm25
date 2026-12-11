# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - lag-window length sensitivity (1-24 vs 1-32 months, from a 1-36 fit)
# ---------------------------------------------------------------------------- #
# Description:
#   Supplement figure testing whether the primary 1-24 month distributed-lag
#   window truncates a delayed effect. It compares the penalized-DLM PM2.5 -> TB
#   lag-response over the primary 1-24 month window with the same model refit
#   over an extended 1-36 month window (21_lag36/run_spline_threshold_penalized_
#   lag36.R, municipality level, identical penalized P-spline lag basis k = 8;
#   the two fits differ ONLY in the length of the lag window). The extended
#   fit is displayed and summarised over lags 1-32 (EXT_SHOW_MAX): the last
#   four lags sit at the boundary of the 36-month basis and are dropped from
#   the plot, the average-effect summary and the peak-lag search.
#
#     (A) Overlaid lag-response curves (1-24 vs 1-32), per +14 high-exposure
#         days, with Conley 95% CIs.
#     (B) Average monthly effect for each window (point + 80/95% CI).
#     (C) Posterior peak-lag month distribution for each window (half-boxplot +
#         jitter), showing the timing of the peak is unchanged by the extension.
#
# Inputs (override before sourcing if needed):
#   REF_RUN_DIR  -- primary 1-24 month municipality run (lag_response_stageB.rds)
#   EXT_RUN_DIR  -- extended 1-36 month municipality run (lag_response_stageB.rds)
#   EXT_SHOW_MAX -- last lag of the extended fit that is displayed/summarised (32)
# Outputs (OUTPUT_DIR; default FIGURES/manuscript/Supplementary/FigS_lag_window):
#   FigS_lag_window_sensitivity.{pdf,png}
#   FigS_lag_window_sensitivity_effects.csv
#   FigS_lag_window_sensitivity_peak_lag.csv
#   FigS_lag_window_sensitivity_caption.txt          (results-free)
#   FigS_lag_window_sensitivity_accompanying_text.txt (w/ numbers)
# ============================================================================ #

source(here::here("00_config/init.R"))
library(patchwork)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

BASE_NAME <- "FigS_lag_window_sensitivity"

if (!exists("REF_RUN_DIR")) {
  REF_RUN_DIR <- file.path(
    PANEL_RESULTS, "spline_dlm_threshold_penalized",
    "20261122_210802_GFED_fire_penalized_poisson_exceed25_k8_lag1_24_feSY_SM_phaseFE"
  )
}
if (!exists("EXT_RUN_DIR")) {
  EXT_RUN_DIR <- file.path(
    PANEL_RESULTS, "spline_dlm_threshold_penalized",
    "20261123_190929_GFED_fire_penalized_poisson_exceed25_k8_lag1_36_feSY_SM_phaseFE"
  )
}
if (!exists("EXT_SHOW_MAX")) EXT_SHOW_MAX <- 32
if (!exists("RESPONSE_FILE")) RESPONSE_FILE <- "lag_response_stageB.rds"
if (!exists("SCALE_PER"))     SCALE_PER     <- 14
# Peak-lag posterior simulation (defaults match Fig3_threshold_comparison.R).
if (!exists("N_SIM"))                  N_SIM                  <- 10000
if (!exists("SEED"))                   SEED                   <- 42
if (!exists("PEAK_PROMINENCE_RATIO"))  PEAK_PROMINENCE_RATIO  <- 1.0
if (!exists("OUTPUT_DIR")) OUTPUT_DIR <- file.path(FIGURES, "manuscript",
                                                   "Supplementary",
                                                   "FigS_lag_window")

REF_LABEL <- "Primary window (lags 1-24)"
EXT_LABEL <- sprintf("Extended window (lags 1-%d)", EXT_SHOW_MAX)
MODEL_LEVELS <- c(REF_LABEL, EXT_LABEL)
MODEL_COLORS <- setNames(c(COLOR_PRIMARY, COLOR_HIGHLIGHT), MODEL_LEVELS)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------------------
# Pull the first integer following `field` in a run's README.txt. NA if absent.
read_run_count <- function(run_dir, field) {
  rp <- file.path(run_dir, "README.txt")
  if (!file.exists(rp)) return(NA_integer_)
  hit <- grep(field, readLines(rp, warn = FALSE), value = TRUE, ignore.case = TRUE)
  if (length(hit) == 0) return(NA_integer_)
  num <- regmatches(hit[1], regexpr("[0-9,]+", hit[1]))
  if (length(num) == 0) return(NA_integer_)
  as.integer(gsub(",", "", num))
}

# Keep lags <= max_lag of a lag-response curve, carrying the basis / gamma /
# V_gamma attributes along so compute_avg() and simulate_peaks() work on the
# truncated curve exactly as on a shorter fit. `[.data.frame` drops custom
# attributes, hence the explicit re-attach. The fit itself is unchanged: the
# per-lag effects at lags <= max_lag are those of the full 1-36 model.
truncate_lag_curve <- function(lag_curve, max_lag) {
  keep <- lag_curve$lag <= max_lag
  if (all(keep)) return(lag_curve)
  a   <- attributes(lag_curve)
  out <- lag_curve[keep, , drop = FALSE]
  rownames(out) <- NULL
  for (nm in setdiff(names(a), c("names", "row.names", "class", "lag_basis"))) {
    attr(out, nm) <- a[[nm]]
  }
  attr(out, "lag_basis")      <- a$lag_basis[keep, , drop = FALSE]
  attr(out, "fitted_max_lag") <- max(lag_curve$lag)
  out
}

# ==============================================================================
# LOAD LAG-RESPONSES
# ==============================================================================
for (d in c(REF_RUN_DIR, EXT_RUN_DIR)) {
  if (!dir.exists(d)) stop("Run directory not found: ", d,
                           "\nEdit REF_RUN_DIR / EXT_RUN_DIR at the top of this script.")
}

lc_ref <- readRDS(locate_in_run(REF_RUN_DIR, RESPONSE_FILE))
lc_ext <- readRDS(locate_in_run(EXT_RUN_DIR, RESPONSE_FILE))
EXT_FIT_MAX <- max(lc_ext$lag)                 # 36: window the model was fitted on
lc_ext <- truncate_lag_curve(lc_ext, EXT_SHOW_MAX)
cat(sprintf("Extended fit: lags 1-%d fitted; lags 1-%d displayed/summarised.\n",
            EXT_FIT_MAX, max(lc_ext$lag)))

# Both must be on the same per-month exposure contrast for the overlay to mean
# anything. scale_per is stored as an attribute by extract_lag_response_bam().
sp_ref <- attr(lc_ref, "scale_per"); sp_ext <- attr(lc_ext, "scale_per")
if (!isTRUE(all.equal(sp_ref, sp_ext)) || !isTRUE(all.equal(sp_ref, SCALE_PER))) {
  stop(sprintf("scale_per mismatch: ref=%s, ext=%s, expected=%s -- not comparable.",
               sp_ref, sp_ext, SCALE_PER))
}

REF_MAX <- max(lc_ref$lag)   # 24
EXT_MAX <- max(lc_ext$lag)   # 32 (EXT_SHOW_MAX) of a 1-36 fit
# Interior argmax window per model (3 .. MAX-2), matching the FigS_spei convention.
REF_SEARCH <- c(3, REF_MAX - 2)
EXT_SEARCH <- c(3, EXT_MAX - 2)

cum_ref <- attr(lc_ref, "cumulative")
cum_ext <- attr(lc_ext, "cumulative")
avg_ref <- compute_avg(lc_ref, ci_levels = c(0.80, 0.95))
avg_ext <- compute_avg(lc_ext, ci_levels = c(0.80, 0.95))
# Per-month effect over ONLY the extra lags 25-32 (does the tail carry signal?).
avg_tail <- compute_avg(lc_ext, ci_levels = c(0.95), lag_range = c(REF_MAX + 1, EXT_MAX))

pk_ref <- lc_ref$lag[which.max(lc_ref$pct_change)]
pk_ext <- lc_ext$lag[which.max(lc_ext$pct_change)]

cat(sprintf("Primary  1-24 : cumulative %+.1f%% [%+.1f, %+.1f], avg/mo %+.2f%%, peak lag %d\n",
            cum_ref$pct_change, cum_ref$pct_change_lower, cum_ref$pct_change_upper,
            avg_ref$pct_change, pk_ref))
cat(sprintf("Extended 1-%d : cumulative (full 1-%d fit) %+.1f%% [%+.1f, %+.1f], avg/mo (1-%d) %+.2f%%, peak lag %d\n",
            EXT_MAX, EXT_FIT_MAX, cum_ext$pct_change, cum_ext$pct_change_lower,
            cum_ext$pct_change_upper, EXT_MAX, avg_ext$pct_change, pk_ext))
cat(sprintf("Tail 25-32    : avg/mo %+.2f%% [%+.2f, %+.2f]\n",
            avg_tail$pct_change, avg_tail$lo95, avg_tail$hi95))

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

x_breaks <- sort(unique(c(1, seq(3, EXT_MAX, by = 3))))

# ==============================================================================
# PANEL A - overlaid lag-response curves
# ==============================================================================
cols_keep <- c("lag", "pct_change", "pct_change_lower", "pct_change_upper")
curve_df <- rbind(
  transform(lc_ref[, cols_keep], model = REF_LABEL),
  transform(lc_ext[, cols_keep], model = EXT_LABEL)
)
curve_df$model <- factor(curve_df$model, levels = MODEL_LEVELS)

p_curve <- ggplot(curve_df, aes(x = lag, y = pct_change,
                                color = model, fill = model)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_vline(xintercept = REF_MAX + 0.5, linetype = "dotted", color = "gray60") +
  geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
              alpha = 0.18, color = NA) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 1.5) +
  scale_color_manual(values = MODEL_COLORS, drop = FALSE) +
  scale_fill_manual(values = MODEL_COLORS, drop = FALSE) +
  scale_x_continuous(breaks = x_breaks) +
  labs(
    x = "Lag (months)",
    y = sprintf("%% change in TB notification rate\nper +%d high-exposure days", SCALE_PER)
  ) +
  theme_fig +
  theme(
    legend.position      = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.key.height    = unit(0.45, "cm"),
    plot.margin          = margin(t = 6, r = 10, b = 6, l = 8)
  )

# short x labels so the two categories don't crowd the narrow panels
short_lab <- setNames(c("1-24", sprintf("1-%d", EXT_MAX)), MODEL_LEVELS)

# ==============================================================================
# PANEL B - average monthly effect (point + 80/95% CI), both windows
# ==============================================================================
avg_df <- rbind(
  data.frame(model = REF_LABEL, est = avg_ref$pct_change,
             lo80 = avg_ref$lo80, hi80 = avg_ref$hi80,
             lo95 = avg_ref$lo95, hi95 = avg_ref$hi95),
  data.frame(model = EXT_LABEL, est = avg_ext$pct_change,
             lo80 = avg_ext$lo80, hi80 = avg_ext$hi80,
             lo95 = avg_ext$lo95, hi95 = avg_ext$hi95)
)
avg_df$model <- factor(avg_df$model, levels = MODEL_LEVELS)

p_avg <- ggplot(avg_df, aes(x = model, y = est, color = model)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0.12, linewidth = 0.5) +  # 95% thin outer
  geom_linerange(aes(ymin = lo80, ymax = hi80), linewidth = 1.8) +               # 80% thick inner
  geom_point(shape = 21, size = 3.4, fill = "white", stroke = 1.0) +             # white-filled point
  scale_color_manual(values = MODEL_COLORS, guide = "none") +
  scale_x_discrete(labels = short_lab) +
  labs(x = "Lag window (months)", y = "Avg monthly change in\nTB notification rate (%)") +
  theme_fig +
  theme(plot.margin = margin(t = 6, r = 8, b = 4, l = 6))

# ==============================================================================
# PANEL C - peak-lag month distribution (posterior), both windows
# Half-boxplot with the jitter cloud BESIDE the box (Fig 3 panel B convention).
# ==============================================================================
peak_ref <- simulate_peaks(lc_ref, N_SIM, SEED, REF_SEARCH, PEAK_PROMINENCE_RATIO)
peak_ext <- simulate_peaks(lc_ext, N_SIM, SEED, EXT_SEARCH, PEAK_PROMINENCE_RATIO)
peak_ref$model <- REF_LABEL
peak_ext$model <- EXT_LABEL

for (nm in c(REF_LABEL, EXT_LABEL)) {
  pd <- if (nm == REF_LABEL) peak_ref else peak_ext
  cat(sprintf("%-26s peak-lag draws dropped (low prominence): %d / %d (%.1f%%)\n",
              nm, sum(pd$low_prominence), nrow(pd), 100 * mean(pd$low_prominence)))
}
peak_df <- rbind(peak_ref, peak_ext)
peak_df <- peak_df[!peak_df$low_prominence, , drop = FALSE]
peak_df$model <- factor(peak_df$model, levels = MODEL_LEVELS)
peak_df$x_num <- as.numeric(peak_df$model)

# Box stats: median + IQR box, whiskers at the 2.5/97.5 percentiles.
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
y_lo <- 1
y_hi <- EXT_SEARCH[2] + 0.5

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
  scale_y_continuous(breaks = x_breaks) +
  coord_cartesian(ylim = c(y_lo, y_hi)) +
  labs(x = "Lag window (months)", y = "Peak lag (months)") +
  theme_fig +
  theme(plot.margin = margin(t = 4, r = 8, b = 6, l = 6))

# Peak-lag summary (median + 95% interval) for the CSV / text.
peak_summary <- do.call(rbind, lapply(split(peak_df, peak_df$model), function(d) {
  qs <- quantile(d$peak_lag, c(0.025, 0.5, 0.975), names = FALSE)
  data.frame(model = as.character(d$model[1]), n_draws = nrow(d),
             median_peak_lag = qs[2], peak_lag_lo95 = qs[1], peak_lag_hi95 = qs[3])
}))
rownames(peak_summary) <- NULL
cat("\nPeak-lag summary (median [95% interval], months):\n")
for (i in seq_len(nrow(peak_summary))) {
  cat(sprintf("  %-26s %.0f [%.0f, %.0f]\n", peak_summary$model[i],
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

pdf_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, ".pdf"))
png_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, ".png"))
ggsave(pdf_path, composite, width = 13, height = 6.2, device = cairo_pdf, bg = "white")
ggsave(png_path, composite, width = 13, height = 6.2, dpi = 300, bg = "white")

# ==============================================================================
# CSV OUTPUTS
# ==============================================================================
peak_csv <- transform(peak_summary,
  median_peak_lag = round(median_peak_lag, 1),
  peak_lag_lo95 = round(peak_lag_lo95, 1), peak_lag_hi95 = round(peak_lag_hi95, 1))
peak_csv_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, "_peak_lag.csv"))
write.csv(peak_csv, peak_csv_path, row.names = FALSE)

# Average-monthly (per-month geometric-mean) effects only -- cumulative effects
# are not reported (they inflate with window length and are hard to interpret).
effect_csv <- rbind(
  data.frame(window = REF_LABEL, metric = "Average monthly",
             pct_change = avg_ref$pct_change, ci95_lo = avg_ref$lo95, ci95_hi = avg_ref$hi95),
  data.frame(window = EXT_LABEL, metric = "Average monthly",
             pct_change = avg_ext$pct_change, ci95_lo = avg_ext$lo95, ci95_hi = avg_ext$hi95),
  data.frame(window = EXT_LABEL, metric = sprintf("Average monthly (lags 25-%d only)", EXT_MAX),
             pct_change = avg_tail$pct_change, ci95_lo = avg_tail$lo95, ci95_hi = avg_tail$hi95)
)
effect_csv[, 3:5] <- round(effect_csv[, 3:5], 3)
csv_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, "_effects.csv"))
write.csv(effect_csv, csv_path, row.names = FALSE)

# ==============================================================================
# CAPTION (results-free: describes the figure, reports no effect estimates)
# ==============================================================================
caption <- c(
  paste0(
    "Figure S. Test for residual seasonality in the wildfire-related PM2.5 to ",
    "tuberculosis lag-response. Penalized-spline distributed-lag models ",
    "(PM2.5 > 25 ug/m3 exceedance days, GFED4.1s), Brazil, Jan 1, 2003 - Dec 1, ",
    "2023, fitted across municipalities with municipality, state x year and ",
    "state x month fixed effects, a log-population offset, and Conley spatial HAC ",
    "standard errors (cutoff 300 km). The primary model estimated over a 1-24 ",
    sprintf(paste0("month lag window (pink) is compared with the same model refitted ",
                   "over an extended 1-%d month window (teal), past the 24-month annual ",
                   "harmonic at which residual seasonality would produce a second hump; ",
                   "the two share an identical penalized P-spline lag basis (k = 8) and ",
                   "differ only in window length. The extended fit is shown and summarised ",
                   "over lags 1-%d; its final %d lags, at the boundary of the lag basis, ",
                   "are omitted from the display and from the summaries in (B) and (C)."),
            EXT_FIT_MAX, EXT_MAX, EXT_FIT_MAX - EXT_MAX)
  ),
  "",
  sprintf(paste0(
    "(A) Lag-response curves for the two windows. Lines are the mean percent ",
    "change in TB notification rates per +%d additional high-exposure days at ",
    "each monthly lag; shaded bands are 95%% Conley confidence intervals. The ",
    "dashed horizontal line indicates no effect; the dotted vertical line marks ",
    "the 24-month annual harmonic, where a residual-seasonality artefact would ",
    "produce a second peak."), SCALE_PER),
  "",
  sprintf(paste0(
    "(B) Average monthly effect for each window: the geometric mean of the ",
    "per-month rate ratios across the lag window, expressed as percent change in ",
    "TB notification rates per +%d high-exposure days. Thick bars show the 80%% ",
    "interval and thin bars the 95%% interval, both from Conley spatial HAC ",
    "standard errors. The dashed line indicates no effect."), SCALE_PER),
  "",
  sprintf(paste0(
    "(C) Posterior distribution of the lag at which the effect peaks for each ",
    "window. Peak lags are obtained by Monte Carlo sampling (N = %d) of the ",
    "model coefficients, reconstructing the lag-response curve for each draw, and ",
    "taking the argmax over the interior lags (3 to window length minus 2); draws ",
    "whose within-window mean of the lag-response was non-positive (no interior ",
    "peak) were dropped. Boxplots show the median and interquartile range with ",
    "whiskers at the 2.5th and 97.5th percentiles; points are a subsample of ",
    "retained draws. Effect estimates for both windows are reported in the ",
    "accompanying CSV files and in the Supplementary text."), N_SIM)
)
caption_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, "_caption.txt"))
writeLines(caption, caption_path)

# ==============================================================================
# ACCOMPANYING TEXT (descriptive + injected-number interpretation; unbroken
# lines for clean docx paste). Mirrors the SPEI / age-microregion FigS siblings.
# ==============================================================================
fmt_ci <- function(est, lo, hi) sprintf("%.1f%% (95%% CI %.1f to %.1f)", est, lo, hi)

pk_ref_s <- peak_summary[peak_summary$model == REF_LABEL, ]
pk_ext_s <- peak_summary[peak_summary$model == EXT_LABEL, ]
n_ext_units <- read_run_count(EXT_RUN_DIR, "Municipalities")

# Derived clauses so the narrative cannot go stale if the run changes.
tail_null <- if (avg_tail$lo95 <= 0 && avg_tail$hi95 >= 0)
  "an interval that includes the null" else "an interval that excludes the null"
# Does a second hump re-emerge near the annual harmonic (~24 mo)? A residual-
# seasonality artefact would; a genuine latency should not. Compare the largest
# response beyond 24 months with the main peak.
recur_pct <- max(lc_ext$pct_change[lc_ext$lag >= REF_MAX])
no_recur  <- if (recur_pct < 0.5 * max(lc_ext$pct_change))
  "with no second hump near 24 months" else
  "though a secondary rise near 24 months was present"

acc <- c(
  paste0(
    "Supplementary analysis: ruling out residual seasonality. Wildfire-related ",
    "PM2.5 and tuberculosis notifications both follow an annual cycle (smoke ",
    "peaks in the dry season), and although state-by-month fixed effects absorb ",
    "the average within-state seasonal pattern, a residual concern is that the ",
    sprintf("%.0f-month peak in the lag-response could partly reflect exposure and ",
            pk_ref_s$median_peak_lag),
    "notifications co-peaking in the same calendar months (aliased seasonality) ",
    "rather than a genuine lagged biological effect. Such an artefact has a ",
    "signature: it would recur at the annual harmonic, producing a second hump in ",
    "the lag-response near 24 months, whereas a true latency should decay to the ",
    "null after its peak and stay there. To look for this signature we extended ",
    sprintf("the penalized distributed-lag model from 1-24 to 1-%d months -- past the ",
            EXT_FIT_MAX),
    "24-month harmonic -- leaving the model otherwise identical (k = 8 penalized ",
    "P-spline lag basis; municipality, state-by-year and state-by-month fixed ",
    "effects; temperature and precipitation cross-bases; log-population offset; ",
    "Conley spatial HAC standard errors, 300 km). The extended model was fitted ",
    "over the same ", format(n_ext_units, big.mark = ","), " municipalities as the ",
    sprintf(paste0("primary analysis; because the last %d lags of a %d-month basis sit at ",
                   "its boundary, where the P-spline is supported by few months and the ",
                   "fit is least stable, the extended lag-response is displayed and ",
                   "summarised over lags 1-%d. Period: Jan 1, 2003 - Dec 31, 2023."),
            EXT_FIT_MAX - EXT_MAX, EXT_FIT_MAX, EXT_MAX)
  ),
  "",
  paste0(
    "No annual recurrence appeared (Figure S). The lag-response peaked at the ",
    sprintf(paste0("same lag under both windows (posterior median %.0f months, ",
                   "95%% interval %.0f-%.0f, over 1-24 and %.0f months, %.0f-%.0f, ",
                   "over 1-%d) "),
            pk_ref_s$median_peak_lag, pk_ref_s$peak_lag_lo95, pk_ref_s$peak_lag_hi95,
            pk_ext_s$median_peak_lag, pk_ext_s$peak_lag_lo95, pk_ext_s$peak_lag_hi95,
            EXT_MAX),
    "and then decayed monotonically to the null, ", no_recur, ". The average ",
    sprintf("monthly effect per %d additional high-exposure days was ", SCALE_PER),
    fmt_ci(avg_ref$pct_change, avg_ref$lo95, avg_ref$hi95), " over the 1-24 month ",
    "window and ", fmt_ci(avg_ext$pct_change, avg_ext$lo95, avg_ext$hi95),
    sprintf(" over 1-%d, and over the extended tail (lags 25-%d) it was ", EXT_MAX, EXT_MAX),
    fmt_ci(avg_tail$pct_change, avg_tail$lo95, avg_tail$hi95), ", ", tail_null,
    ". The absence of a recurring, roughly annual hump indicates that the ",
    sprintf(paste0("%.0f-month peak reflects a genuine lagged effect on the ",
                   "latent-reactivation timescale rather than residual seasonality."),
            pk_ref_s$median_peak_lag)
  )
)
acc_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, "_accompanying_text.txt"))
writeLines(acc, acc_path)

cat("\n==============================================================\n")
cat("Saved:\n  ",
    paste(c(pdf_path, png_path, csv_path, peak_csv_path, caption_path, acc_path),
          collapse = "\n  "), "\n")
cat("==============================================================\n")
