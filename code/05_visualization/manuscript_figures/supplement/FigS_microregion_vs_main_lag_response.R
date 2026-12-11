# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - microregion (spatial-aggregation) sensitivity vs main analysis
# ---------------------------------------------------------------------------- #
# Description:
#   Supplement figure comparing the headline MUNICIPALITY-level penalized-DLM
#   PM2.5 -> TB lag-response with the MICROREGION-level sensitivity analysis,
#   in which muni-month observations are collapsed to IBGE micro-region-months
#   and the within-microregion fixed-effect model is refit. The microregion
#   spec is a coarser spatial unit (~557 microregions vs ~5,440 municipalities)
#   and tests whether the association is robust to the choice of spatial
#   aggregation rather than driven by small-area noise.
#
#   The figure overlays the two spatial units at each PM2.5 high-exposure
#   threshold (>15 / >25 / >35 ug/m3), one panel per threshold:
#     (A) >15 ug/m3   (B) >25 ug/m3 (primary)   (C) >35 ug/m3
#   Each panel shows both lag-response curves (per +SCALE_PER high-exposure
#   days) with their Conley 95% CIs. Quantitative comparison (cumulative,
#   average-monthly, and posterior peak-lag) is written to the effects CSV and
#   the caption.
#
#   CAVEAT (k mismatch): the available microregion runs use a k=8 lag basis
#   while the municipality runs use k=6. Both bases are penalized, so the
#   EFFECTIVE degrees of freedom (not k) govern curve flexibility (k is only an
#   upper bound); the comparison is therefore valid, but is noted in the
#   caption. To compare at matched k, refit one side and repoint the RUN_DIRS
#   below.
#
# Inputs (override before sourcing if needed):
#   MAIN_RUN_DIRS  -- named char vector (by threshold) of municipality runs
#   MICRO_RUN_DIRS -- named char vector (by threshold) of microregion runs
#   RESPONSE_FILE  -- lag-response rds within each run (default stage B)
# Outputs (OUTPUT_DIR; default FIGURES/manuscript/FigS_microregion):
#   FigS_microregion_vs_main_lag_response.{pdf,png}
#   FigS_microregion_vs_main_effects.csv
#   FigS_microregion_vs_main_caption.txt
# ============================================================================ #

source(here::here("00_config/init.R"))
library(patchwork)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

THRESHOLDS     <- c("15", "25", "35")
if (!exists("MAIN_THRESHOLD")) MAIN_THRESHOLD <- "25"   # primary spec

if (!exists("MAIN_RUN_DIRS")) {
  base_main <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized")
  MAIN_RUN_DIRS <- c(
    "15" = file.path(base_main, "20261123_182144_GFED_fire_penalized_poisson_exceed15_k8_lag1_24_feSY_SM_phaseFE"),
    "25" = file.path(base_main, "20261122_210802_GFED_fire_penalized_poisson_exceed25_k8_lag1_24_feSY_SM_phaseFE"),
    "35" = file.path(base_main, "20261123_183256_GFED_fire_penalized_poisson_exceed35_k8_lag1_24_feSY_SM_phaseFE")
  )
}
if (!exists("MICRO_RUN_DIRS")) {
  base_micro <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_microregion")
  MICRO_RUN_DIRS <- c(
    "15" = file.path(base_micro, "20261123_180305_GFED_fire_microregion_microregion_exceed15_k8_lag1_24_phaseFE"),
    "25" = file.path(base_micro, "20261123_180305_GFED_fire_microregion_microregion_exceed25_k8_lag1_24_phaseFE"),
    "35" = file.path(base_micro, "20261123_180915_GFED_fire_microregion_microregion_exceed35_k8_lag1_24_phaseFE")
  )
}

if (!exists("RESPONSE_FILE")) RESPONSE_FILE <- "lag_response_stageB.rds"
if (!exists("SCALE_PER"))     SCALE_PER     <- 14
# Peak-lag posterior simulation (defaults match Fig3_threshold_comparison.R /
# FigS_spei so the main-analysis peak-lag distribution is identical to Fig 3's).
if (!exists("N_SIM"))                  N_SIM                  <- 10000
if (!exists("SEED"))                   SEED                   <- 42
if (!exists("PEAK_SEARCH_LAGS"))       PEAK_SEARCH_LAGS       <- c(3, 22)  # interior argmax
if (!exists("PEAK_PROMINENCE_RATIO"))  PEAK_PROMINENCE_RATIO  <- 1.0
if (!exists("OUTPUT_DIR")) OUTPUT_DIR <- file.path(FIGURES, "manuscript",
                                                   "Supplementary",
                                                   "FigS_microregion_vs_main")

MUNI_LABEL  <- "Municipality (main)"
MICRO_LABEL <- "Microregion"
UNIT_LEVELS <- c(MUNI_LABEL, MICRO_LABEL)
UNIT_COLORS <- setNames(c(COLOR_PRIMARY, COLOR_HIGHLIGHT), UNIT_LEVELS)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

stopifnot(all(THRESHOLDS %in% names(MAIN_RUN_DIRS)),
          all(THRESHOLDS %in% names(MICRO_RUN_DIRS)))

# ------------------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------------------
# Pull the first integer following `field` in a run's README.txt (e.g.
# "Observations : 1371888" -> 1371888). NA if the field/README is absent.
read_run_count <- function(run_dir, field) {
  rp <- file.path(run_dir, "README.txt")
  if (!file.exists(rp)) return(NA_integer_)
  hit <- grep(field, readLines(rp, warn = FALSE), value = TRUE, ignore.case = TRUE)
  if (length(hit) == 0) return(NA_integer_)
  num <- regmatches(hit[1], regexpr("[0-9]+", hit[1]))
  if (length(num) == 0) return(NA_integer_)
  as.integer(num)
}

# k (lag-basis dimension) parsed from the run-folder name, for the k-mismatch note.
extract_k <- function(path) {
  m <- regmatches(basename(path), regexpr("_k[0-9]+_", basename(path)))
  if (length(m) == 0) return(NA_integer_)
  as.integer(gsub("[^0-9]", "", m))
}

# Posterior peak-lag summary (median + 95% interval) for one lag curve.
peak_summary_one <- function(lag_curve) {
  pk <- simulate_peaks(lag_curve, N_SIM, SEED, PEAK_SEARCH_LAGS,
                       PEAK_PROMINENCE_RATIO)
  kept <- pk[!pk$low_prominence, , drop = FALSE]
  qs <- quantile(kept$peak_lag, c(0.025, 0.5, 0.975), names = FALSE)
  data.frame(
    n_draws_kept         = nrow(kept),
    peak_lag_point       = lag_curve$lag[which.max(lag_curve$pct_change)],
    peak_lag_median_post = qs[2],
    peak_lag_lo95        = qs[1],
    peak_lag_hi95        = qs[3]
  )
}

# ------------------------------------------------------------------------------
# Validate run directories up front (informative error)
# ------------------------------------------------------------------------------
all_runs <- c(MAIN_RUN_DIRS[THRESHOLDS], MICRO_RUN_DIRS[THRESHOLDS])
missing  <- all_runs[!dir.exists(all_runs)]
if (length(missing) > 0) {
  stop("Run directories not found:\n  ", paste(missing, collapse = "\n  "),
       "\n\nEdit MAIN_RUN_DIRS / MICRO_RUN_DIRS at the top of this script.")
}

k_main  <- unique(stats::na.omit(vapply(MAIN_RUN_DIRS[THRESHOLDS],  extract_k, integer(1))))
k_micro <- unique(stats::na.omit(vapply(MICRO_RUN_DIRS[THRESHOLDS], extract_k, integer(1))))
if (length(k_main) && length(k_micro) && !identical(k_main, k_micro)) {
  message(sprintf(
    "[note] Lag-basis dimension differs: municipality k=%s, microregion k=%s. ",
    paste(k_main, collapse = "/"), paste(k_micro, collapse = "/")),
    "Both bases are penalized, so effective df (not k) drives flexibility; ",
    "noted in the caption.")
}

# ==============================================================================
# LOAD LAG-RESPONSES + EFFECT SUMMARIES (per threshold x spatial unit)
# ==============================================================================
curve_rows  <- list()
effect_rows <- list()

for (thr in THRESHOLDS) {
  lc_main  <- readRDS(locate_in_run(MAIN_RUN_DIRS[[thr]],  RESPONSE_FILE))
  lc_micro <- readRDS(locate_in_run(MICRO_RUN_DIRS[[thr]], RESPONSE_FILE))

  # Both curves must be on the same per-month contrast for the overlay to mean
  # anything. scale_per is stored as an attribute by extract_lag_response_bam().
  sp_main  <- attr(lc_main,  "scale_per")
  sp_micro <- attr(lc_micro, "scale_per")
  if (!isTRUE(all.equal(sp_main, sp_micro)) || !isTRUE(all.equal(sp_main, SCALE_PER))) {
    stop(sprintf(
      "scale_per mismatch at threshold %s: muni=%s, micro=%s, expected=%s.",
      thr, sp_main, sp_micro, SCALE_PER))
  }

  cols <- c("lag", "pct_change", "pct_change_lower", "pct_change_upper")
  curve_rows[[length(curve_rows) + 1]] <-
    transform(lc_main[,  cols], unit = MUNI_LABEL,  threshold = thr)
  curve_rows[[length(curve_rows) + 1]] <-
    transform(lc_micro[, cols], unit = MICRO_LABEL, threshold = thr)

  for (sp in c("muni", "micro")) {
    lc      <- if (sp == "muni") lc_main else lc_micro
    rd      <- if (sp == "muni") MAIN_RUN_DIRS[[thr]] else MICRO_RUN_DIRS[[thr]]
    cum     <- attr(lc, "cumulative")
    avg     <- avg_from_cumulative(cum, nrow(lc))
    pk      <- peak_summary_one(lc)
    effect_rows[[length(effect_rows) + 1]] <- data.frame(
      threshold        = thr,
      unit             = if (sp == "muni") MUNI_LABEL else MICRO_LABEL,
      n_obs            = read_run_count(rd, "Observations"),
      n_spatial_units  = read_run_count(rd, "Municipalities"),
      k_lag_basis      = extract_k(rd),
      cumulative_pct   = cum$pct_change,
      cum_lo95         = cum$pct_change_lower,
      cum_hi95         = cum$pct_change_upper,
      avg_monthly_pct  = avg$pct_change,
      avg_lo95         = avg$pct_change_lower,
      avg_hi95         = avg$pct_change_upper,
      pk
    )
  }
}

curve_df <- do.call(rbind, curve_rows)
curve_df$unit      <- factor(curve_df$unit,      levels = UNIT_LEVELS)
curve_df$threshold <- factor(curve_df$threshold, levels = THRESHOLDS)

effects_df <- do.call(rbind, effect_rows)
rownames(effects_df) <- NULL

cat("\nEffect-size comparison (per +", SCALE_PER, " high-exposure days):\n", sep = "")
for (i in seq_len(nrow(effects_df))) {
  e <- effects_df[i, ]
  cat(sprintf(
    "  >%-2s %-20s cumulative %+6.1f%% [%+5.1f, %+5.1f] | avg/mo %+5.2f%% | peak %.0f mo [%.0f, %.0f]\n",
    e$threshold, e$unit, e$cumulative_pct, e$cum_lo95, e$cum_hi95,
    e$avg_monthly_pct, e$peak_lag_median_post, e$peak_lag_lo95, e$peak_lag_hi95))
}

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

# ==============================================================================
# OVERLAY PANELS (one per threshold; municipality vs microregion)
# ==============================================================================
# Shared y range so the three panels are directly comparable.
y_lo <- min(curve_df$pct_change_lower)
y_hi <- max(curve_df$pct_change_upper)
y_pad     <- 0.04 * (y_hi - y_lo)
y_limits  <- c(y_lo - y_pad, y_hi + y_pad)
y_breaks  <- pretty(c(y_lo, y_hi), n = 6)
lag_breaks <- seq(min(curve_df$lag), max(curve_df$lag), by = 3)

# Threshold label drawn on top of each panel (primary threshold flagged).
threshold_titles <- setNames(
  ifelse(THRESHOLDS == MAIN_THRESHOLD,
         sprintf(">%s µg/m³ (primary)", THRESHOLDS),
         sprintf(">%s µg/m³", THRESHOLDS)),
  THRESHOLDS
)

build_overlay_panel <- function(thr, show_y = TRUE) {
  d <- curve_df[curve_df$threshold == thr, ]
  p <- ggplot(d, aes(x = lag, y = pct_change, color = unit, fill = unit)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
                alpha = 0.16, color = NA) +
    geom_line(linewidth = 1.0) +
    geom_point(size = 1.4) +
    scale_color_manual(values = UNIT_COLORS, drop = FALSE) +
    scale_fill_manual(values = UNIT_COLORS, drop = FALSE) +
    scale_x_continuous(breaks = lag_breaks) +
    scale_y_continuous(breaks = y_breaks) +
    coord_cartesian(ylim = y_limits) +
    labs(
      x = "Lag (months)",
      y = sprintf("%% change in TB notification rate\nper +%d high-exposure days",
                  SCALE_PER),
      title = threshold_titles[[thr]]
    ) +
    theme_fig +
    theme(
      plot.title  = element_text(hjust = 0.5, size = 13, face = "plain"),
      plot.margin = margin(t = 6, r = 8, b = 6, l = 8)
    )
  if (!show_y) {
    p <- p + theme(axis.title.y = element_blank(),
                   axis.text.y  = element_blank(),
                   axis.ticks.y = element_blank())
  }
  p
}

panels <- lapply(seq_along(THRESHOLDS), function(i) {
  build_overlay_panel(THRESHOLDS[i], show_y = (i == 1))
})

composite <- wrap_plots(panels, nrow = 1) +
  plot_layout(guides = "collect") +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.background = element_rect(fill = "white", color = NA))
  ) &
  theme(
    plot.tag        = element_text(face = "plain", size = 14),
    legend.position = "bottom"
  )

pdf_path <- file.path(OUTPUT_DIR, "FigS_microregion_vs_main_lag_response.pdf")
png_path <- file.path(OUTPUT_DIR, "FigS_microregion_vs_main_lag_response.png")
ggsave(pdf_path, composite, width = 15, height = 5.2, device = cairo_pdf, bg = "white")
ggsave(png_path, composite, width = 15, height = 5.2, dpi = 300,        bg = "white")

# ==============================================================================
# CSV OUTPUT
# ==============================================================================
effects_csv <- effects_df
num_cols <- c("cumulative_pct", "cum_lo95", "cum_hi95",
              "avg_monthly_pct", "avg_lo95", "avg_hi95",
              "peak_lag_median_post", "peak_lag_lo95", "peak_lag_hi95")
effects_csv[num_cols] <- lapply(effects_csv[num_cols], round, 2)
csv_path <- file.path(OUTPUT_DIR, "FigS_microregion_vs_main_effects.csv")
write.csv(effects_csv, csv_path, row.names = FALSE)

# ==============================================================================
# CAPTION
# ==============================================================================
# Report unit counts from the PRIMARY-threshold run so the N quoted in the
# caption matches the >25 effect sizes it cites (the municipality analytic
# sample differs marginally across the main runs).
prim    <- effects_df[effects_df$threshold == MAIN_THRESHOLD, ]
e_muni  <- prim[prim$unit == MUNI_LABEL,  ]
e_micro <- prim[prim$unit == MICRO_LABEL, ]
n_muni  <- e_muni$n_spatial_units
n_micro <- e_micro$n_spatial_units
k_main_s  <- paste(k_main,  collapse = "/")
k_micro_s <- paste(k_micro, collapse = "/")

caption <- c(
  paste0(
    "Figure S. Robustness of the wildfire-related PM2.5 to tuberculosis ",
    "lag-response to the choice of spatial unit. Penalized-spline ",
    "distributed-lag models (GFED4.1s high-exposure days, lags 1-24 months), ",
    "Brazil, Jan 1, 2003 - Dec 31, 2023, with state x year and state x month ",
    "fixed effects, a log-population offset, and Conley spatial HAC standard ",
    "errors (cutoff 300 km). The main analysis (pink) fits within-municipality ",
    sprintf("fixed effects (N = %s municipalities); the sensitivity analysis ",
            format(n_muni, big.mark = ",")),
    "(teal) collapses observations to IBGE micro-regions and fits ",
    sprintf("within-microregion fixed effects (N = %s micro-regions).",
            format(n_micro, big.mark = ","))
  ),
  "",
  paste0(
    "Each panel overlays the two spatial units at a single PM2.5 high-exposure ",
    "threshold: (A) >15 ug/m3, (B) >25 ug/m3 (the primary analysis), and ",
    "(C) >35 ug/m3. Lines are the mean percent change in TB notification rates ",
    sprintf("per +%d additional high-exposure days at each lag; shaded bands ", SCALE_PER),
    "are 95% Conley confidence intervals. The dashed horizontal line indicates ",
    "no effect. The y-axis is shared across (A)-(C)."
  ),
  "",
  sprintf(paste0(
    "At the primary >%s ug/m3 threshold (B), the cumulative effect over lags ",
    "1-24 is %+.1f%% (95%% CI %+.1f to %+.1f) at the municipality level and ",
    "%+.1f%% (%+.1f to %+.1f) at the microregion level, with the posterior ",
    "median peak lag at %.0f months (95%% interval %.0f-%.0f) and %.0f months ",
    "(%.0f-%.0f) respectively. The hump-shaped curve, its peak near 12 months, ",
    "and the direction and magnitude of the effect are preserved under spatial ",
    "aggregation, indicating the association is not an artefact of small-area ",
    "noise or of the municipality being the unit of analysis."),
    MAIN_THRESHOLD,
    e_muni$cumulative_pct,  e_muni$cum_lo95,  e_muni$cum_hi95,
    e_micro$cumulative_pct, e_micro$cum_lo95, e_micro$cum_hi95,
    e_muni$peak_lag_median_post,  e_muni$peak_lag_lo95,  e_muni$peak_lag_hi95,
    e_micro$peak_lag_median_post, e_micro$peak_lag_lo95, e_micro$peak_lag_hi95),
  "",
  sprintf(paste0(
    "Peak lags are obtained by Monte Carlo sampling (N = %d) of the model ",
    "coefficients, reconstructing the lag-response for each draw and taking the ",
    "argmax over lags %d-%d; draws whose within-window mean of the lag-response ",
    "was non-positive (no interior peak) were dropped. The microregion models ",
    "use a k = %s lag basis versus k = %s for the municipality models; because ",
    "both bases are penalized, the effective degrees of freedom (not k) govern ",
    "curve flexibility. Cumulative, average-monthly, and peak-lag estimates for ",
    "all thresholds and both spatial units are reported in the accompanying CSV."),
    N_SIM, PEAK_SEARCH_LAGS[1], PEAK_SEARCH_LAGS[2], k_micro_s, k_main_s)
)
caption_path <- file.path(OUTPUT_DIR, "FigS_microregion_vs_main_caption.txt")
writeLines(caption, caption_path)

cat("\n==============================================================\n")
cat("Saved:\n  ",
    paste(c(pdf_path, png_path, csv_path, caption_path), collapse = "\n  "), "\n")
cat("==============================================================\n")
