# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - migration sensitivity (R3-3) vs main analysis
# ---------------------------------------------------------------------------- #
# Description:
#   Supplement figure comparing the headline penalized-DLM PM2.5 -> TB
#   lag-response with the migration sensitivity fits from
#   04_analysis/threshold/26_migration/run_migration_sensitivity.R:
#
#     no_immigrant_cases : immigrant cases (SINAN POP_IMIG == 1) removed from
#                          the outcome; sample unchanged
#     no_roraima         : all Roraima municipalities dropped
#     no_twin_cities     : the 33 IBGE twin cities dropped
#     no_border_strip    : the 590 IBGE border-strip municipalities dropped
#                          (included only if a run exists)
#
#     (A) Lag-response curves, one facet per exclusion, each overlaid on the
#         main analysis (per +14 high-exposure days, Conley 95% CIs).
#     (B) Average monthly effect for every model (80% + 95% intervals).
#     (C) Posterior peak-lag distribution for every model.
#
# Inputs (override before sourcing if needed):
#   MAIN_RUN_DIR -- headline threshold run (lag_response_stageB.rds)
#   MIGR_BASE    -- spline_dlm_threshold_penalized_migration; the latest
#                   full national run per spec is used (_smoke_tests skipped)
# Outputs (OUTPUT_DIR; default FIGURES/manuscript/Supplementary/FigS_migration_sensitivity):
#   FigS_migration_sensitivity.{pdf,png}
#   FigS_migration_sensitivity_effects.csv
#   FigS_migration_sensitivity_peak_lag.csv
#   FigS_migration_sensitivity_caption.txt           (results-free)
#   FigS_migration_sensitivity_accompanying_text.txt (with numbers)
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
if (!exists("MIGR_BASE")) {
  MIGR_BASE <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_migration")
}
if (!exists("MAIN_RESPONSE")) MAIN_RESPONSE <- "lag_response_stageB.rds"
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
                                                         "FigS_migration_sensitivity")

MAIN_LABEL <- "Main analysis"
# spec -> (long label for facets/CSV, short label for panels B/C)
SPEC_INFO <- data.frame(
  spec  = c("no_immigrant_cases", "no_roraima", "no_border_strip", "no_twin_cities"),
  label = c("Immigrant cases excluded", "Roraima excluded",
            "Border strip excluded", "Twin cities excluded"),
  short = c("No immigrant\ncases", "No\nRoraima", "No border\nstrip", "No twin\ncities"),
  stringsAsFactors = FALSE
)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# LOCATE RUNS (latest full national run per spec)
# ==============================================================================
latest_run <- function(spec) {
  d <- list.dirs(MIGR_BASE, recursive = FALSE, full.names = TRUE)
  d <- d[grepl(sprintf("^[0-9]{8}_[0-9]{6}_.*_migration_%s_exceed", spec), basename(d))]
  d <- d[file.exists(file.path(d, "results", sprintf("lag_response_pm25_%s.rds", spec)))]
  if (length(d) == 0) return(NA_character_)
  sort(d, decreasing = TRUE)[1]
}
SPEC_INFO$run_dir <- vapply(SPEC_INFO$spec, latest_run, character(1))
missing <- SPEC_INFO$spec[is.na(SPEC_INFO$run_dir)]
if (length(missing)) cat("No run found (skipped):", paste(missing, collapse = ", "), "\n")
SPEC_INFO <- SPEC_INFO[!is.na(SPEC_INFO$run_dir), ]
stopifnot(nrow(SPEC_INFO) > 0)
for (i in seq_len(nrow(SPEC_INFO))) cat(sprintf("%-20s %s\n", SPEC_INFO$spec[i], basename(SPEC_INFO$run_dir[i])))

MODEL_LEVELS <- c(MAIN_LABEL, SPEC_INFO$label)
short_lab    <- setNames(c("Main", SPEC_INFO$short), MODEL_LEVELS)
# two-colour scheme: main analysis vs every exclusion
MODEL_COLORS <- setNames(c(COLOR_PRIMARY, rep(COLOR_HIGHLIGHT, nrow(SPEC_INFO))), MODEL_LEVELS)

# ==============================================================================
# LOAD LAG-RESPONSES
# ==============================================================================
lc_main <- readRDS(locate_in_run(MAIN_RUN_DIR, MAIN_RESPONSE))
lc_list <- c(
  setNames(list(lc_main), MAIN_LABEL),
  setNames(lapply(seq_len(nrow(SPEC_INFO)), function(i)
    readRDS(file.path(SPEC_INFO$run_dir[i], "results",
                      sprintf("lag_response_pm25_%s.rds", SPEC_INFO$spec[i])))),
    SPEC_INFO$label)
)

sp <- vapply(lc_list, function(x) { s <- attr(x, "scale_per"); if (is.null(s)) NA_real_ else s }, numeric(1))
if (length(unique(na.omit(sp))) > 1) stop("scale_per differs across runs -- curves are not comparable.")

avg_list <- lapply(lc_list, compute_avg, ci_levels = c(0.80, 0.95))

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
    strip.background  = element_blank(),
    strip.text        = element_text(size = 12, face = "plain"),
    legend.title      = element_blank(),
    legend.text       = element_text(size = 11)
  )

# ==============================================================================
# PANEL A - one facet per exclusion, each overlaid on the main analysis
# ==============================================================================
CURVE_COLS <- c("lag", "pct_change", "pct_change_lower", "pct_change_upper")
LEGEND_SENS <- "Sensitivity analysis"
curve_df <- do.call(rbind, lapply(SPEC_INFO$label, function(lab) {
  rbind(
    data.frame(lc_main[, CURVE_COLS], model = MAIN_LABEL,  facet = lab),
    data.frame(lc_list[[lab]][, CURVE_COLS], model = LEGEND_SENS, facet = lab)
  )
}))
curve_df$model <- factor(curve_df$model, levels = c(MAIN_LABEL, LEGEND_SENS))
curve_df$facet <- factor(curve_df$facet, levels = SPEC_INFO$label)
CURVE_COLORS <- setNames(c(COLOR_PRIMARY, COLOR_HIGHLIGHT), c(MAIN_LABEL, LEGEND_SENS))

p_curve <- ggplot(curve_df, aes(x = lag, y = pct_change, color = model, fill = model)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
              alpha = 0.18, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 1.2) +
  facet_wrap(~ facet, nrow = 1) +
  scale_color_manual(values = CURVE_COLORS) +
  scale_fill_manual(values = CURVE_COLORS) +
  scale_x_continuous(breaks = seq(MIN_LAG - 1 + 3, MAX_LAG, by = 3)) +
  labs(x = "Lag (months)",
       y = sprintf("%% change in TB notification rate\nper +%d high-exposure days", SCALE_PER)) +
  theme_fig +
  theme(legend.position = "top",
        legend.justification = "left",
        legend.box.background = element_blank(),
        legend.key = element_blank(),
        legend.key.width = unit(1.0, "cm"),
        legend.margin = margin(0, 0, -4, 0),
        panel.spacing.x = unit(0.8, "lines"),
        plot.margin = margin(t = 4, r = 10, b = 6, l = 8))

# ==============================================================================
# PANEL B - average monthly effect
# ==============================================================================
avg_df <- do.call(rbind, lapply(MODEL_LEVELS, function(m) {
  a <- avg_list[[m]]
  data.frame(model = m, est = a$pct_change, lo80 = a$lo80, hi80 = a$hi80,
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
  theme(plot.margin = margin(t = 6, r = 8, b = 4, l = 8))

# ==============================================================================
# PANEL C - peak-lag posterior (half-box + jitter, Fig 3 convention)
# ==============================================================================
peak_df <- do.call(rbind, lapply(MODEL_LEVELS, function(m) {
  pd <- simulate_peaks(lc_list[[m]], N_SIM, SEED, PEAK_SEARCH_LAGS, PEAK_PROMINENCE_RATIO)
  pd$model <- m
  cat(sprintf("%-26s peak-lag draws dropped: %d / %d (%.1f%%)\n", m,
              sum(pd$low_prominence), nrow(pd), 100 * mean(pd$low_prominence)))
  pd
}))
pct_dropped <- tapply(peak_df$low_prominence, peak_df$model, mean) * 100
peak_df <- peak_df[!peak_df$low_prominence, , drop = FALSE]
peak_df$model <- factor(peak_df$model, levels = MODEL_LEVELS)
peak_df$x_num <- as.numeric(peak_df$model)

BOX_MIN_HEIGHT <- 0.4
box_stats <- do.call(rbind, lapply(split(peak_df, peak_df$model), function(d) {
  qs  <- quantile(d$peak_lag, c(0.025, 0.25, 0.5, 0.75, 0.975), names = FALSE)
  ylo <- qs[2]; ymid <- qs[3]; yhi <- qs[4]
  if (yhi - ylo < BOX_MIN_HEIGHT) { ylo <- ymid - BOX_MIN_HEIGHT / 2; yhi <- ymid + BOX_MIN_HEIGHT / 2 }
  data.frame(model = d$model[1], x_num = d$x_num[1],
             ymin = qs[1], ylo = ylo, ymid = ymid, yhi = yhi, ymax = qs[5])
}))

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

p_peak <- ggplot() +
  geom_segment(data = box_stats, aes(x = x_num + BOX_CENTER, xend = x_num + BOX_CENTER,
                                     y = ymin, yend = ymax, color = model), linewidth = 0.5) +
  geom_segment(data = box_stats, aes(x = x_num + BOX_CENTER - CAP_HALF, xend = x_num + BOX_CENTER + CAP_HALF,
                                     y = ymin, yend = ymin, color = model), linewidth = 0.5) +
  geom_segment(data = box_stats, aes(x = x_num + BOX_CENTER - CAP_HALF, xend = x_num + BOX_CENTER + CAP_HALF,
                                     y = ymax, yend = ymax, color = model), linewidth = 0.5) +
  geom_rect(data = box_stats, aes(xmin = x_num + BOX_CENTER - BOX_HALF_WIDTH,
                                  xmax = x_num + BOX_CENTER + BOX_HALF_WIDTH,
                                  ymin = ylo, ymax = yhi, fill = model),
            color = "gray25", linewidth = 0.4, alpha = 0.9) +
  geom_segment(data = box_stats, aes(x = x_num + BOX_CENTER - BOX_HALF_WIDTH,
                                     xend = x_num + BOX_CENTER + BOX_HALF_WIDTH,
                                     y = ymid, yend = ymid), color = "gray15", linewidth = 0.7) +
  geom_jitter(data = jit_df, aes(x = x_num + JIT_CENTER, y = peak_lag, color = model),
              width = JIT_HALF_WIDTH, height = 0.25, alpha = 0.30, size = 0.55) +
  scale_color_manual(values = MODEL_COLORS, guide = "none") +
  scale_fill_manual(values = MODEL_COLORS, guide = "none") +
  scale_x_continuous(breaks = seq_along(MODEL_LEVELS), labels = short_lab[MODEL_LEVELS],
                     limits = c(0.5, length(MODEL_LEVELS) + 0.5), expand = expansion(mult = 0)) +
  scale_y_continuous(breaks = sort(unique(c(1, seq(3, MAX_LAG, by = 3))))) +
  coord_cartesian(ylim = c(1, PEAK_SEARCH_LAGS[2] + 0.5)) +
  labs(x = NULL, y = "Peak lag (months)") +
  theme_fig +
  theme(plot.margin = margin(t = 6, r = 8, b = 4, l = 8))

peak_summary <- do.call(rbind, lapply(split(peak_df, peak_df$model), function(d) {
  qs <- quantile(d$peak_lag, c(0.025, 0.25, 0.5, 0.75, 0.975), names = FALSE)
  data.frame(model = as.character(d$model[1]), n_draws = nrow(d),
             pct_dropped = round(pct_dropped[[as.character(d$model[1])]], 1),
             median_peak_lag = qs[3], peak_lag_iqr_lo = qs[2], peak_lag_iqr_hi = qs[4],
             peak_lag_lo95 = qs[1], peak_lag_hi95 = qs[5])
}))
print(peak_summary, row.names = FALSE)

# ==============================================================================
# COMPOSE + SAVE
# ==============================================================================
composite <- p_curve / (p_avg | p_peak) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "A",
                  theme = theme(plot.tag = element_text(face = "plain", size = 14),
                                plot.background = element_rect(fill = "white", color = NA)))

pdf_path <- file.path(OUTPUT_DIR, "FigS_migration_sensitivity.pdf")
png_path <- file.path(OUTPUT_DIR, "FigS_migration_sensitivity.png")
ggsave(pdf_path, composite, width = 13, height = 9, device = cairo_pdf, bg = "white")
ggsave(png_path, composite, width = 13, height = 9, dpi = 300, bg = "white")

# ==============================================================================
# CSV OUTPUTS (average monthly + peak lag; no cumulative)
# ==============================================================================
read_effect <- function(i) read.csv(file.path(SPEC_INFO$run_dir[i], "results",
                                              sprintf("pm25_effect_%s.csv", SPEC_INFO$spec[i])))
sample_tbl <- do.call(rbind, lapply(seq_len(nrow(SPEC_INFO)), function(i) {
  e <- read_effect(i)
  data.frame(model = SPEC_INFO$label[i], n_obs = e$n_obs, n_municip = e$n_municip, n_cases = e$n_cases)
}))

effect_csv <- data.frame(model = MODEL_LEVELS, metric = "Average monthly",
                         pct_change = avg_df$est, ci80_lo = avg_df$lo80, ci80_hi = avg_df$hi80,
                         ci95_lo = avg_df$lo95, ci95_hi = avg_df$hi95)
effect_csv[, 3:7] <- round(effect_csv[, 3:7], 3)
effect_csv <- merge(effect_csv, sample_tbl, by = "model", all.x = TRUE, sort = FALSE)
effect_csv <- effect_csv[match(MODEL_LEVELS, effect_csv$model), ]
csv_path <- file.path(OUTPUT_DIR, "FigS_migration_sensitivity_effects.csv")
write.csv(effect_csv, csv_path, row.names = FALSE)

peak_csv_path <- file.path(OUTPUT_DIR, "FigS_migration_sensitivity_peak_lag.csv")
write.csv(peak_summary, peak_csv_path, row.names = FALSE)

# ==============================================================================
# CAPTION (results-free)
# ==============================================================================
spec_desc <- c(
  no_immigrant_cases = "TB cases recorded as immigrants in SINAN removed from the outcome",
  no_roraima         = "all municipalities of Roraima removed",
  no_border_strip    = "all municipalities in the IBGE border strip removed",
  no_twin_cities     = "the IBGE twin cities on the international land border removed"
)
caption <- c(
  paste0(
    "Supplementary Fig. X. Robustness of the wildfire-related PM2.5 to tuberculosis ",
    "lag-response to migration. Penalized-spline distributed-lag model (PM2.5 > ",
    THRESHOLD, " ug/m3 exceedance days, GFED4.1s), Brazil, Jan 1, 2005 - Dec 31, 2023, ",
    "with municipality, state x year, and state x month fixed effects, a log-population ",
    "offset, GeneXpert diagnostic coverage, state pandemic phase, temperature and ",
    "precipitation distributed-lag terms, and Conley spatial HAC standard errors (cutoff ",
    CONLEY_CUTOFF, " km). Each sensitivity analysis re-fits the main model with ",
    paste(spec_desc[SPEC_INFO$spec], collapse = "; "), "."
  ),
  "",
  sprintf(paste0(
    "(A) Lag-response curves for each sensitivity analysis, overlaid on the main analysis. ",
    "Lines are the mean percent change in the TB notification rate per %d additional ",
    "high-exposure days (days above %d ug/m3) at each lag from %d to %d months; shaded ",
    "bands are 95%% Conley confidence intervals. The dashed line indicates no effect."),
    SCALE_PER, THRESHOLD, MIN_LAG, MAX_LAG),
  "",
  sprintf(paste0(
    "(B) Average monthly effect for each model: the geometric mean of the per-month rate ",
    "ratios across the %d-%d month lag window, expressed as the percent change in the TB ",
    "notification rate per %d additional high-exposure days. The white point is the ",
    "central estimate; thick bars show the 80%% interval and thin bars the 95%% interval, ",
    "both from Conley spatial HAC standard errors. The dashed line indicates no effect."),
    MIN_LAG, MAX_LAG, SCALE_PER),
  "",
  sprintf(paste0(
    "(C) Posterior distribution of the peak lag for each model, obtained by Monte Carlo ",
    "sampling (N=%s) of the model coefficients, reconstructing the lag-response curve for ",
    "each draw, and taking the argmax. Draws without an interior peak (non-positive mean ",
    "over the window) were dropped. Boxplots show the median and interquartile range, with ",
    "whiskers at the 2.5th and 97.5th percentiles; points are a subsample of retained draws."),
    format(N_SIM, big.mark = " "))
)
caption_path <- file.path(OUTPUT_DIR, "FigS_migration_sensitivity_caption.txt")
writeLines(caption, caption_path)

# ==============================================================================
# ACCOMPANYING TEXT (numbers)
# ==============================================================================
fmt_ci <- function(a) sprintf("%+.1f%% (95%% CI %.1f to %.1f)", a$pct_change, a$lo95, a$hi95)
fmt_pk <- function(m) {
  r <- peak_summary[peak_summary$model == m, ]
  sprintf("%.0f months (IQR %.0f-%.0f)", r$median_peak_lag, r$peak_lag_iqr_lo, r$peak_lag_iqr_hi)
}
readme_line <- function(run_dir, pattern) {
  x <- readLines(file.path(run_dir, "README.txt"), warn = FALSE)
  trimws(grep(pattern, x, value = TRUE)[1])
}
acc <- c(
  sprintf("Main analysis: %s; peak %s.", fmt_ci(avg_list[[MAIN_LABEL]]), fmt_pk(MAIN_LABEL)),
  unlist(lapply(seq_len(nrow(SPEC_INFO)), function(i) {
    lab <- SPEC_INFO$label[i]
    st  <- sample_tbl[sample_tbl$model == lab, ]
    sprintf("%s: %s; peak %s; %s municipality-months, %s municipalities, %s TB cases. Run note: %s",
            lab, fmt_ci(avg_list[[lab]]), fmt_pk(lab),
            format(st$n_obs, big.mark = ","), format(st$n_municip, big.mark = ","),
            format(st$n_cases, big.mark = ","),
            readme_line(SPEC_INFO$run_dir[i], "removed|Dropped"))
  })),
  "",
  sprintf("Max absolute difference from the main curve at any lag (pp): %s",
          paste(sprintf("%s %.2f", SPEC_INFO$label,
                        vapply(SPEC_INFO$label, function(l)
                          max(abs(lc_list[[l]]$pct_change - lc_main$pct_change)), numeric(1))),
                collapse = "; "))
)
acc_path <- file.path(OUTPUT_DIR, "FigS_migration_sensitivity_accompanying_text.txt")
writeLines(acc, acc_path)
cat(acc, sep = "\n")

cat("\nSaved:\n  ", paste(c(pdf_path, png_path, csv_path, peak_csv_path, caption_path, acc_path),
                          collapse = "\n  "), "\n")
