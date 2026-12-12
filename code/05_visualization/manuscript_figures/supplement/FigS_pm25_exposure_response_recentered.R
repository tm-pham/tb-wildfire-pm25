# ==============================================================================
# Project: TB air pollution
# Title: Supplementary figures - PM2.5 exposure-response, re-centred reference
# Description:
#   Re-centred PM2.5 exposure-response figures from a saved penalized DLNM run
#   (run_penalized_DLNM_pm25.R). The model is not refitted. The script loads
#   the slimmed model with its stored Conley HAC vcov, rebuilds the PM2.5
#   crossbasis from the analysis data and recomputes crosspred() at the chosen
#   centring value.
#
#   Five figures (PNG + PDF), each with the observed exposure as a rug and a
#   PM2.5 grid capped at PRED_MAX:
#     1. overall cumulative exposure-response (summed over lags 1-24)
#     2-5. exposure-response slice at lag 12, 15, 18 and 24 months
#   All are centred (RR = 1) at CEN_VALUE.
#
#   Works for any run of run_penalized_DLNM_pm25.R: the PM2.5 metric is read
#   from the run's README. Default run = the q90 DLNM. For the monthly-mean DLNM
#   (fit: 04_analysis/continuous/DLNM/run_penalized_DLNM_pm25_mean.R) launch with
#     DLNM_RUN=20261211_215055_GFED_fire_penalized_dlnm_pm25_avg_varps_K8_lagns_df4_no_no2_lag1_24_phaseFE \
#       Rscript -e "source('05_visualization/manuscript_figures/supplement/FigS_pm25_exposure_response_recentered.R')"
#   Both runs write a step-contrast CSV with the cumulative AND the average
#   monthly RR; FigS_pm25_step_contrasts_avg_monthly.R combines the two into the
#   two-panel supplementary figure (q90 / mean).
#   Metric-specific defaults (reference value, grid, step contrasts) and output
#   folder are set in section 1b, so the q90 figures are never overwritten.
#
#   The rebuilt crossbasis is validated against the run's saved crosspred
#   (point estimates are vcov-independent) before any figure is produced; the
#   script aborts if the basis does not reproduce the fitted model.
#
# Author: Thi Mui Pham
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. SETUP  (PM25_SOURCE must be set before init.R so REGRESSION_DATA resolves)
# ------------------------------------------------------------------------------
Sys.setenv(PM25_SOURCE = "GFED_fire")
source(here::here("00_config/init.R"))

suppressPackageStartupMessages({
  library(dlnm)
  library(mgcv)
  library(ggplot2)
  library(dplyr)
})

# ==============================================================================
# USER CONFIGURATION  (override any of these before source()-ing if needed)
# ==============================================================================

# Saved penalized DLNM run. The *_conley_fixed files hold the partial-out
# Conley vcov (attr "conley_vcov"), recomputed after the fit by
# recompute_conley_partial_out_dlnm.R. primary_model.rds and
# crosspred_pm25_stageA.rds in the same run carry the raw-block Conley vcov.
if (!exists("RUN_DIR")) {
  RUN_DIR <- file.path(
    PANEL_RESULTS, "spline_dlnm_pm25",
    Sys.getenv("DLNM_RUN",
      "20261123_183227_GFED_fire_penalized_dlnm_pm25_q90_varps_K8_lagns_df4_no_no2_lag1_24_phaseFE")
  )
}
stopifnot(dir.exists(RUN_DIR))
# Model / crosspred files carrying the corrected (partial-out) Conley vcov.
# Runs fitted after the 2026-11-22 fix (commit 2cc636f) have it at fit time
# in primary_model.rds; the 20261123 headline run needed the post-hoc
# recompute (*_conley_fixed.rds).
if (!exists("MODEL_FILE")) {
  MODEL_FILE <- if (file.exists(file.path(RUN_DIR, "models", "stageA_pm25_penalized_dlnm_conley_fixed.rds")))
    "stageA_pm25_penalized_dlnm_conley_fixed.rds" else "primary_model.rds"
}
if (!exists("SAVED_CP_FILE")) {
  SAVED_CP_FILE <- if (file.exists(file.path(RUN_DIR, "results", "crosspred_pm25_stageA_conley_fixed.rds")))
    "crosspred_pm25_stageA_conley_fixed.rds" else "crosspred_pm25_stageA.rds"
}
if (!exists("SLICE_LAGS"))   SLICE_LAGS   <- c(12, 15, 18, 24)  # one figure each
if (!exists("OUT_WIDTH"))    OUT_WIDTH    <- 7
if (!exists("OUT_HEIGHT"))   OUT_HEIGHT   <- 5
# CEN_VALUE, PRED_MAX, SCALE_PER_PM25 and CONTRAST_BREAKS depend on the PM2.5
# metric and are set in section 1b once the run's README has been read.

message("Run directory: ", RUN_DIR)
message("Model file: ", MODEL_FILE, " | saved crosspred: ", SAVED_CP_FILE)

# ==============================================================================
# 1. READ THE RUN'S CONFIGURATION FROM ITS README  (avoid config drift)
# ==============================================================================
# The crossbasis spec is read from the run's README, because the current
# run_penalized_DLNM_pm25.R defaults may differ from those of that run.
readme_path <- file.path(RUN_DIR, "README.txt")
if (!file.exists(readme_path)) readme_path <- file.path(RUN_DIR, "README.md")
stopifnot(file.exists(readme_path))

readme <- readLines(readme_path, warn = FALSE)
.kv <- regmatches(readme, regexec("^\\s*([A-Z0-9_]+)\\s*=\\s*(.+?)\\s*$", readme))
params <- list()
for (m in .kv) if (length(m) == 3) params[[m[2]]] <- m[3]

get_param <- function(key, coerce = identity, default = NULL) {
  if (is.null(params[[key]])) {
    if (is.null(default)) stop("Parameter '", key, "' not found in ", readme_path)
    return(default)
  }
  coerce(params[[key]])
}

PM25_SOURCE_RUN    <- get_param("PM25_SOURCE")
PM25_METRIC        <- get_param("PM25_METRIC")
MIN_LAG            <- get_param("MIN_LAG", as.integer)
MAX_LAG            <- get_param("MAX_LAG", as.integer)
PM25_VAR_PENALIZED <- get_param("PM25_VAR_PENALIZED", as.logical)
PM25_LAG_PENALIZED <- get_param("PM25_LAG_PENALIZED", as.logical)
PM25_VAR_DF        <- get_param("PM25_VAR_DF", as.integer)
PM25_LAG_DF        <- get_param("PM25_LAG_DF", as.integer)
RUN_START_DATE     <- get_param("START_DATE", as.Date)
RUN_END_DATE       <- get_param("END_DATE", as.Date)

# Stop if RUN_DIR was built from a different PM2.5 source than the panel
# init.R loaded.
if (!identical(PM25_SOURCE_RUN, Sys.getenv("PM25_SOURCE"))) {
  stop("Run was built with PM25_SOURCE = '", PM25_SOURCE_RUN,
       "' but Sys.getenv('PM25_SOURCE') = '", Sys.getenv("PM25_SOURCE"),
       "'. Set Sys.setenv(PM25_SOURCE = '", PM25_SOURCE_RUN,
       "') at the top before source()-ing init.R.")
}

message(sprintf(
  "Crossbasis spec from README: metric=%s, argvar=%s(df=%d), arglag=%s(df=%d), lag %d-%d",
  PM25_METRIC,
  if (PM25_VAR_PENALIZED) "ps" else "ns", PM25_VAR_DF,
  if (PM25_LAG_PENALIZED) "ps" else "ns", PM25_LAG_DF,
  MIN_LAG, MAX_LAG))

# ==============================================================================
# 1b. METRIC-DEPENDENT DEFAULTS  (override any of these before source()-ing)
# ==============================================================================
# q90 (headline): reference 15 ug/m3, +10 steps 5->35, grid to 50.
# Monthly mean: the distribution sits ~40% lower (median 0.9, p90 4.9, p99 15.6,
# p99.5 21.9 ug/m3 over 2005-2023 municipality-months, vs 1.6 / 8.1 / 24.6 /
# 33.0 for q90), so 15 would be the 99th percentile. Reference 5 ug/m3 (~p90),
# +5 steps 5->25 (as reported in Supplementary Section S2.8), grid to 30. The
# 20->25 step is thin (0.6% of muni-months > 20, 0.38% > 25) but about as well
# supported as the q90 25->35 step (~1% > 25, 0.43% > 35). The exploratory copy
# (05_visualization/exploratory/32_...) runs 0->30.
METRIC_DEFAULTS <- list(
  q90_pm25 = list(cen = 15, pred_max = 50, scale = 10, breaks = c(5, 15, 25, 35)),
  avg_pm25 = list(cen = 5,  pred_max = 30, scale = 5,  breaks = seq(5, 25, by = 5))
)
md <- METRIC_DEFAULTS[[PM25_METRIC]]
if (is.null(md)) stop("No figure defaults for PM25_METRIC = '", PM25_METRIC,
                      "'; add an entry to METRIC_DEFAULTS.")
if (!exists("CEN_VALUE"))       CEN_VALUE       <- md$cen       # centring / reference PM2.5 (ug/m3)
if (!exists("PRED_MAX"))        PRED_MAX        <- md$pred_max  # upper limit of the PM2.5 grid
if (!exists("SCALE_PER_PM25"))  SCALE_PER_PM25  <- md$scale     # contrast for the values table
if (!exists("CONTRAST_BREAKS")) CONTRAST_BREAKS <- md$breaks    # consecutive cumulative-RR increases
STEP_SIZES <- unique(diff(CONTRAST_BREAKS))

PM25_METRIC_LABEL <- c(avg_pm25 = "monthly mean", q90_pm25 = "monthly 90th-percentile")[PM25_METRIC]
message("Centring value: ", CEN_VALUE, " ug/m3 | grid 0-", PRED_MAX,
        " ug/m3 | steps: ", paste(CONTRAST_BREAKS, collapse = "->"),
        " | slice lags: ", paste(SLICE_LAGS, collapse = ", "))

# ==============================================================================
# 2. LOAD + CLEAN DATA  (replicates the run's data prep exactly)
# ==============================================================================
message("Loading analysis data ...")
analysis_data <- readRDS(file.path(DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA)) %>%
  filter(date_month >= RUN_START_DATE & date_month <= RUN_END_DATE)

# Rebuild a sample that reproduces the fitted PM2.5 crossbasis. Only the
# exposure range matters: the var dimension is a P-spline with knots over
# [min, max] of the pooled exposure, and the lag dimension does not depend on
# the sample. max_zero_frac = 1.0 keeps every municipality with a complete lag
# panel, which reproduces the run's pooled q90 range [0, 144.253].
# require_full_panel + max_lag drop the first MAX_LAG warm-up months so the
# lag matrix has no NAs. Section 5 stops if the rebuilt basis does not match.
cleaned <- clean_panel_data(
  data                = analysis_data,
  min_population      = 500,
  max_zero_frac       = 1.0,
  min_pm25_coverage   = 0.5,
  max_lag             = MAX_LAG,
  require_full_panel  = TRUE,
  analysis_start_year = 2003
)
analysis_df <- cleaned$data
rm(analysis_data); invisible(gc())
message(sprintf("Cleaned sample: %d rows, %d municipalities",
                nrow(analysis_df), dplyr::n_distinct(analysis_df$code_municip)))
# First fitted outcome year (the first MAX_LAG months are lag warm-up only).
RUN_FIT_START_YEAR <- format(min(analysis_df$date_month), "%Y")

# ==============================================================================
# 3. REBUILD THE PM2.5 CROSSBASIS  (identical spec to the run)
# ==============================================================================
PM25_LAG_VARS <- paste0(PM25_METRIC, "_mean_lag", MIN_LAG:MAX_LAG, "mo")
stopifnot(all(PM25_LAG_VARS %in% names(analysis_df)))
pm25_lag_mat <- as.matrix(analysis_df[, PM25_LAG_VARS])

pm25_argvar <- if (PM25_VAR_PENALIZED) list(fun = "ps", df = PM25_VAR_DF) else list(fun = "ns", df = PM25_VAR_DF)
pm25_arglag <- if (PM25_LAG_PENALIZED) list(fun = "ps", df = PM25_LAG_DF) else list(fun = "ns", df = PM25_LAG_DF)

cb_pm25 <- crossbasis(
  pm25_lag_mat,
  lag    = c(MIN_LAG, MAX_LAG),
  argvar = pm25_argvar,
  arglag = pm25_arglag
)
message(sprintf("Rebuilt crossbasis: %d columns", ncol(cb_pm25)))

PM25_MEDIAN <- median(pm25_lag_mat[, 1], na.rm = TRUE)

# ==============================================================================
# 4. LOAD SAVED MODEL + ASSEMBLE HYBRID (Conley) VCOV
# ==============================================================================
model <- readRDS(file.path(RUN_DIR, "models", MODEL_FILE))
cb_coef <- grep("^cb_pm25", names(coef(model)), value = TRUE)
if (length(cb_coef) != ncol(cb_pm25)) {
  stop("Rebuilt crossbasis has ", ncol(cb_pm25), " columns but the model has ",
       length(cb_coef), " cb_pm25 coefficients - crossbasis spec does not match the fit.")
}

conley_cb <- attr(model, "conley_vcov")
if (is.null(conley_cb)) {
  stop("Saved model has no 'conley_vcov' attribute; cannot reproduce the run's SEs.")
}
message("Conley vcov: ", if (is.null(attr(model, "vcov_type"))) "(no vcov_type attribute)" else attr(model, "vcov_type"))
if (!grepl("partial-out", paste(attr(model, "vcov_type"), collapse = " "))) {
  warning("MODEL_FILE does not declare a partial-out (corrected) Conley vcov: ", MODEL_FILE)
}
# The cb block comes from the stored Conley vcov. Only cb columns enter
# crosspred(), so the rest does not matter. unconditional = FALSE uses Vp
# (Vc is dropped when the model is slimmed).
vcov_hybrid <- build_hybrid_vcov(model, conley_cb, "cb_pm25", unconditional = FALSE)

# dlnm::crosspred() ignores a supplied `vcov` when `model` is also given and
# uses vcov(model) (the Bayesian Vp). Use the coef/vcov interface so the
# Conley block is used.
cb_beta <- coef(model)[cb_coef]
cb_V    <- vcov_hybrid[cb_coef, cb_coef]
cp_conley <- function(...) {
  crosspred(cb_pm25, coef = cb_beta, vcov = cb_V, model.link = "log", ...)
}

# ==============================================================================
# 5. VALIDATE the rebuilt basis against the run's saved crosspred
#    (point estimates depend only on basis + coef, not on the vcov)
# ==============================================================================
saved_cp_path <- file.path(RUN_DIR, "results", SAVED_CP_FILE)
if (file.exists(saved_cp_path)) {
  saved_cp <- readRDS(saved_cp_path)
  at_chk <- if (!is.null(saved_cp$predvar)) saved_cp$predvar else as.numeric(names(saved_cp$allRRfit))
  cp_chk <- cp_conley(at = at_chk, cen = saved_cp$cen, cumul = TRUE)
  max_dlog <- max(abs(log(cp_chk$allRRfit) - log(saved_cp$allRRfit)), na.rm = TRUE)
  message(sprintf("Validation: max |delta log cumulative RR| vs saved crosspred = %.2e", max_dlog))
  if (max_dlog > 1e-4) {
    stop("Rebuilt crossbasis does NOT reproduce the saved crosspred (delta = ",
         signif(max_dlog, 3), "). Check the crossbasis spec / cleaned sample.")
  }
  # The saved crosspred used the partial-out Conley block, so its SEs must
  # also be reproduced. This catches a model file with the raw-block vcov.
  ok_se <- is.finite(saved_cp$allse) & saved_cp$allse > 0
  max_rel_se <- max(abs(cp_chk$allse[ok_se] / saved_cp$allse[ok_se] - 1))
  message(sprintf("Validation: max relative SE difference vs saved crosspred = %.2e", max_rel_se))
  if (max_rel_se > 1e-3) {
    stop("Hybrid vcov does NOT reproduce the saved crosspred SEs (max rel diff = ",
         signif(max_rel_se, 3), "). Check MODEL_FILE / SAVED_CP_FILE.")
  }
} else {
  message("Saved crosspred not found at ", saved_cp_path,
          " - skipping basis-reproduction check.")
}

# ==============================================================================
# 6. RECOMPUTE crosspred AT THE NEW CENTRING VALUE
# ==============================================================================
pm25_at <- sort(unique(c(
  seq(0, PRED_MAX, length.out = 200),
  CEN_VALUE, CEN_VALUE + SCALE_PER_PM25
)))

cp <- cp_conley(
  at    = pm25_at,
  cen   = CEN_VALUE,
  bylag = 1,
  cumul = TRUE
)

# Observed-exposure sample for the rug (lag-1 exposure, capped at the grid max)
set.seed(42)
rug_vals <- pm25_lag_mat[, 1]
rug_vals <- rug_vals[is.finite(rug_vals) & rug_vals <= PRED_MAX]
rug_vals <- sample(rug_vals, min(20000L, length(rug_vals)))

# ==============================================================================
# 7. PLOT HELPER  (single-panel exposure-response, rug at bottom)
# ==============================================================================
make_er_plot <- function(df, y_lab) {
  ggplot(df, aes(x = pm25)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
    geom_vline(xintercept = CEN_VALUE, linetype = "dotted", colour = "grey60") +
    geom_ribbon(aes(ymin = rr_lower, ymax = rr_upper),
                fill = COLOR_PRIMARY, alpha = 0.18) +
    geom_line(aes(y = rr), colour = COLOR_PRIMARY, linewidth = 0.9) +
    geom_rug(data = data.frame(x = rug_vals), aes(x = x), inherit.aes = FALSE,
             sides = "b", colour = adjustcolor("grey30", alpha.f = 0.12),
             length = unit(0.025, "npc")) +
    scale_x_continuous(breaks = seq(0, PRED_MAX, by = if (PRED_MAX <= 30) 5 else 10)) +
    coord_cartesian(xlim = c(0, PRED_MAX)) +
    labs(x = bquote(PM[2.5] ~ "(µg/" * m^3 * ")"), y = y_lab) +
    theme_project(base_size = 12) +
    theme(panel.grid.minor = element_blank())
}

# ==============================================================================
# 8. BUILD THE FIVE CURVES + FIGURES
# ==============================================================================
# q90 keeps the original (manuscript) name; other metrics get their own name
# and folder, e.g. FigS_pm25_mean_exposure_response_centered5/.
metric_tag <- c(q90_pm25 = "", avg_pm25 = "_mean")[PM25_METRIC]
base_name  <- paste0("FigS_pm25", metric_tag, "_exposure_response")
cen_tag    <- paste0("centered", sub("\\.", "p", format(CEN_VALUE)))
output_dir <- if (exists("OUTPUT_DIR")) OUTPUT_DIR else
  file.path(FIGURES, "manuscript", "Supplementary", paste0(base_name, "_", cen_tag))
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

save_fig <- function(plot, tag) {
  for (ext in c("png", "pdf")) {
    ggsave(file.path(output_dir, sprintf("%s_%s_%s.%s", base_name, tag, cen_tag, ext)),
           plot, width = OUT_WIDTH, height = OUT_HEIGHT, dpi = 320)
  }
  message("  saved: ", sprintf("%s_%s_%s.{png,pdf}", base_name, tag, cen_tag))
}

# dlnm's contour is a base-R (filled.contour) plot, so it needs its own devices.
save_base_fig <- function(tag, draw, width = 8, height = 6) {
  png(file.path(output_dir, sprintf("%s_%s_%s.png", base_name, tag, cen_tag)),
      width = width, height = height, units = "in", res = 320)
  draw(); dev.off()
  pdf(file.path(output_dir, sprintf("%s_%s_%s.pdf", base_name, tag, cen_tag)),
      width = width, height = height)
  draw(); dev.off()
  message("  saved: ", sprintf("%s_%s_%s.{png,pdf}", base_name, tag, cen_tag))
}

# --- 8a. Overall cumulative exposure-response ---
er_overall <- data.frame(
  pm25     = as.numeric(names(cp$allRRfit)),
  rr       = unname(cp$allRRfit),
  rr_lower = unname(cp$allRRlow),
  rr_upper = unname(cp$allRRhigh)
)
p_cum <- make_er_plot(er_overall, "Cumulative relative risk of TB notification")
save_fig(p_cum, "cumulative")

# --- 8b-e. Exposure-response slice at each requested lag ---
curve_list <- list(cumulative = transform(er_overall, panel = "cumulative"))
for (L in SLICE_LAGS) {
  er_L <- extract_er_slice(cp, L)        # pm25 / rr / rr_lower / rr_upper at lag L
  p_L  <- make_er_plot(er_L, "Relative risk of TB notification")
  save_fig(p_L, sprintf("lag%d", L))
  curve_list[[paste0("lag", L)]] <- transform(er_L, panel = paste0("lag", L))
}

# --- 8f. Contour of the RR surface over the PM2.5 x lag plane ---------------
# Reuses the same crosspred (centred at CEN_VALUE), so RR = 1 runs along the
# x = CEN_VALUE line at every lag.
draw_contour <- function() {
  plot(cp, ptype = "contour",
       xlab = bquote(PM[2.5] ~ "(µg/" * m^3 * ")"),
       ylab = "Lag (months)",
       main = "",
       key.title = title("RR"))
}
save_base_fig("contour", draw_contour)

# --- 8g. Cumulative RR for consecutive exposure increases (5->15, 15->25, ...)
# Each increase a->b is its own crosspred centred at a, so the CI uses the
# basis difference B(b) - B(a) under the hybrid Conley vcov. Centring cancels
# in the point estimate but not in the SE. 80% and 95% CIs are reconstructed
# log-symmetrically from the cumulative log-RR SE, as in the other forest plots.
z80 <- qnorm(0.90); z95 <- qnorm(0.975)
# Project convention: report the AVERAGE MONTHLY effect with the PEAK LAG, not
# the cumulative effect. Average monthly log-RR = cumulative log-RR / n_lags
# (CI scaled the same way, since it is a fixed linear transform). Peak lag = lag
# with the largest lag-specific RR for the same a->b contrast, with its CI.
N_LAGS <- MAX_LAG - MIN_LAG + 1L
cumulative_step <- function(a, b) {
  cpc <- cp_conley(at = c(a, b), cen = a, bylag = 1, cumul = TRUE)
  i   <- which.min(abs(as.numeric(names(cpc$allRRfit)) - b))
  fit <- unname(cpc$allfit[i]); se <- unname(cpc$allse[i])
  lag_fit <- unname(cpc$matfit[i, ]); lag_se <- unname(cpc$matse[i, ])
  j <- which.max(lag_fit)
  c(rr   = exp(fit),
    lo80 = exp(fit - z80 * se), hi80 = exp(fit + z80 * se),
    lo95 = exp(fit - z95 * se), hi95 = exp(fit + z95 * se),
    avg_rr   = exp(fit / N_LAGS),
    avg_lo80 = exp((fit - z80 * se) / N_LAGS), avg_hi80 = exp((fit + z80 * se) / N_LAGS),
    avg_lo95 = exp((fit - z95 * se) / N_LAGS), avg_hi95 = exp((fit + z95 * se) / N_LAGS),
    peak_lag  = cp_lag_seq(cpc)[j],
    peak_rr   = exp(lag_fit[j]),
    peak_lo95 = exp(lag_fit[j] - z95 * lag_se[j]),
    peak_hi95 = exp(lag_fit[j] + z95 * lag_se[j]))
}

steps <- lapply(seq_len(length(CONTRAST_BREAKS) - 1L), function(k) {
  a <- CONTRAST_BREAKS[k]; b <- CONTRAST_BREAKS[k + 1L]
  v <- cumulative_step(a, b)
  data.frame(from = a, to = b,
             label = sprintf("%g to %g µg/m³", a, b),
             rr = v["rr"], lo80 = v["lo80"], hi80 = v["hi80"],
             lo95 = v["lo95"], hi95 = v["hi95"],
             pct_change = (v["rr"] - 1) * 100,
             avg_rr = v["avg_rr"], avg_lo80 = v["avg_lo80"], avg_hi80 = v["avg_hi80"],
             avg_lo95 = v["avg_lo95"], avg_hi95 = v["avg_hi95"],
             avg_pct_change = (v["avg_rr"] - 1) * 100,
             peak_lag = v["peak_lag"], peak_rr = v["peak_rr"],
             peak_lo95 = v["peak_lo95"], peak_hi95 = v["peak_hi95"],
             row.names = NULL)
})
step_df <- do.call(rbind, steps)
step_df$label <- factor(step_df$label, levels = step_df$label)
message("Cumulative RR for consecutive PM2.5 increases:")
for (i in seq_len(nrow(step_df))) {
  message(sprintf("  %s : RR = %.3f  (80%% %.3f-%.3f; 95%% %.3f-%.3f)",
                  step_df$label[i], step_df$rr[i],
                  step_df$lo80[i], step_df$hi80[i], step_df$lo95[i], step_df$hi95[i]))
}
message("Average monthly RR (cumulative / ", N_LAGS, " lags) and peak lag:")
for (i in seq_len(nrow(step_df))) {
  message(sprintf("  %s : avg monthly RR = %.4f (95%% %.4f-%.4f) | peak lag %d mo, RR %.4f (95%% %.4f-%.4f)",
                  step_df$label[i], step_df$avg_rr[i], step_df$avg_lo95[i], step_df$avg_hi95[i],
                  as.integer(step_df$peak_lag[i]), step_df$peak_rr[i],
                  step_df$peak_lo95[i], step_df$peak_hi95[i]))
}

# Numeric annotation (RR with 95% CI) in a right-hand column; expand x to fit it.
step_df$lab <- sprintf("%.2f (%.2f-%.2f)", step_df$rr, step_df$lo95, step_df$hi95)
lab_x    <- max(step_df$hi95) * 1.06
x_lo     <- min(c(step_df$lo95, 1)) * 0.98
x_hi     <- lab_x * 1.22

# Thin line = 95% CI, thick line = 80% CI (drawn over it), open white point.
p_steps <- ggplot(step_df, aes(y = label)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_linerange(aes(xmin = lo95, xmax = hi95), orientation = "y",
                 linewidth = 0.6, colour = COLOR_PRIMARY) +
  geom_linerange(aes(xmin = lo80, xmax = hi80), orientation = "y",
                 linewidth = 1.9, colour = COLOR_PRIMARY) +
  geom_point(aes(x = rr), shape = 21, fill = "white", colour = COLOR_PRIMARY,
             size = 3.1, stroke = 1.1) +
  geom_text(aes(x = lab_x, label = lab), hjust = 0, size = 3.4) +
  scale_y_discrete(limits = rev(levels(step_df$label))) +
  scale_x_log10() +
  coord_cartesian(xlim = c(x_lo, x_hi)) +
  labs(x = "Cumulative relative risk of TB notification",
       y = bquote("PM"[2.5] ~ "increase (µg/" * m^3 * ")")) +
  theme_project(base_size = 12) +
  theme(panel.grid.minor = element_blank())

breaks_tag  <- paste(CONTRAST_BREAKS, collapse = "_")
steps_name  <- sprintf("%s_step_contrasts_%s", base_name, breaks_tag)
for (ext in c("png", "pdf")) {
  ggsave(file.path(output_dir, paste0(steps_name, ".", ext)),
         p_steps, width = 7, height = 1.1 + 0.75 * nrow(step_df), dpi = 320)
}
write.csv(step_df[, c("from", "to", "rr", "lo80", "hi80", "lo95", "hi95", "pct_change",
                      "avg_rr", "avg_lo80", "avg_hi80", "avg_lo95", "avg_hi95", "avg_pct_change",
                      "peak_lag", "peak_rr", "peak_lo95", "peak_hi95")],
          file.path(output_dir, paste0(steps_name, ".csv")), row.names = FALSE)
message("  saved: ", steps_name, ".{png,pdf,csv}")

# --- 8g'. Same steps on the AVERAGE MONTHLY scale, peak lag annotated --------
step_df$avg_lab <- sprintf("%.3f (%.3f-%.3f), peak lag %d mo",
                           step_df$avg_rr, step_df$avg_lo95, step_df$avg_hi95,
                           as.integer(step_df$peak_lag))
avg_lab_x <- max(step_df$avg_hi95) * 1.004
avg_x_lo  <- min(c(step_df$avg_lo95, 1)) * 0.998
avg_x_hi  <- avg_lab_x * 1.03
p_steps_avg <- ggplot(step_df, aes(y = label)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_linerange(aes(xmin = avg_lo95, xmax = avg_hi95), orientation = "y",
                 linewidth = 0.6, colour = COLOR_PRIMARY) +
  geom_linerange(aes(xmin = avg_lo80, xmax = avg_hi80), orientation = "y",
                 linewidth = 1.9, colour = COLOR_PRIMARY) +
  geom_point(aes(x = avg_rr), shape = 21, fill = "white", colour = COLOR_PRIMARY,
             size = 3.1, stroke = 1.1) +
  geom_text(aes(x = avg_lab_x, label = avg_lab), hjust = 0, size = 3.4) +
  scale_y_discrete(limits = rev(levels(step_df$label))) +
  coord_cartesian(xlim = c(avg_x_lo, avg_x_hi)) +
  labs(x = "Average monthly relative risk of TB notification",
       y = bquote("PM"[2.5] ~ "increase (µg/" * m^3 * ")")) +
  theme_project(base_size = 12) +
  theme(panel.grid.minor = element_blank())
steps_avg_name <- sprintf("%s_step_contrasts_avg_monthly_%s", base_name, breaks_tag)
for (ext in c("png", "pdf")) {
  ggsave(file.path(output_dir, paste0(steps_avg_name, ".", ext)),
         p_steps_avg, width = 8.5, height = 1.1 + 0.75 * nrow(step_df), dpi = 320)
}
message("  saved: ", steps_avg_name, ".{png,pdf}")

# --- 8h. Methods + interpretation text for the appendix --------------------
edf_pm25 <- sum(model$edf[grep("^cb_pm25", names(coef(model)))])
lag_seq  <- cp_lag_seq(cp)
PM25_HI  <- if (PM25_METRIC == "q90_pm25") 35 else max(CONTRAST_BREAKS)  # representative high exposure
ix_hi    <- which.min(abs(cp$predvar - PM25_HI))
peak_lag <- lag_seq[which.max(cp$matRRfit[ix_hi, ])] # lag of maximum RR there
fmt_rr   <- function(i) sprintf("%.2f (%.2f-%.2f)",
                                step_df$rr[i], step_df$lo95[i], step_df$hi95[i])

# Interpretation paragraphs. The q90 wording (shape claims, 5/15/25/35 steps)
# was written from the q90 results; any other metric gets descriptive text
# only, to be rewritten once its figures have been inspected.
step_lines <- paste(sprintf("%s, %s", gsub(" µg/m³", "", step_df$label), sapply(seq_len(nrow(step_df)), fmt_rr)),
                    collapse = "; ")
interp_text <- if (PM25_METRIC == "q90_pm25") c(
  sprintf("%s_cumulative_%s.png shows the overall cumulative relative risk of TB notification as a function of monthly PM2.5, referenced to %g ug/m3 and summed over lags %d-%d months. The relationship is monotonically increasing and convex: it is essentially flat across the low concentrations where most municipality-months lie (shown by the rug), and steepens progressively above roughly 20-25 ug/m3. The confidence band widens markedly in the upper tail, reflecting the sparse observations at high wildfire-smoke concentrations.",
          base_name, cen_tag, CEN_VALUE, MIN_LAG, MAX_LAG),
  sprintf("%s_contour_%s.png shows the full relative-risk surface over the PM2.5 (horizontal axis) by lag (vertical axis) plane, referenced to %g ug/m3 so that the relative risk equals one along the vertical line at that concentration. Elevated risk is concentrated at high PM2.5 and at lags of approximately %d months, consistent with a delayed effect of smoke exposure on subsequent TB notification, with little departure from the null at low concentrations or short lags.",
          base_name, cen_tag, CEN_VALUE, peak_lag),
  sprintf("%s.png shows the cumulative relative risk for successive 10 ug/m3 increases in PM2.5 (relative risks with 95%% confidence intervals): 5 to 15 ug/m3, %s; 15 to 25 ug/m3, %s; and 25 to 35 ug/m3, %s. The effect of an identical +10 ug/m3 increment grows as the baseline concentration rises, confirming the convex, supra-linear dose-response seen in the other two figures. The lowest increase falls in the data-dense part of the exposure distribution and is estimated precisely, whereas the 25-to-35 increase lies in a sparse, high-concentration range and is correspondingly uncertain. On each row the open point marks the central estimate and the thick and thin bars show the 80%% and 95%% confidence intervals.",
          steps_name, fmt_rr(1), fmt_rr(2), fmt_rr(3))
) else c(
  sprintf("%s_cumulative_%s.png shows the overall cumulative relative risk of TB notification as a function of %s wildfire-related PM2.5, referenced to %g ug/m3 and summed over lags %d-%d months. [Describe the shape after inspecting the figure.]",
          base_name, cen_tag, PM25_METRIC_LABEL, CEN_VALUE, MIN_LAG, MAX_LAG),
  sprintf("%s_contour_%s.png shows the relative-risk surface over the PM2.5 by lag plane, referenced to %g ug/m3. At %g ug/m3 the lag-specific relative risk is largest at a lag of %d months.",
          base_name, cen_tag, CEN_VALUE, PM25_HI, peak_lag),
  sprintf("%s.png shows the cumulative relative risk for successive %s ug/m3 increases in %s PM2.5 (relative risks with 95%% confidence intervals, from-to in ug/m3): %s. On each row the open point marks the central estimate and the thick and thin bars show the 80%% and 95%% confidence intervals.",
          steps_name, paste(STEP_SIZES, collapse = "/"), PM25_METRIC_LABEL, step_lines)
)

methods_interp <- c(
  "METHODS (appendix)",
  "",
  sprintf("Exposure-response associations for the %s of wildfire-related PM2.5 were estimated with a penalized distributed-lag non-linear model (DLNM). The exposure-response dimension used a penalized P-spline (maximum basis dimension %d) and the lag-response dimension a natural cubic spline (%d degrees of freedom) over a %d-%d month lag window; the cross-basis penalty was built with cbPen() and its smoothing parameter selected by fast REML, yielding %.1f effective degrees of freedom. Monthly TB notification counts were modelled with a Poisson log link via mgcv::bam(), with municipality, state-by-year and state-by-month fixed effects and a log-population offset, and additional adjustment for temperature and precipitation cross-bases, GeneXpert diagnostic-test coverage and pandemic phase. Confidence intervals for the cross-basis terms were obtained from bespoke post-hoc Conley spatial heteroskedasticity- and autocorrelation-consistent (HAC) standard errors with a 300 km cutoff, computed on the Bayesian posterior covariance of the penalized fit.",
          PM25_METRIC_LABEL, PM25_VAR_DF, PM25_LAG_DF, MIN_LAG, MAX_LAG, edf_pm25),
  sprintf("The cumulative (overall) relative risk at a given PM2.5 concentration is the exponential of the lag-specific log relative risks summed across lags %d-%d months, expressed relative to a reference concentration of %g ug/m3 (at which the relative risk equals one by construction). For the consecutive-increase comparison, each increase from a to b ug/m3 was computed as a separate prediction referenced to its own lower bound a: although the point estimate is invariant to the reference concentration, the standard error depends on the spline difference between b and a. The 80%% and 95%% confidence intervals were reconstructed log-symmetrically from the Conley standard error of the cumulative log relative risk.",
          MIN_LAG, MAX_LAG, CEN_VALUE),
  "",
  "INTERPRETATION",
  "",
  interp_text
)
writeLines(methods_interp,
           file.path(output_dir, paste0(base_name, "_methods_interpretation.txt")))
message("  saved: ", base_name, "_methods_interpretation.txt")

# ==============================================================================
# 9. SAVE CURVE DATA + KEY CONTRASTS  (numbers kept out of the caption)
# ==============================================================================
curves_df <- dplyr::bind_rows(curve_list)
saveRDS(curves_df, file.path(output_dir, paste0(base_name, "_", cen_tag, "_curves.rds")))

# RR (reference = CEN_VALUE) at CEN_VALUE + SCALE_PER_PM25, per panel
target <- CEN_VALUE + SCALE_PER_PM25
contrast_at <- function(df) {
  i <- which.min(abs(df$pm25 - target))
  c(rr = df$rr[i], rr_lower = df$rr_lower[i], rr_upper = df$rr_upper[i])
}
contrast_tbl <- do.call(rbind, lapply(names(curve_list), function(nm) {
  v <- contrast_at(curve_list[[nm]])
  data.frame(panel = nm, contrast_from = CEN_VALUE, contrast_to = target,
             rr = v["rr"], rr_lower = v["rr_lower"], rr_upper = v["rr_upper"],
             pct_change = (v["rr"] - 1) * 100,
             row.names = NULL)
}))
write.csv(contrast_tbl,
          file.path(output_dir, paste0(base_name, "_", cen_tag, "_contrasts.csv")),
          row.names = FALSE)

# ==============================================================================
# 10. PER-FIGURE CAPTIONS  (one <figure>_caption.txt each; results-free)
# ==============================================================================
ref_str    <- paste0(format(CEN_VALUE), " µg/m3")
lag_window <- paste0(MIN_LAG, "-", MAX_LAG)
cap_model  <- paste0(
  "PM2.5 is the GFED4.1s wildfire-related ", PM25_METRIC_LABEL, " metric. ",
  "Estimates are from a penalized distributed-lag non-linear model of monthly TB ",
  "notification counts (Poisson, log-population offset) with municipality, ",
  "state-by-year and state-by-month fixed effects, adjusted for temperature and ",
  "precipitation cross-bases, GeneXpert diagnostic-test coverage and pandemic ",
  "phase; confidence intervals derive from Conley spatial HAC standard errors ",
  "(300 km cutoff). Brazil, Jan 1, ", RUN_FIT_START_YEAR, " - Dec 31, 2023.")

captions <- list()

captions[[paste0(base_name, "_cumulative_", cen_tag)]] <- c(
  "Figure S. Cumulative exposure-response between monthly wildfire-related PM2.5 and tuberculosis notification.",
  "",
  paste0("The curve shows the overall cumulative relative risk of TB notification, summed over lags ",
         lag_window, " months, as a function of monthly PM2.5, referenced to ", ref_str,
         " (vertical dotted line, where the relative risk equals one by construction); the horizontal ",
         "dashed line marks the null. The shaded band is the 95% confidence interval and the rug along ",
         "the bottom shows the distribution of observed municipality-month PM2.5. ", cap_model))

for (L in SLICE_LAGS) {
  captions[[paste0(base_name, "_lag", L, "_", cen_tag)]] <- c(
    paste0("Figure S. Exposure-response between monthly wildfire-related PM2.5 and tuberculosis notification at a lag of ", L, " months."),
    "",
    paste0("The curve shows the relative risk of TB notification associated with monthly PM2.5 ", L,
           " months earlier, as a function of PM2.5, referenced to ", ref_str,
           " (vertical dotted line, where the relative risk equals one by construction); the horizontal ",
           "dashed line marks the null. The shaded band is the 95% confidence interval and the rug along ",
           "the bottom shows the distribution of observed municipality-month PM2.5. ", cap_model))
}

captions[[paste0(base_name, "_contour_", cen_tag)]] <- c(
  "Figure S. Relative-risk surface for monthly wildfire-related PM2.5 and tuberculosis notification across exposure and lag.",
  "",
  paste0("The contour shows the relative risk of TB notification over the joint plane of monthly PM2.5 ",
         "(horizontal axis) and lag in months (vertical axis), referenced to ", ref_str,
         " so that the relative risk equals one along the vertical line at that concentration; colour ",
         "denotes the relative risk (key at right). ", cap_model))

captions[[steps_name]] <- c(
  "Figure S. Cumulative relative risk of tuberculosis notification for successive increases in monthly wildfire-related PM2.5.",
  "",
  paste0("Each row shows the overall cumulative relative risk of TB notification, summed over lags ",
         lag_window, " months, for a ", paste(STEP_SIZES, collapse = "/"), " µg/m3 increase in PM2.5 referenced to the lower bound of the ",
         "increase. Open points mark the central estimates; thick and thin bars show the 80% and 95% ",
         "confidence intervals; the vertical dashed line marks the null. ", cap_model))

captions[[steps_avg_name]] <- c(
  "Figure S. Average monthly relative risk of tuberculosis notification for successive increases in monthly wildfire-related PM2.5.",
  "",
  paste0("Each row shows the average monthly relative risk of TB notification over lags ", lag_window,
         " months (the cumulative log relative risk divided by ", N_LAGS, ") for a ",
         paste(STEP_SIZES, collapse = "/"), " µg/m3 increase in PM2.5 referenced to the lower bound of ",
         "the increase, with the lag at which the lag-specific relative risk peaks. Open points mark the ",
         "central estimates; thick and thin bars show the 80% and 95% confidence intervals; the vertical ",
         "dashed line marks the null. ", cap_model))

for (nm in names(captions)) {
  writeLines(captions[[nm]], file.path(output_dir, paste0(nm, "_caption.txt")))
  message("  caption: ", nm, "_caption.txt")
}
# Remove the older single combined caption, if present.
old_combined <- file.path(output_dir, paste0(base_name, "_", cen_tag, "_caption.txt"))
if (file.exists(old_combined)) file.remove(old_combined)

cat("\n==============================================================\n")
cat("DONE. Re-centred PM2.5 exposure-response figures\n")
cat("Centring:", CEN_VALUE, "µg/m3 | grid 0 -", PRED_MAX, "µg/m3\n")
cat("Output:", output_dir, "\n")
cat("Figures: cumulative +", paste(paste0("lag", SLICE_LAGS), collapse = ", "),
    "+ contour + step contrasts (", paste(CONTRAST_BREAKS, collapse = "->"), ")\n")
cat("==============================================================\n")
