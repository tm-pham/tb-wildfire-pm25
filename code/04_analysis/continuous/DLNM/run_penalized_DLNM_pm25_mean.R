# ==============================================================================
# Project: TB air pollution
# Title: Penalized DLNM with the monthly MEAN of wildfire-related PM2.5
# Description:
#   Monthly-mean companion to the q90 DLNM, reported in Supplementary Section
#   S2.8 (Supplementary Fig. 18B) since 2026-12-12: the monthly mean averages
#   the few high-exposure days with the rest of the month.
#   Runs the official run_penalized_DLNM_pm25.R unchanged except for the PM2.5
#   metric: avg_pm25 (monthly mean) instead of q90_pm25 (monthly 90th
#   percentile). The official script is read as text, its PM25_METRIC line is
#   swapped, and the result is evaluated, so every other setting (sample,
#   crossbasis, FE, covariates, Conley 300 km) stays identical to the q90 fit.
#   Output: PANEL_RESULTS/spline_dlnm_pm25/<ts>_..._pm25_avg_..._phaseFE/
#
#   First run: 20261211_215055_GFED_fire_penalized_dlnm_pm25_avg_varps_K8_lagns_df4_no_no2_lag1_24_phaseFE
#   (launched from an equivalent temporary env-var edit of the official
#   script, since reverted; same fit).
#   Figures: 05_visualization/manuscript_figures/supplement/FigS_pm25_exposure_response_recentered.R
#   (DLNM_RUN=<run>) + FigS_pm25_step_contrasts_avg_monthly.R
#
#   Launch with cwd inside code/ (here::here roots at code/):
#     cd code && nohup caffeinate -i Rscript -e "source('04_analysis/continuous/DLNM/run_penalized_DLNM_pm25_mean.R')" > ../logs/dlnm_mean.log 2>&1 &
#   ~50 GB peak; about 8-10 h on the Mac, ~47 h on lonepeak.
#
# Author: Thi Mui Pham
# ==============================================================================

official <- here::here("04_analysis", "continuous", "DLNM", "run_penalized_DLNM_pm25.R")
src <- readLines(official, warn = FALSE)

metric_line <- grep('^PM25_METRIC\\s*<-\\s*"q90_pm25"', src)
if (length(metric_line) != 1L) {
  stop("Expected exactly one 'PM25_METRIC <- \"q90_pm25\"' line in ", official,
       " but found ", length(metric_line), "; update this wrapper.")
}
src[metric_line] <- 'PM25_METRIC  <- "avg_pm25"   # set by run_penalized_DLNM_pm25_mean.R'

eval(parse(text = src, keep.source = FALSE), envir = globalenv())
