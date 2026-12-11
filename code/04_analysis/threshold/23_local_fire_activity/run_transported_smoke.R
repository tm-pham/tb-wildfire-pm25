# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Transported-smoke (smoke without local fire) split-exposure DLM
# ------------------------------------------------------------------------------
# Description:
# Reviewer 3 (comments 1 and 4) / Editor: is the TB association driven by smoke
# or by the non-smoke consequences of LOCAL fire (lost livelihoods, crops, food
# supply)? Those pathways need a fire in or near the municipality; smoke
# transported from elsewhere does not destroy local crops. This script SPLITS
# the headline exposure by whether the municipality itself burned in the
# exposure month:
#
#   X[t, l] = exceedance days in month t-l
#           = X[t, l] * 1[no local burned area in t-l]   -> "smoke, no local fire"
#           + X[t, l] * 1[local burned area > 0 in t-l]  -> "smoke with local fire"
#
# and fits ONE model with a separate penalized P-spline lag block for each
# part (same basis, same penalty). Everything else is the headline Stage B
# model. The headline is nested (both blocks equal), so each lag-response is
# directly comparable to it. An effect of smoke-without-local-fire similar to
# the headline argues against the livelihood/food-system explanation.
#
#   Model: total_cases ~ dl_nofire + dl_fire   (penalized P-splines, k=8)
#                        + temp (ns df=3) + precip (ns df=3)
#                        + prop_geneXpert + pandemic phase
#                        + muni + state×year + state×month FE
#                        + offset(log(population)),  Poisson log-link
#
# "Local fire" = any Global Fire Atlas burned area in the month (burned_km2 > 0).
# LOCAL_FIRE_SCALE (env var, default "muni"):
#   "muni"  = burned area in the municipality itself (primary)
#   "micro" = burned area anywhere in the municipality's IBGE microregion
#             (stricter: neighbouring fires also count as local, addressing
#              livelihood spill-over from fires just across the border)
#
# Caveats for the write-up: the exposure product (Hu et al. 2025, GEOS-Chem)
# does not separate smoke by origin, so "no local fire" means smoke from
# outside the municipality (or microregion), not strictly transboundary; GFA
# misses small fires, so some "no fire" months contain small burns (biases the
# two blocks toward each other).
#
# Prereqs:
#   data/processed/fire_activity/gfa_fire_municip_monthly.rds
#     <- 02_data_processing/climate_land_use/04_extract_muni_gfa_fire_activity.R
#   data/processed/georeference/geobr_cache/muni_microregion_lookup.rds ("micro")
#
# Outputs: {PANEL_RESULTS}/spline_dlm_threshold_penalized_transported_smoke/{ts}_.../
#          README.txt, models/, results/, plots/, log/
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================

Sys.setenv(PM25_SOURCE = "GFED_fire")
PM25_SOURCE <- Sys.getenv("PM25_SOURCE")

source(here::here("00_config/init.R"))


# ==============================================================================
# USER CONFIGURATION  (held at headline-model primary settings)
# ==============================================================================

THRESHOLD      <- 25
POLLUTANT_TYPE <- "PM2.5"
TYPE_CLEAN     <- "pm25"
MAX_LAG        <- 24
MIN_LAG        <- 1
LAG_K          <- 8
LAG_RANGE      <- c(MIN_LAG, MAX_LAG)
SCALE_PER      <- 14
TEMP_LAG_DF    <- 3
PRECIP_LAG_DF  <- 3
CONLEY_CUTOFF  <- 300
NTHREADS       <- 1
INCLUDE_PANDEMIC_PHASE <- TRUE
ADDITIONAL_COVARS <- c(
  "prop_geneXpert",
  if (INCLUDE_PANDEMIC_PHASE) "state_pandemic_phase"
)
FE_TERMS   <- c("code_municip", "state_year", "state_month")
FE_LABEL   <- "muni+state×year+state×month"
family_obj <- poisson(link = "log")

LOCAL_FIRE_SCALE <- Sys.getenv("LOCAL_FIRE_SCALE", "muni")
stopifnot(LOCAL_FIRE_SCALE %in% c("muni", "micro"))
SCALE_LABEL <- c(muni = "municipality", micro = "microregion")[[LOCAL_FIRE_SCALE]]
BLOCKS <- c("Smoke, no local fire" = "dl_nofire", "Smoke with local fire" = "dl_withfire")
BLOCK_COLOURS <- setNames(c(COLOR_HIGHLIGHT, COLOR_PRIMARY), names(BLOCKS))

# Smoke-test knob: comma-separated state abbreviations (e.g. "MT,PA,RO").
SUBSET_STATES <- Sys.getenv("FIRE_SUBSET_STATES", "")

RUN_SUFFIX <- sprintf("split_%s_exceed%d_k%d_lag%d_%d", LOCAL_FIRE_SCALE, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG)
RUN_DESCRIPTION <- sprintf(
  "Transported-smoke split-exposure penalized DLM (local fire = %s burned area): %s > %d, k=%d, lags %d-%d, FE=%s",
  SCALE_LABEL, POLLUTANT_TYPE, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG, FE_LABEL
)

cat("==============================================================\n")
cat(sprintf("TRANSPORTED SMOKE (local fire = %s): %s > %d EXCEEDANCE -> TB\n",
            SCALE_LABEL, POLLUTANT_TYPE, THRESHOLD))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_transported_smoke")
if (nzchar(SUBSET_STATES)) output_base <- file.path(output_base, "_smoke_tests")
run_dirs <- create_run_output_dir(
  base_dir       = output_base,
  run_label      = "transported_smoke",
  suffix         = RUN_SUFFIX,
  pandemic_phase = INCLUDE_PANDEMIC_PHASE,
  description    = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(run_dirs$log_dir, paste0("transported_smoke_run_", run_timestamp, ".txt"))
log_lines <- character()


# ==============================================================================
# 2. LOAD AND CLEAN (headline settings)
# ==============================================================================

log_msg("Loading analysis data...")
analysis_data <- readRDS(file.path(DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA)) %>%
  filter(date_month >= START_DATE & date_month <= END_DATE)

if (nzchar(SUBSET_STATES)) {
  keep_states <- trimws(strsplit(SUBSET_STATES, ",")[[1]])
  analysis_data <- analysis_data %>% filter(abbrev_state %in% keep_states)
  log_msg(sprintf("SUBSET_STATES smoke-test: %s -> %s rows (NOT a production run)",
                  paste(keep_states, collapse = ","),
                  format(nrow(analysis_data), big.mark = ",")))
}

log_msg("Applying clean_panel_data() — full sample restrictions (headline settings).")
cleaned_result <- clean_panel_data(
  data = analysis_data,
  min_population = 1000,
  max_zero_frac = 1.0,
  min_pm25_coverage = 0.5,
  max_lag = 24,
  require_full_panel = TRUE,
  analysis_start_year = 2003
)
analysis_df <- cleaned_result$data
rm(analysis_data, cleaned_result); invisible(gc())

ACTUAL_START_DATE <- as.Date(min(analysis_df$date_month))
ACTUAL_END_DATE   <- as.Date(max(analysis_df$date_month))

analysis_df <- prepare_bam_factors(analysis_df)
if (INCLUDE_PANDEMIC_PHASE) analysis_df <- add_pandemic_phase(analysis_df)

EXCEED_LAG_VARS <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo")
TEMP_LAG_VARS   <- paste0("avg_temp_mean_lag",   1:MAX_LAG, "mo")
PRECIP_LAG_VARS <- paste0("avg_precip_mean_lag", 1:MAX_LAG, "mo")
stopifnot(all(EXCEED_LAG_VARS %in% names(analysis_df)),
          all(TEMP_LAG_VARS   %in% names(analysis_df)),
          all(PRECIP_LAG_VARS %in% names(analysis_df)))

analysis_df <- analysis_df %>%
  select(all_of(c(OUTCOME_VAR, "population", "lat", "lon", "date_month",
                  "abbrev_state", FE_TERMS, ADDITIONAL_COVARS,
                  EXCEED_LAG_VARS, TEMP_LAG_VARS, PRECIP_LAG_VARS))) %>%
  as.data.frame()
invisible(gc())


# ==============================================================================
# 3. LOCAL-FIRE INDICATOR AT EACH LAG
# ==============================================================================
# fire_any[unit, month] = any GFA burned area in the unit (municipality or
# microregion) that month. For row (i, t) and lag l the indicator is taken at
# month t-l, i.e. at the month the lagged exceedance days were recorded.

log_msg(sprintf("\nBuilding local-fire indicator (unit = %s)...", SCALE_LABEL))
month_index <- function(d) as.integer(format(d, "%Y")) * 12L + as.integer(format(d, "%m")) - 1L

gfa <- readRDS(file.path(DATA_PROCESSED, "fire_activity", "gfa_fire_municip_monthly.rds")) %>%
  as.data.frame()
log_msg(sprintf("  GFA: %s muni-months, %s to %s; %.1f%% with burned area",
                format(nrow(gfa), big.mark = ","), min(gfa$date_month), max(gfa$date_month),
                100 * mean(gfa$burned_km2 > 0, na.rm = TRUE)))
gfa <- gfa %>%
  transmute(code_municip = as.numeric(code_municip),
            m_idx = month_index(date_month),
            burned = !is.na(burned_km2) & burned_km2 > 0)

row_unit <- as.numeric(as.character(analysis_df$code_municip))
if (LOCAL_FIRE_SCALE == "micro") {
  micro_lookup <- cached_muni_microregion_lookup()
  gfa <- gfa %>%
    inner_join(micro_lookup %>% select(code_municip, code_micro), by = "code_municip") %>%
    group_by(code_micro, m_idx) %>%
    summarise(burned = any(burned), .groups = "drop") %>%
    rename(unit = code_micro)
  row_unit <- micro_lookup$code_micro[match(row_unit, micro_lookup$code_municip)]
  log_msg(sprintf("  Microregion scale: %d microregions; %d panel rows without a microregion",
                  dplyr::n_distinct(gfa$unit), sum(is.na(row_unit))))
} else {
  gfa <- gfa %>% rename(unit = code_municip)
}

# Keyed lookup: unit * 1e5 + month index (month index < 1e5).
fire_key <- gfa$unit * 1e5 + gfa$m_idx
row_m <- month_index(as.Date(analysis_df$date_month))
fire_ind <- vapply(seq_len(MAX_LAG), function(l) {
  as.numeric(gfa$burned[match(row_unit * 1e5 + (row_m - l), fire_key)])
}, numeric(nrow(analysis_df)))
# Split part A = no local fire -> indicator 1 when NOT burned.
nofire_ind <- 1 - fire_ind

share <- split_exposure_share(analysis_df, EXCEED_LAG_VARS, nofire_ind)
log_msg(sprintf("  Exceedance days in months WITHOUT local fire: %.1f%% (lag 1: %.1f%%, lag 24: %.1f%%)",
                100 * share$overall, 100 * share$by_lag[1], 100 * share$by_lag[MAX_LAG]))
log_msg(sprintf("  Rows with unclassifiable lag months (no GFA record): %s",
                format(sum(!stats::complete.cases(fire_ind)), big.mark = ",")))

sp <- split_lag_columns(analysis_df, EXCEED_LAG_VARS, nofire_ind, c("exc_nofire", "exc_withfire"))
analysis_df <- sp$data[, setdiff(names(sp$data), EXCEED_LAG_VARS)]
rm(sp, fire_ind, gfa); invisible(gc())

write_run_readme(
  run_dir     = run_dirs$run_dir,
  script_name = "run_transported_smoke.R",
  description = RUN_DESCRIPTION,
  params = list(
    "PM25_SOURCE" = PM25_SOURCE, "THRESHOLD" = THRESHOLD,
    "MIN_LAG" = MIN_LAG, "MAX_LAG" = MAX_LAG, "LAG_K" = LAG_K,
    "SCALE_PER" = SCALE_PER, "LOCAL_FIRE_SCALE" = LOCAL_FIRE_SCALE,
    "TEMP_LAG_DF" = TEMP_LAG_DF, "PRECIP_LAG_DF" = PRECIP_LAG_DF,
    "CONLEY_CUTOFF" = CONLEY_CUTOFF,
    "ADDITIONAL_COVARS" = ADDITIONAL_COVARS, "FE" = FE_LABEL,
    "OUTCOME_VAR" = OUTCOME_VAR,
    "START_DATE" = as.character(ACTUAL_START_DATE),
    "END_DATE"   = as.character(ACTUAL_END_DATE)
  ),
  sections = list(
    "Model structure" = c(
      "Single fit, exposure split by local fire in the exposure month (GFA burned area > 0):",
      sprintf("  dl_nofire   = exceedance days in months with NO burned area in the %s", SCALE_LABEL),
      sprintf("  dl_withfire = exceedance days in months WITH burned area in the %s", SCALE_LABEL),
      "  each a penalized P-spline lag block (same basis + penalty as headline, k=8)",
      "  + temperature (ns df=3) + precipitation (ns df=3) + GeneXpert + pandemic phase",
      "Fixed effects: muni + state×year + state×month",
      "Joint Conley spatial-HAC (300 km) over both blocks; contrast test uses the joint vcov.",
      "Compare each block to the headline lag_response_stageB.rds."
    ),
    "Exposure split" = c(
      sprintf("Share of exceedance days in months without local fire: %.1f%%", 100 * share$overall),
      sprintf("  by lag 1 / 12 / 24: %.1f%% / %.1f%% / %.1f%%",
              100 * share$by_lag[1], 100 * share$by_lag[12], 100 * share$by_lag[24])
    )
  )
)
append_run_readme_section(run_dirs$run_dir, "Data extent (observed)",
                          summarize_data_extent(analysis_df))


# ==============================================================================
# 4. CROSS-BASIS BLOCKS
# ==============================================================================

log_msg("\nBuilding penalized lag blocks (no-fire / with-fire) + temp/precip ns...")
pl_a <- create_penalized_lag_block(
  data = analysis_df, lag_varnames = sprintf("exc_nofire_lag%dmo", 1:MAX_LAG),
  k = LAG_K, lag_range = LAG_RANGE, prefix = BLOCKS[[1]], verbose = TRUE)
pl_b <- create_penalized_lag_block(
  data = pl_a$data, lag_varnames = sprintf("exc_withfire_lag%dmo", 1:MAX_LAG),
  k = LAG_K, lag_range = LAG_RANGE, prefix = BLOCKS[[2]], verbose = FALSE)
pl_a$data <- NULL
cb_temp <- create_spline_crossbasis(
  data = pl_b$data, lag_varnames = TEMP_LAG_VARS,
  lag_df = TEMP_LAG_DF, lag_range = LAG_RANGE, prefix = "temp_cb", verbose = FALSE)
pl_b$data <- NULL
cb_precip <- create_spline_crossbasis(
  data = cb_temp$data, lag_varnames = PRECIP_LAG_VARS,
  lag_df = PRECIP_LAG_DF, lag_range = LAG_RANGE, prefix = "precip_cb", verbose = FALSE)
cb_temp$data <- NULL
model_data <- cb_precip$data
cb_precip$data <- NULL
split_cols <- grep("^exc_(nofire|withfire)_lag", names(model_data), value = TRUE)
model_data <- model_data[, setdiff(names(model_data), c(split_cols, TEMP_LAG_VARS, PRECIP_LAG_VARS))]
rm(analysis_df); invisible(gc())

needed <- c(OUTCOME_VAR, "population", "lat", "lon",
            cb_temp$cb_names, cb_precip$cb_names, ADDITIONAL_COVARS)
ok <- stats::complete.cases(model_data[, needed]) &
      stats::complete.cases(model_data[[BLOCKS[[1]]]]) &
      stats::complete.cases(model_data[[BLOCKS[[2]]]]) &
      !is.na(model_data$population) & model_data$population > 0
n_full <- nrow(model_data)
model_data <- model_data[ok, ]
rownames(model_data) <- NULL   # vcov_conley_bam maps model rows back by rowname
log_msg(sprintf(
  "Analytic sample: %s of %s rows (dropped %s / %.2f%%, lag warm-up + NA population + no GFA record)",
  format(nrow(model_data), big.mark = ","), format(n_full, big.mark = ","),
  format(n_full - nrow(model_data), big.mark = ","),
  100 * (n_full - nrow(model_data)) / n_full))
N_TB_CASES <- sum(model_data[[OUTCOME_VAR]], na.rm = TRUE)
log_msg(sprintf("Municipalities: %d | TB cases covered: %s",
                dplyr::n_distinct(model_data$code_municip),
                format(N_TB_CASES, big.mark = ",")))


# ==============================================================================
# 5. FIT
# ==============================================================================

log_msg("\nFitting split-exposure model...")
rhs <- c(paste0("0 + ", paste(BLOCKS, collapse = " + ")),
         cb_temp$cb_names, cb_precip$cb_names, ADDITIONAL_COVARS, FE_TERMS)
fml <- as.formula(sprintf("%s ~ %s + offset(log(population))",
                          OUTCOME_VAR, paste(rhs, collapse = " + ")))
paraPen <- setNames(list(list(as.matrix(pl_a$penalty_S)), list(as.matrix(pl_b$penalty_S))),
                    unname(BLOCKS))

t0 <- Sys.time()
model <- bam(fml, data = model_data, family = family_obj,
             method = "fREML", nthreads = NTHREADS,
             drop.unused.levels = TRUE, paraPen = paraPen)
log_msg(sprintf("  fit done in %.1f min",
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))


# ==============================================================================
# 6. LAG-RESPONSES, EFFECTS, CONTRAST
# ==============================================================================

res <- summarise_split_blocks(model, model_data, BLOCKS, pl_a$lag_basis,
                              pl_a$lag_positions, SCALE_PER, CONLEY_CUTOFF)

attr(model, "train_start_date") <- ACTUAL_START_DATE
attr(model, "train_end_date")   <- ACTUAL_END_DATE
saveRDS(slim_bam_model(model), file.path(run_dirs$models_dir, sprintf("model_transported_%s.rds", LOCAL_FIRE_SCALE)))
saveRDS(res$curves[[1]], file.path(run_dirs$results_dir, "lag_response_pm25_nofire.rds"))
saveRDS(res$curves[[2]], file.path(run_dirs$results_dir, "lag_response_pm25_withfire.rds"))
saveRDS(res$vcov, file.path(run_dirs$results_dir, "conley_vcov_joint.rds"))

effect_tbl <- cbind(res$effects,
                    exposure_share = c(share$overall, 1 - share$overall),
                    n_obs = nrow(model_data),
                    n_municip = dplyr::n_distinct(model_data$code_municip),
                    n_cases = N_TB_CASES,
                    local_fire_scale = LOCAL_FIRE_SCALE)
write.csv(effect_tbl, file.path(run_dirs$results_dir, "pm25_effect_transported_smoke.csv"), row.names = FALSE)
saveRDS(effect_tbl, file.path(run_dirs$results_dir, "pm25_effect_transported_smoke.rds"))
write.csv(res$contrast, file.path(run_dirs$results_dir, "contrast_nofire_vs_withfire.csv"), row.names = FALSE)

effect_lines <- c(
  sprintf("%-22s avg monthly (per %d days >%d): %+.2f%% [%+.2f, %+.2f], peak lag %d, EDF %.1f",
          effect_tbl$block, SCALE_PER, THRESHOLD, effect_tbl$avg_monthly_pct,
          effect_tbl$avg_monthly_lo, effect_tbl$avg_monthly_hi, effect_tbl$peak_lag, effect_tbl$edf),
  sprintf("Contrast (%s): avg monthly RR ratio %.4f [%.4f, %.4f], p = %.3g",
          res$contrast$contrast, res$contrast$avg_monthly_rr_ratio,
          res$contrast$avg_monthly_rr_ratio_lo, res$contrast$avg_monthly_rr_ratio_hi, res$contrast$p)
)
log_msg("\n============================================================")
log_msg(sprintf("Transported-smoke split (local fire = %s), Conley 95%% CI", SCALE_LABEL))
log_msg("============================================================")
for (ln in effect_lines) log_msg(ln)

append_run_readme_section(run_dirs$run_dir, "Split-exposure PM2.5 effects", c(
  sprintf("Analytic sample: %s obs, %d municipalities, %s TB cases",
          format(nrow(model_data), big.mark = ","),
          dplyr::n_distinct(model_data$code_municip),
          format(N_TB_CASES, big.mark = ",")),
  effect_lines))


# ==============================================================================
# 7. PLOT + FINAL LOG
# ==============================================================================

p <- plot_split_lag_responses(
  res$curves, BLOCK_COLOURS,
  ylab = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER))
ggsave(file.path(run_dirs$plots_dir, "lag_response_pm25_transported_split.pdf"),
       p, width = 8, height = 5)

writeLines(log_lines, log_path)
log_msg(sprintf("\n✓ All outputs saved to: %s", run_dirs$run_dir))
cat("\n==============================================================\n")
cat("✓ TRANSPORTED SMOKE SPLIT COMPLETE\n")
cat("==============================================================\n\n")
disarm_run_cleanup(.cleanup_state)
