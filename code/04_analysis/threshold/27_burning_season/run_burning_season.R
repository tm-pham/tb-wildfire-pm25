# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Burning-season split-exposure / effect-modification DLM
# ------------------------------------------------------------------------------
# Description:
# Reviewer 4 (comment 5): burning recurs in specific months each year -- do the
# effects differ, or are they more pronounced, when restricted to the burning
# season? With a 24-month distributed lag every outcome month integrates the
# preceding burning seasons, so "restricting" can mean two different things.
# SEASON_SPLIT (env var) selects which:
#
#   "exposure" (default) -- split the EXPOSURE by the calendar month in which
#       the exceedance days were recorded (month t-l):
#         X[t, l] = X[t, l] * 1[t-l in burning season]  -> "Burning-season exposure"
#                 + X[t, l] * 1[t-l off season]         -> "Off-season exposure"
#       The burning-season block is the "exposure from burning-season months
#       only" curve, adjusted for the off-season days.
#   "outcome" -- effect modification by the calendar month of the OUTCOME:
#       the full lag block interacted with 1[t in burning season] vs off season
#       (state×month FE already absorb the seasonal TB baseline).
#
# Each part gets its own penalized P-spline lag block (same basis + penalty as
# the headline, k=8); the headline is the nested case of equal blocks.
#
# Burning season: per state, the SEASON_LENGTH (default 4) consecutive calendar
# months (wrapping Dec->Jan) holding the largest share of the state's
# 2003-2023 exceedance days at THRESHOLD (GFED municipal monthly data). States
# with fewer than MIN_STATE_DAYS exceedance days use the national window. With
# the defaults this is Jul-Oct nationally and in most states, Jan-Apr in
# Roraima (northern-hemisphere dry season). Nationally ~97% of exceedance days
# fall in Jul-Oct, so the off-season exposure block is thinly identified --
# report its curve with that caveat; the point of the "exposure" split is the
# burning-season curve vs the headline.
#
# Outputs: {PANEL_RESULTS}/spline_dlm_threshold_penalized_burning_season/{ts}_.../
#          README.txt, models/, results/ (incl. burning_season_windows.csv), plots/, log/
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

SEASON_SPLIT   <- Sys.getenv("SEASON_SPLIT", "exposure")
stopifnot(SEASON_SPLIT %in% c("exposure", "outcome"))
SEASON_LENGTH  <- as.integer(Sys.getenv("SEASON_LENGTH", "4"))   # months
MIN_STATE_DAYS <- 100        # states below this use the national window
CLIM_YEARS     <- 2003:2023

BLOCKS <- if (SEASON_SPLIT == "exposure") {
  c("Burning-season exposure" = "dl_inseason", "Off-season exposure" = "dl_offseason")
} else {
  c("Burning-season outcome months" = "dl_inseason", "Off-season outcome months" = "dl_offseason")
}
BLOCK_COLOURS <- setNames(c(COLOR_PRIMARY, COLOR_NEUTRAL), names(BLOCKS))

SUBSET_STATES <- Sys.getenv("FIRE_SUBSET_STATES", "")

RUN_SUFFIX <- sprintf("%s_split_%dmo_exceed%d_k%d_lag%d_%d", SEASON_SPLIT, SEASON_LENGTH,
                      THRESHOLD, LAG_K, MIN_LAG, MAX_LAG)
RUN_DESCRIPTION <- sprintf(
  "Burning-season %s split, penalized DLM (%d-month state windows): %s > %d, k=%d, lags %d-%d, FE=%s",
  SEASON_SPLIT, SEASON_LENGTH, POLLUTANT_TYPE, THRESHOLD, LAG_K, MIN_LAG, MAX_LAG, FE_LABEL
)

cat("==============================================================\n")
cat(sprintf("BURNING SEASON (%s split): %s > %d EXCEEDANCE -> TB\n", SEASON_SPLIT, POLLUTANT_TYPE, THRESHOLD))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized_burning_season")
if (nzchar(SUBSET_STATES)) output_base <- file.path(output_base, "_smoke_tests")
run_dirs <- create_run_output_dir(
  base_dir       = output_base,
  run_label      = "burning_season",
  suffix         = RUN_SUFFIX,
  pandemic_phase = INCLUDE_PANDEMIC_PHASE,
  description    = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(run_dirs$log_dir, paste0("burning_season_run_", run_timestamp, ".txt"))
log_lines <- character()


# ==============================================================================
# 2. BURNING-SEASON WINDOWS (state climatology of exceedance days)
# ==============================================================================

log_msg(sprintf("Defining %d-month burning-season windows from %d-%d exceedance days > %d...",
                SEASON_LENGTH, min(CLIM_YEARS), max(CLIM_YEARS), THRESHOLD))
days_col <- sprintf("days_above_%d", THRESHOLD)
clim <- readRDS(file.path(DATA_PROCESSED, "GFED_pm25", "pm25_gfed_municip_monthly.rds")) %>%
  filter(year %in% CLIM_YEARS) %>%
  group_by(abbrev_state, month) %>%
  summarise(days = sum(.data[[days_col]], na.rm = TRUE), .groups = "drop")

window_months <- function(start) ((start - 1 + seq_len(SEASON_LENGTH) - 1) %% 12) + 1
best_window <- function(days_by_month) {
  # states with no exceedance days (AP, PB, RN) -> national window below
  if (sum(days_by_month) == 0) return(list(start = NA_integer_, share = NA_real_))
  shares <- vapply(1:12, function(s) sum(days_by_month[window_months(s)]), numeric(1)) /
    sum(days_by_month)
  s <- which.max(shares)
  list(start = s, share = shares[s])
}

national <- clim %>% group_by(month) %>% summarise(days = sum(days)) %>% arrange(month)
nat_win <- best_window(national$days)

season_tbl <- clim %>%
  group_by(abbrev_state) %>%
  arrange(month, .by_group = TRUE) %>%
  summarise(total_days = sum(days),
            own_start  = best_window(days)$start,
            own_share  = best_window(days)$share,
            nat_share  = sum(days[month %in% window_months(nat_win$start)]) / sum(days),
            .groups = "drop") %>%
  mutate(use_own      = total_days >= MIN_STATE_DAYS,
         season_start = ifelse(use_own, own_start, nat_win$start),
         season_share = ifelse(use_own, own_share, nat_share),
         season_months = vapply(season_start, function(s)
           paste(month.abb[window_months(s)], collapse = "-"), character(1)))

log_msg(sprintf("  National window: %s (%.1f%% of exceedance days)",
                paste(month.abb[window_months(nat_win$start)], collapse = "-"), 100 * nat_win$share))
for (i in seq_len(nrow(season_tbl))) {
  with(season_tbl[i, ], log_msg(sprintf("  %-2s %-15s %6.0f days, %5.1f%% in window%s",
       abbrev_state, season_months, total_days, 100 * season_share,
       if (use_own) "" else " (national window)")))
}

# Lookup: in_season[state, month] as a 0/1 matrix.
in_season_mat <- t(vapply(season_tbl$season_start, function(s)
  as.numeric(1:12 %in% window_months(s)), numeric(12)))
rownames(in_season_mat) <- season_tbl$abbrev_state


# ==============================================================================
# 3. LOAD AND CLEAN (headline settings)
# ==============================================================================

log_msg("\nLoading analysis data...")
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
# 4. SEASON INDICATOR AND EXPOSURE SPLIT
# ==============================================================================

row_state <- match(as.character(analysis_df$abbrev_state), rownames(in_season_mat))
stopifnot(!anyNA(row_state))
row_month <- as.integer(format(as.Date(analysis_df$date_month), "%m"))

season_ind <- if (SEASON_SPLIT == "exposure") {
  # calendar month of t-l for each lag
  vapply(seq_len(MAX_LAG), function(l) {
    in_season_mat[cbind(row_state, ((row_month - 1 - l) %% 12) + 1)]
  }, numeric(nrow(analysis_df)))
} else {
  # calendar month of the outcome, same for every lag
  matrix(in_season_mat[cbind(row_state, row_month)], nrow(analysis_df), MAX_LAG)
}

share <- split_exposure_share(analysis_df, EXCEED_LAG_VARS, season_ind)
log_msg(sprintf("Exceedance days (lags 1-24) in the burning-season block: %.1f%%", 100 * share$overall))

sp <- split_lag_columns(analysis_df, EXCEED_LAG_VARS, season_ind, c("exc_inseason", "exc_offseason"))
analysis_df <- sp$data[, setdiff(names(sp$data), EXCEED_LAG_VARS)]
rm(sp, season_ind); invisible(gc())

write.csv(season_tbl, file.path(run_dirs$results_dir, "burning_season_windows.csv"), row.names = FALSE)

write_run_readme(
  run_dir     = run_dirs$run_dir,
  script_name = "run_burning_season.R",
  description = RUN_DESCRIPTION,
  params = list(
    "PM25_SOURCE" = PM25_SOURCE, "THRESHOLD" = THRESHOLD,
    "MIN_LAG" = MIN_LAG, "MAX_LAG" = MAX_LAG, "LAG_K" = LAG_K,
    "SCALE_PER" = SCALE_PER, "SEASON_SPLIT" = SEASON_SPLIT,
    "SEASON_LENGTH" = SEASON_LENGTH, "MIN_STATE_DAYS" = MIN_STATE_DAYS,
    "TEMP_LAG_DF" = TEMP_LAG_DF, "PRECIP_LAG_DF" = PRECIP_LAG_DF,
    "CONLEY_CUTOFF" = CONLEY_CUTOFF,
    "ADDITIONAL_COVARS" = ADDITIONAL_COVARS, "FE" = FE_LABEL,
    "OUTCOME_VAR" = OUTCOME_VAR,
    "START_DATE" = as.character(ACTUAL_START_DATE),
    "END_DATE"   = as.character(ACTUAL_END_DATE)
  ),
  sections = list(
    "Model structure" = c(
      if (SEASON_SPLIT == "exposure")
        "Exposure split by calendar month of the exceedance days (month t-l):"
      else
        "Effect modification by calendar month of the outcome (month t):",
      "  dl_inseason / dl_offseason: penalized P-spline lag blocks (headline basis + penalty, k=8)",
      "  + temperature (ns df=3) + precipitation (ns df=3) + GeneXpert + pandemic phase",
      "Fixed effects: muni + state×year + state×month",
      "Joint Conley spatial-HAC (300 km) over both blocks; contrast test uses the joint vcov.",
      "Compare each block to the headline lag_response_stageB.rds."
    ),
    "Burning-season windows" = c(
      sprintf("National: %s (%.1f%% of exceedance days)",
              paste(month.abb[window_months(nat_win$start)], collapse = "-"), 100 * nat_win$share),
      sprintf("%-2s %-15s %.1f%%%s", season_tbl$abbrev_state, season_tbl$season_months,
              100 * season_tbl$season_share, ifelse(season_tbl$use_own, "", " (national window)")),
      sprintf("Exceedance days in the burning-season block (analytic panel, lags 1-24): %.1f%%",
              100 * share$overall)
    )
  )
)
append_run_readme_section(run_dirs$run_dir, "Data extent (observed)",
                          summarize_data_extent(analysis_df))


# ==============================================================================
# 5. CROSS-BASIS BLOCKS
# ==============================================================================

log_msg("\nBuilding penalized lag blocks (in-season / off-season) + temp/precip ns...")
pl_a <- create_penalized_lag_block(
  data = analysis_df, lag_varnames = sprintf("exc_inseason_lag%dmo", 1:MAX_LAG),
  k = LAG_K, lag_range = LAG_RANGE, prefix = BLOCKS[[1]], verbose = TRUE)
pl_b <- create_penalized_lag_block(
  data = pl_a$data, lag_varnames = sprintf("exc_offseason_lag%dmo", 1:MAX_LAG),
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
split_cols <- grep("^exc_(inseason|offseason)_lag", names(model_data), value = TRUE)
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
  "Analytic sample: %s of %s rows (dropped %s / %.2f%%, lag warm-up + NA population)",
  format(nrow(model_data), big.mark = ","), format(n_full, big.mark = ","),
  format(n_full - nrow(model_data), big.mark = ","),
  100 * (n_full - nrow(model_data)) / n_full))
N_TB_CASES <- sum(model_data[[OUTCOME_VAR]], na.rm = TRUE)
log_msg(sprintf("Municipalities: %d | TB cases covered: %s",
                dplyr::n_distinct(model_data$code_municip),
                format(N_TB_CASES, big.mark = ",")))


# ==============================================================================
# 6. FIT
# ==============================================================================

log_msg("\nFitting burning-season split model...")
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
# 7. LAG-RESPONSES, EFFECTS, CONTRAST
# ==============================================================================

res <- summarise_split_blocks(model, model_data, BLOCKS, pl_a$lag_basis,
                              pl_a$lag_positions, SCALE_PER, CONLEY_CUTOFF)

attr(model, "train_start_date") <- ACTUAL_START_DATE
attr(model, "train_end_date")   <- ACTUAL_END_DATE
saveRDS(slim_bam_model(model), file.path(run_dirs$models_dir, sprintf("model_burning_season_%s.rds", SEASON_SPLIT)))
saveRDS(res$curves[[1]], file.path(run_dirs$results_dir, "lag_response_pm25_inseason.rds"))
saveRDS(res$curves[[2]], file.path(run_dirs$results_dir, "lag_response_pm25_offseason.rds"))
saveRDS(res$vcov, file.path(run_dirs$results_dir, "conley_vcov_joint.rds"))

effect_tbl <- cbind(res$effects,
                    exposure_share = c(share$overall, 1 - share$overall),
                    n_obs = nrow(model_data),
                    n_municip = dplyr::n_distinct(model_data$code_municip),
                    n_cases = N_TB_CASES,
                    season_split = SEASON_SPLIT)
write.csv(effect_tbl, file.path(run_dirs$results_dir, "pm25_effect_burning_season.csv"), row.names = FALSE)
saveRDS(effect_tbl, file.path(run_dirs$results_dir, "pm25_effect_burning_season.rds"))
write.csv(res$contrast, file.path(run_dirs$results_dir, "contrast_inseason_vs_offseason.csv"), row.names = FALSE)

effect_lines <- c(
  sprintf("%-30s avg monthly (per %d days >%d): %+.2f%% [%+.2f, %+.2f], peak lag %d, EDF %.1f",
          effect_tbl$block, SCALE_PER, THRESHOLD, effect_tbl$avg_monthly_pct,
          effect_tbl$avg_monthly_lo, effect_tbl$avg_monthly_hi, effect_tbl$peak_lag, effect_tbl$edf),
  sprintf("Contrast (%s): avg monthly RR ratio %.4f [%.4f, %.4f], p = %.3g",
          res$contrast$contrast, res$contrast$avg_monthly_rr_ratio,
          res$contrast$avg_monthly_rr_ratio_lo, res$contrast$avg_monthly_rr_ratio_hi, res$contrast$p)
)
log_msg("\n============================================================")
log_msg(sprintf("Burning-season %s split, Conley 95%% CI", SEASON_SPLIT))
log_msg("============================================================")
for (ln in effect_lines) log_msg(ln)

append_run_readme_section(run_dirs$run_dir, "Split PM2.5 effects", c(
  sprintf("Analytic sample: %s obs, %d municipalities, %s TB cases",
          format(nrow(model_data), big.mark = ","),
          dplyr::n_distinct(model_data$code_municip),
          format(N_TB_CASES, big.mark = ",")),
  effect_lines))


# ==============================================================================
# 8. PLOT + FINAL LOG
# ==============================================================================

p <- plot_split_lag_responses(
  res$curves, BLOCK_COLOURS,
  ylab = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER))
ggsave(file.path(run_dirs$plots_dir, sprintf("lag_response_pm25_burning_season_%s.pdf", SEASON_SPLIT)),
       p, width = 8, height = 5)

writeLines(log_lines, log_path)
log_msg(sprintf("\n✓ All outputs saved to: %s", run_dirs$run_dir))
cat("\n==============================================================\n")
cat("✓ BURNING SEASON SPLIT COMPLETE\n")
cat("==============================================================\n\n")
disarm_run_cleanup(.cleanup_state)
