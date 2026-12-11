# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Age Effect-Modification - Spline DLM (MICROREGION FE)
# ------------------------------------------------------------------------------
# Description:
#   Microregion-level effect-modification analysis for PM2.5 x AGE GROUP.
#   Single stacked interaction model (mirrors the biome interaction in
#   02_fit_biome_microregion.R and the HIV interaction in
#   04_run_hiv_interaction_microregion.R) but stratified by age group:
#     Pediatric (0-14)    - recent transmission, rules out reactivation
#     Working-age (15-59) - mixed recent + reactivation
#     Elderly (60+)       - highest reactivation risk from latent TB
#
#   Aggregation is done INLINE here (no separate microregion prep file).
#   The age-stratified MUNI panel built by
#   02_data_processing/create_panel_data/02_prepare_age_stratified_panel_data.R
#   is loaded; contemporaneous variables are collapsed to
#   (code_micro, date_month) using the same rules as
#   06_aggregate_to_microregion.R, lag variables are rebuilt on the aggregated
#   time series, and code_micro is mirrored into code_municip so the downstream
#   helpers operate on the microregion identifier without modification.
#
#   Age-specific case counts (cases_<group>) AND age-specific population
#   columns (pop_<group>) are summed within (code_micro, date_month) just like
#   total_cases. With USE_AGE_SPECIFIC_POP = TRUE each stacked stratum uses its
#   own microregion-level age population as the offset (matches the muni-level
#   primary in 10_age_stratification/run_age_stratified_penalized.R).
#
#   Inference: ONE joint Conley spatial-HAC vcov across the three age lag
#   blocks (cutoff 300 km); per-group CIs and the omnibus heterogeneity test
#   (Wald chi2 + DerSimonian-Laird Q / tau2 / I2) both read from it.
#
# Engine note:
#   bam(method = "fREML") WITHOUT discrete = TRUE, per the project default
#   engine documented in code/CLAUDE.md (the exact, non-binned estimator).
#   The sibling 02/04 microregion scripts pass discrete = TRUE; at microregion
#   scale (~420k stacked rows) discretization buys nothing, so it is omitted.
#
# Prerequisite:
#   1. code/02_data_processing/create_panel_data/01b_fetch_age_populations.R
#   2. code/02_data_processing/create_panel_data/02_prepare_age_stratified_panel_data.R
#
# Outputs:
#   {PANEL_RESULTS}/age_stratified_microregion/
#   +-- {YYYYMMDD_HHMMSS}_age_interaction_microregion[_{suffix}]/
#       +-- README.txt, models/, results/, plots/, log/
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================

Sys.setenv(PM25_SOURCE = "GFED_fire")
PM25_SOURCE <- Sys.getenv("PM25_SOURCE")

source(here::here("00_config/init.R"))


# ==============================================================================
# USER CONFIGURATION
# ==============================================================================

# --- Lag basis mode ---
USE_PENALIZED <- TRUE
LAG_DF        <- 4

# --- Exposure definition ---
POLLUTANT_TYPE <- "PM2.5"
THRESHOLD      <- 25
TYPE_CLEAN     <- tolower(gsub("[^A-Za-z0-9]", "", POLLUTANT_TYPE))

# --- Model parameters ---
MAX_LAG    <- 24
MIN_LAG    <- 1
LAG_K      <- 8
SCALE_PER  <- 14
NTHREADS   <- 1
TEMP_LAG_DF   <- 3
PRECIP_LAG_DF <- 3
TEMP_PENALIZED   <- FALSE
PRECIP_PENALIZED <- FALSE
TEMP_LAG_K       <- 8
PRECIP_LAG_K     <- 8
SCALE_PER_TEMP   <- 5
SCALE_PER_PRECIP <- 10
CONLEY_CUTOFF      <- 300
VCOV_UNCONDITIONAL <- FALSE
LAG_RANGE     <- c(MIN_LAG, MAX_LAG)

# --- Population weighting ---
USE_POP_WEIGHTS <- FALSE

# --- Offset: age-specific microregion population (matches muni-level primary) ---
# TRUE  -> offset = log(pop_<age_group>)  (age-specific incidence rate)
# FALSE -> offset = log(population)        (total pop for all groups; legacy)
USE_AGE_SPECIFIC_POP <- TRUE

# --- Sample restrictions ---
CLEAN_MODE <- "none"

# --- Study period ---
STUDY_START <- NULL
STUDY_END   <- NULL

# --- Covariates ---
# Match the muni-level age primary (run_age_stratified_penalized.R), which
# includes the pandemic-phase factor.
INCLUDE_PANDEMIC_PHASE <- TRUE
ADDITIONAL_COVARS <- c(
  "prop_geneXpert",
  if (INCLUDE_PANDEMIC_PHASE) "state_pandemic_phase"
)

# --- Age groups ---
AGE_GROUPS <- list(
  "pediatric_0_14"    = c(0, 14),
  "working_age_15_59" = c(15, 59),
  "elderly_60_plus"   = c(60, Inf)
)
GROUP_LEVELS <- names(AGE_GROUPS)
GROUP_LABELS <- c(
  pediatric_0_14    = "Pediatric (0-14)",
  working_age_15_59 = "Working-age (15-59)",
  elderly_60_plus   = "Elderly (60+)"
)
GROUP_COLORS <- c(
  "Pediatric (0-14)"    = "#E69F00",
  "Working-age (15-59)" = "#0072B2",
  "Elderly (60+)"       = "#D55E00"
)
# Reference stratum for the omnibus Wald contrasts (the joint chi2 p-value is
# invariant to this choice; it only labels the pairwise differences reported).
REFERENCE_GROUP <- "working_age_15_59"

# --- Per-run identification ---
basis_label <- if (USE_PENALIZED) sprintf("penalized_k%d", LAG_K) else sprintf("ns_df%d", LAG_DF)
RUN_SUFFIX <- sprintf("microregion_age_interact_exceed%d_%s_lag%d_%d",
  THRESHOLD, basis_label, MIN_LAG, MAX_LAG)
RUN_DESCRIPTION <- sprintf(
  "MICROREGION FE - Age interaction: %s > %d x age group, %s, lag %d-%d",
  POLLUTANT_TYPE, THRESHOLD, basis_label, MIN_LAG, MAX_LAG
)

cat("==============================================================\n")
cat(sprintf("[MICROREGION] AGE INTERACTION: %s > %d EXCEEDANCE\n",
  POLLUTANT_TYPE, THRESHOLD))
cat(sprintf("Basis: %s\n", if (USE_PENALIZED)
  paste0("Penalized P-spline, k=", LAG_K) else paste0("Unpenalized ns, df=", LAG_DF)))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY SETUP
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "age_stratified_microregion")
run_dirs <- create_run_output_dir(
  base_dir       = output_base,
  run_label      = "age_interaction_microregion",
  suffix         = RUN_SUFFIX,
  pandemic_phase = INCLUDE_PANDEMIC_PHASE,
  description    = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

write_run_readme(
  run_dir     = run_dirs$run_dir,
  script_name = "05_run_age_interaction_microregion.R",
  description = RUN_DESCRIPTION,
  params = list(
    "PM25_SOURCE"          = PM25_SOURCE,
    "SPATIAL_UNIT"         = "IBGE microregion (~558 units)",
    "POLLUTANT_TYPE"       = POLLUTANT_TYPE,
    "THRESHOLD"            = THRESHOLD,
    "USE_PENALIZED"        = USE_PENALIZED,
    "LAG_K"                = LAG_K,
    "LAG_DF"               = LAG_DF,
    "MIN_LAG"              = MIN_LAG,
    "MAX_LAG"              = MAX_LAG,
    "SCALE_PER"            = SCALE_PER,
    "CONLEY_CUTOFF"        = CONLEY_CUTOFF,
    "VCOV_UNCONDITIONAL"   = VCOV_UNCONDITIONAL,
    "TEMP_LAG_DF"          = TEMP_LAG_DF,
    "PRECIP_LAG_DF"        = PRECIP_LAG_DF,
    "TEMP_PENALIZED"       = TEMP_PENALIZED,
    "PRECIP_PENALIZED"     = PRECIP_PENALIZED,
    "NTHREADS"             = NTHREADS,
    "USE_POP_WEIGHTS"      = USE_POP_WEIGHTS,
    "USE_AGE_SPECIFIC_POP" = USE_AGE_SPECIFIC_POP,
    "CLEAN_MODE"           = CLEAN_MODE,
    "REFERENCE_GROUP"      = REFERENCE_GROUP,
    "ADDITIONAL_COVARS"    = ADDITIONAL_COVARS,
    "AGE_GROUPS"           = paste(unname(GROUP_LABELS), collapse = ", "),
    "OUTCOME_VAR"          = "cases (stacked by age group)",
    "START_DATE"           = as.character(START_DATE),
    "END_DATE"             = as.character(END_DATE)
  ),
  sections = list(
    "Model structure" = c(
      "MICROREGION effect-modification by age. Spatial unit aggregated",
      "from muni->micro via population-weighted means (exposure) and sums",
      "(cases, age-specific populations, total population). Lag variables",
      "rebuilt on the aggregated panel.",
      "Single bam() model with age x PM2.5 lag interaction:",
      "  - 3 age-specific penalized lag blocks for PM2.5",
      "  - climate cross-bases shared across groups",
      sprintf("Lag basis: %s", basis_label),
      "Stacked panel: each (microregion, month) appears 3x (one per age group)",
      if (USE_AGE_SPECIFIC_POP)
        "Outcome: cases ~ offset(log(pop_<age_group>)), Poisson log-link"
      else
        "Outcome: cases ~ offset(log(population)) [TOTAL], Poisson log-link",
      "Fixed effects: code_municip (=code_micro), state_year, state_month, age_group",
      "Inference: joint Conley spatial HAC across the 3 age lag blocks",
      "Fitting engine: bam(fREML) with paraPen (no discrete; project default)"
    )
  )
)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(run_dirs$log_dir,
  paste0("age_interaction_microregion_run_", run_timestamp, ".txt"))
log_lines <- character()


# ==============================================================================
# 2. LOAD AGE-STRATIFIED MUNI PANEL AND AGGREGATE TO MICROREGION (INLINE)
# ==============================================================================

age_data_file <- file.path(
  DATA_PROCESSED, "panel_regression_data",
  sprintf("brazil_tb_pm25_%s_collapsed_age_stratified_analysis_data.rds", PM25_SOURCE)
)
if (!file.exists(age_data_file)) {
  stop(sprintf(
    "Age-stratified muni panel not found: %s\nRun 02_prepare_age_stratified_panel_data.R first.",
    basename(age_data_file)
  ))
}

log_msg(sprintf("Loading age-stratified MUNI panel: %s", basename(age_data_file)))
muni_panel <- readRDS(age_data_file)
# The age-prep script drops `year` at the end; re-derive it (the aggregation
# groups on it and downstream state_year is built from it).
if (!"year" %in% names(muni_panel)) {
  muni_panel$year <- as.integer(format(muni_panel$date_month, "%Y"))
}
log_msg(sprintf("  %s rows x %d cols (%d municipalities)",
  format(nrow(muni_panel), big.mark = ","), ncol(muni_panel),
  dplyr::n_distinct(muni_panel$code_municip)))

age_case_cols <- paste0("cases_", GROUP_LEVELS)
age_pop_cols  <- paste0("pop_",   GROUP_LEVELS)
miss_age <- setdiff(c(age_case_cols, age_pop_cols), names(muni_panel))
if (length(miss_age) > 0) {
  stop("Missing age columns in muni panel: ", paste(miss_age, collapse = ", "),
       "\nRebuild the age-stratified panel (01b + 02).")
}

# --- 2a. Attach IBGE microregion code via cached geobr lookup ----------------
# Cached copy of geobr::lookup_muni() (01_functions/cached_geobr_layer.R), so
# CHPC compute nodes without internet don't need to reach geobr.
log_msg("Attaching IBGE microregion codes (cached geobr::lookup_muni())...")
muni_lookup <- cached_muni_microregion_lookup()

muni_panel <- dplyr::left_join(muni_panel, muni_lookup, by = "code_municip")

n_no_micro <- sum(is.na(muni_panel$code_micro))
if (n_no_micro > 0) {
  log_msg(sprintf("  Dropping %d rows (%.2f%%) with no IBGE microregion match.",
    n_no_micro, 100 * n_no_micro / nrow(muni_panel)))
  muni_panel <- muni_panel[!is.na(muni_panel$code_micro), ]
}
log_msg(sprintf("  %d distinct microregions in panel",
  dplyr::n_distinct(muni_panel$code_micro)))

# --- 2b. Drop pre-existing lag columns (rebuild after aggregation) ----------
lag_pattern <- "_lag\\d+mo$|_lead\\d+mo$|_dist_lag\\d+mo$|_dist_lead\\d+mo$|_PDL\\d+mo|_wDL\\d+mo$"
lag_cols    <- grep(lag_pattern, names(muni_panel), value = TRUE)
collapsed_cols <- grep(
  "^pm25_exceed\\d+_lag\\d+mo$|^no2_exceed\\d+_lag\\d+mo$|^co_exceed\\d+_lag\\d+mo$|^go3_exceed\\d+_lag\\d+mo$|_lag\\d+_\\d+mo$",
  names(muni_panel), value = TRUE
)
drop_cols <- union(lag_cols, collapsed_cols)
log_msg(sprintf("Dropping %d existing lag columns (rebuilt below).", length(drop_cols)))
muni_panel <- muni_panel[, setdiff(names(muni_panel), drop_cols), drop = FALSE]

# --- 2c. Aggregation helpers (mirrors 06_aggregate_to_microregion.R) --------
pwmean <- function(x, w) {
  ok <- !is.na(x) & !is.na(w) & w > 0
  if (!any(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}

candidate_pwmean_vars <- c(
  "avg_pm25", "q90_pm25", "sd_pm25",
  paste0("days_above_", c(15, 25, 35)),
  paste0("no2_days_above_", c(10, 25, 40)),
  paste0("co_days_above_", c(4, 10)),
  paste0("go3_days_above_", c(60, 80, 100, 120)),
  "avg_no2", "avg_co", "avg_go3",
  "avg_temp", "avg_precip", "avg_hum",
  "urban_area_prop", "prop_geneXpert"
)
pwmean_vars <- intersect(candidate_pwmean_vars, names(muni_panel))
log_msg(sprintf("Population-weighted aggregation for %d variables.", length(pwmean_vars)))

required_cols <- c("code_micro", "date_month", "year", "month",
                   "abbrev_state", "population", OUTCOME_VAR, "lat", "lon",
                   age_case_cols, age_pop_cols)
miss_required <- setdiff(required_cols, names(muni_panel))
if (length(miss_required) > 0) {
  stop("Missing required columns for aggregation: ",
       paste(miss_required, collapse = ", "))
}

aggregate_one_month <- function(df) {
  pop_total <- sum(df$population, na.rm = TRUE)
  abbrev_state <- if (pop_total > 0) {
    df$abbrev_state[which.max(df$population)]
  } else {
    df$abbrev_state[1]
  }

  out <- list(
    abbrev_state = abbrev_state,
    population   = pop_total,
    total_cases  = sum(df[[OUTCOME_VAR]], na.rm = TRUE),
    lat          = pwmean(df$lat, df$population),
    lon          = pwmean(df$lon, df$population),
    n_munis      = nrow(df)
  )

  # Age-specific case counts and age-specific populations: sum within micro.
  for (cc in age_case_cols) out[[cc]] <- sum(df[[cc]], na.rm = TRUE)
  for (pc in age_pop_cols)  out[[pc]] <- sum(df[[pc]], na.rm = TRUE)

  for (v in pwmean_vars) out[[v]] <- pwmean(df[[v]], df$population)

  out$name_micro <- df$name_micro[1]
  as.data.frame(out, stringsAsFactors = FALSE)
}

log_msg("Aggregating to (code_micro, date_month)...")
t0 <- Sys.time()
micro_panel <- as.data.frame(muni_panel) %>%
  dplyr::group_by(code_micro, date_month, year, month) %>%
  dplyr::group_modify(~ aggregate_one_month(.x)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    log_pop     = log(population),
    state_year  = interaction(abbrev_state, year, drop = TRUE),
    state_month = interaction(abbrev_state, month, drop = TRUE)
  )
log_msg(sprintf("  Aggregation: %.1f minutes",
  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
log_msg(sprintf("  Microregion-month panel: %s rows, %d microregions, %d months",
  format(nrow(micro_panel), big.mark = ","),
  dplyr::n_distinct(micro_panel$code_micro),
  dplyr::n_distinct(micro_panel$date_month)))

# Sanity check: case totals are invariant to spatial partition
muni_total    <- sum(muni_panel$total_cases, na.rm = TRUE)
mic_total     <- sum(micro_panel$total_cases, na.rm = TRUE)
log_msg(sprintf("  Total-case check: muni=%s vs micro=%s",
  format(muni_total, big.mark = ","), format(mic_total, big.mark = ",")))
for (cc in age_case_cols) {
  log_msg(sprintf("    %-24s muni=%s vs micro=%s", cc,
    format(sum(muni_panel[[cc]], na.rm = TRUE), big.mark = ","),
    format(sum(micro_panel[[cc]], na.rm = TRUE), big.mark = ",")))
}
if (mic_total != muni_total) {
  warning("Total case sum changed after microregion aggregation.")
}

rm(muni_panel); gc()

# --- 2d. Mirror code_micro into code_municip for helper compatibility -------
# Must precede the lag rebuild: create_exceedance_lags()/get_lag_matrix() use a
# hard-coded default group_var = "code_municip" (the grouped_df grouping is NOT
# threaded through), so that column must physically exist before lags are built.
micro_panel$code_municip <- micro_panel$code_micro

# --- 2e. Rebuild lag variables on the aggregated panel ----------------------
log_msg("Rebuilding lag variables on microregion panel...")
t0 <- Sys.time()
micro_panel <- micro_panel %>%
  dplyr::arrange(code_municip, date_month) %>%
  dplyr::group_by(code_municip) %>%
  add_exceedance_lags_all(pollutant_specs,             mode = MODE) %>%
  add_exceedance_lags_all(pollutant_specs_distributed, mode = "distributed") %>%
  add_dose_metrics_all(dose_specs, metrics = c("mean", "q90")) %>%
  add_collapsed_lags_all(collapsed_lag_vars, collapsed_lag_specs) %>%
  add_exceedance_lags_all(pollutant_specs_leads, mode = "lead") %>%
  add_exceedance_lags_all(pollutant_specs_leads, mode = "distributed_lead") %>%
  add_dose_metrics_all(dose_specs_leads,
    metrics = c("mean", "q90"), direction = "lead") %>%
  dplyr::ungroup()
log_msg(sprintf("  Lag rebuild: %.1f minutes",
  as.numeric(difftime(Sys.time(), t0, units = "mins"))))

panel_wide <- micro_panel
rm(micro_panel); gc()


# ==============================================================================
# 3. APPLY STUDY PERIOD AND CLEAN MODE
# ==============================================================================

eff_start <- if (!is.null(STUDY_START)) STUDY_START else START_DATE
eff_end   <- if (!is.null(STUDY_END))   STUDY_END   else END_DATE
panel_wide <- panel_wide %>%
  dplyr::filter(date_month >= eff_start & date_month <= eff_end)
log_msg(sprintf("Study period: %s to %s",
  as.character(eff_start), as.character(eff_end)))

if (CLEAN_MODE == "full") {
  log_msg("Applying clean_panel_data() - full restrictions (microregion units).")
  cleaned_result <- clean_panel_data(
    data                = panel_wide,
    muni_var            = "code_micro",
    min_population      = 5000,
    max_zero_frac       = 0.3,
    min_pm25_coverage   = 0.5,
    max_lag             = 18,
    require_full_panel  = TRUE,
    analysis_start_year = 2003
  )
  panel_wide <- cleaned_result$data
} else {
  log_msg("CLEAN_MODE = 'none': dropping first MAX_LAG months per microregion + NA lat/lon only.")
  n_before <- nrow(panel_wide)
  panel_wide <- panel_wide %>%
    dplyr::group_by(code_micro) %>%
    dplyr::arrange(date_month, .by_group = TRUE) %>%
    dplyr::slice(-(1:MAX_LAG)) %>%
    dplyr::ungroup() %>%
    dplyr::filter(!is.na(lat), !is.na(lon))
  log_msg(sprintf("  %d -> %d rows (dropped %d)",
    n_before, nrow(panel_wide), n_before - nrow(panel_wide)))
}

append_run_readme_section(run_dirs$run_dir, "Data extent (observed)",
  summarize_data_extent(panel_wide))


# ==============================================================================
# 4. STACK INTO LONG FORMAT (3 rows per microregion-month)
# ==============================================================================

log_msg("Stacking panel into long format (3 rows per microregion-month)...")
strata <- lapply(GROUP_LEVELS, function(g) {
  d            <- panel_wide
  d$age_group  <- g
  d$cases      <- d[[paste0("cases_", g)]]
  d$offset_pop <- if (USE_AGE_SPECIFIC_POP) d[[paste0("pop_", g)]] else d$population
  d
})
analysis_df <- dplyr::bind_rows(strata)
analysis_df$age_group  <- factor(analysis_df$age_group, levels = GROUP_LEVELS)
# Guard the offset: non-positive / NA age population -> NA so na.omit drops it
# (log(0) = -Inf would otherwise break the fit). 0% NA expected for age pops.
analysis_df$offset_pop <- ifelse(is.finite(analysis_df$offset_pop) &
                                   analysis_df$offset_pop > 0,
                                 analysis_df$offset_pop, NA_real_)
n_bad_offset <- sum(is.na(analysis_df$offset_pop))
if (n_bad_offset > 0) {
  log_msg(sprintf("  %d stacked rows have non-positive/NA offset population (dropped at fit).",
    n_bad_offset))
}

log_msg(sprintf("Stacked panel: %s rows (%d microregions x %.0f months x %d groups)",
  format(nrow(analysis_df), big.mark = ","),
  dplyr::n_distinct(analysis_df$code_micro),
  nrow(analysis_df) / dplyr::n_distinct(analysis_df$code_micro) / length(GROUP_LEVELS),
  length(GROUP_LEVELS)))

for (g in GROUP_LEVELS) {
  sel     <- analysis_df$age_group == g
  n_cases <- sum(analysis_df$cases[sel], na.rm = TRUE)
  n_zeros <- sum(analysis_df$cases[sel] == 0, na.rm = TRUE)
  n_total <- sum(sel)
  log_msg(sprintf("  %s: %s cases, %.1f%% zero-months",
    GROUP_LABELS[g], format(n_cases, big.mark = ","),
    100 * n_zeros / n_total))
}

analysis_df <- prepare_bam_factors(analysis_df)

if (INCLUDE_PANDEMIC_PHASE) {
  analysis_df <- add_pandemic_phase(analysis_df)
  analysis_df$pandemic_phase <- droplevels(analysis_df$pandemic_phase)
  n_phase_levels <- nlevels(analysis_df$pandemic_phase)
  log_msg(sprintf(
    "Pandemic phase levels: %s (n per level: %s)",
    paste(levels(analysis_df$pandemic_phase), collapse = ", "),
    paste(as.integer(table(analysis_df$pandemic_phase)), collapse = ", ")
  ))
  if (n_phase_levels < 2) {
    log_msg("  Only one pandemic-phase level - dropping from covariates.")
    ADDITIONAL_COVARS <- setdiff(ADDITIONAL_COVARS, "state_pandemic_phase")
  }
}

pop_wts <- if (USE_POP_WEIGHTS) analysis_df$population / mean(analysis_df$population) else NULL
if (USE_POP_WEIGHTS) log_msg("Population weighting: ENABLED")

log_msg(sprintf(
  "FE levels - microregion: %d | state-year: %d | state-month: %d",
  nlevels(analysis_df$code_municip),
  nlevels(analysis_df$state_year),
  nlevels(analysis_df$state_month)
))


# ==============================================================================
# 5. DERIVED CONFIGURATION
# ==============================================================================

EXCEED_LAG_VARS <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo")
TEMP_LAG_VARS   <- paste0("avg_temp_mean_lag",   1:MAX_LAG, "mo")
PRECIP_LAG_VARS <- paste0("avg_precip_mean_lag", 1:MAX_LAG, "mo")

stopifnot(all(EXCEED_LAG_VARS %in% names(analysis_df)))
stopifnot(all(TEMP_LAG_VARS   %in% names(analysis_df)))
stopifnot(all(PRECIP_LAG_VARS %in% names(analysis_df)))


# ==============================================================================
# 6. CREATE INTERACTION LAG BLOCKS (one per age group)
# ==============================================================================

log_msg("\n--- Building interaction lag blocks ---")

lag_vars_pm <- EXCEED_LAG_VARS
if (!is.null(LAG_RANGE)) {
  idx <- seq_along(lag_vars_pm)
  lag_vars_pm <- lag_vars_pm[idx >= LAG_RANGE[1] & idx <= LAG_RANGE[2]]
}
n_lags <- length(lag_vars_pm)
lags <- if (!is.null(LAG_RANGE)) seq(LAG_RANGE[1], LAG_RANGE[2]) else seq_len(n_lags)

if (USE_PENALIZED) {
  log_msg(sprintf("  Basis mode: PENALIZED P-spline (k=%d)", LAG_K))
  sc_pm <- mgcv::smoothCon(
    mgcv::s(lags, bs = "ps", k = LAG_K),
    data = data.frame(lags = lags), absorb.cons = FALSE
  )
  B_pm <- sc_pm[[1]]$X
  S_pm <- sc_pm[[1]]$S[[1]]
} else {
  log_msg(sprintf("  Basis mode: UNPENALIZED ns (df=%d)", LAG_DF))
  B_pm <- splines::ns(lags, df = LAG_DF, Boundary.knots = range(lags))
  S_pm <- NULL
}
log_msg(sprintf("  PM2.5 basis: %d lags x %d basis functions", nrow(B_pm), ncol(B_pm)))

lag_mat_pm <- as.matrix(analysis_df[, lag_vars_pm, drop = FALSE])
Z_pm <- lag_mat_pm %*% B_pm

# Clean block-name stems (already underscore/lowercase; sanitize defensively).
region_clean <- tolower(gsub("[^a-z0-9]+", "_", GROUP_LEVELS))
region_clean <- gsub("_$", "", region_clean)
stopifnot(!anyDuplicated(region_clean))

dl_pm_names  <- character()
paraPen_list <- list()

for (i in seq_along(GROUP_LEVELS)) {
  g          <- GROUP_LEVELS[i]
  g_clean    <- region_clean[i]
  indicator  <- as.numeric(analysis_df$age_group == g)

  pm_name <- paste0("dl_pm_", g_clean)
  analysis_df[[pm_name]] <- I(Z_pm * indicator)
  dl_pm_names <- c(dl_pm_names, pm_name)
  if (USE_PENALIZED) paraPen_list[[pm_name]] <- list(as.matrix(S_pm))

  log_msg(sprintf("  Created %s (n_nonzero = %s)",
    pm_name, format(sum(indicator > 0), big.mark = ",")))
}
if (USE_PENALIZED) {
  log_msg(sprintf("  Total penalized blocks: %d", length(paraPen_list)))
}


# ==============================================================================
# 7. BUILD CLIMATE CROSS-BASES
# ==============================================================================

log_msg("\n--- Building climate cross-bases ---")

if (TEMP_PENALIZED) {
  cb_temp <- create_penalized_lag_block(
    data = analysis_df, lag_varnames = TEMP_LAG_VARS,
    k = TEMP_LAG_K, lag_range = LAG_RANGE,
    prefix = "temp_cb", verbose = TRUE
  )
} else {
  cb_temp <- create_spline_crossbasis(
    data = analysis_df, lag_varnames = TEMP_LAG_VARS,
    lag_df = TEMP_LAG_DF, lag_range = LAG_RANGE,
    prefix = "temp_cb", verbose = TRUE
  )
}
if (PRECIP_PENALIZED) {
  cb_precip <- create_penalized_lag_block(
    data = cb_temp$data, lag_varnames = PRECIP_LAG_VARS,
    k = PRECIP_LAG_K, lag_range = LAG_RANGE,
    prefix = "precip_cb", verbose = TRUE
  )
} else {
  cb_precip <- create_spline_crossbasis(
    data = cb_temp$data, lag_varnames = PRECIP_LAG_VARS,
    lag_df = PRECIP_LAG_DF, lag_range = LAG_RANGE,
    prefix = "precip_cb", verbose = TRUE
  )
}
analysis_df <- cb_precip$data

if (TEMP_PENALIZED)   paraPen_list$temp_cb   <- list(as.matrix(cb_temp$penalty_S))
if (PRECIP_PENALIZED) paraPen_list$precip_cb <- list(as.matrix(cb_precip$penalty_S))


# ==============================================================================
# 8. FIT INTERACTION MODEL
# ==============================================================================

log_msg("\n============================================================")
log_msg(sprintf("[MICROREGION] FITTING INTERACTION MODEL: PM2.5 x AGE (%s)",
  if (USE_PENALIZED) "penalized" else "unpenalized"))
log_msg("============================================================")

fe_terms <- c("code_municip", "state_year", "state_month")  # code_municip carries microregion
climate_covars <- c(
  if (TEMP_PENALIZED)   "temp_cb"   else cb_temp$cb_names,
  if (PRECIP_PENALIZED) "precip_cb" else cb_precip$cb_names,
  ADDITIONAL_COVARS
)

rhs_parts <- c(
  paste0("0 + ", paste(dl_pm_names, collapse = " + ")),
  "age_group",
  climate_covars,
  fe_terms
)
rhs <- paste(rhs_parts, collapse = " + ")
fml <- as.formula(sprintf("cases ~ %s + offset(log(offset_pop))", rhs))

log_msg("\nFitting bam() model (fREML, no discrete)...")
t0 <- Sys.time()
bam_args <- list(
  formula = fml, data = analysis_df,
  family  = poisson(link = "log"), method = "fREML",
  nthreads = NTHREADS,
  drop.unused.levels = TRUE,
  control = gam.control(trace = TRUE)
)
if (length(paraPen_list) > 0) bam_args$paraPen <- paraPen_list
if (!is.null(pop_wts))        bam_args$weights <- pop_wts

model <- do.call(bam, bam_args)
elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
attr(model, "elapsed_min")  <- elapsed
attr(model, "basis_mode")   <- if (USE_PENALIZED) "penalized_ps" else "unpenalized_ns"
attr(model, "spatial_unit") <- "microregion"

log_msg(sprintf("Model fitted in %.1f minutes", elapsed))
log_msg(sprintf("  AIC: %.1f | Deviance explained: %.1f%%",
  AIC(model), summary(model)$dev.expl * 100))


# ==============================================================================
# 9. JOINT CONLEY VCOV (PM2.5 across age blocks)
# ==============================================================================

V_conley_pm <- NULL
if (!is.null(CONLEY_CUTOFF)) {
  log_msg(sprintf(
    "\n--- Computing JOINT Conley vcov (PM2.5 across age groups, cutoff %g km, bread = %s) ---",
    CONLEY_CUTOFF, if (VCOV_UNCONDITIONAL) "Vc" else "Vp"))
  V_conley_pm <- vcov_conley_bam(
    model = model, data = analysis_df,
    cutoff = CONLEY_CUTOFF, dl_prefix = dl_pm_names,
    lat = "lat", lon = "lon",
    unconditional = VCOV_UNCONDITIONAL, verbose = TRUE
  )
  attr(model, "vcov_type") <- sprintf(
    "Conley spatial HAC, JOINT across age blocks (cutoff = %g km, bread = %s)",
    CONLEY_CUTOFF, if (VCOV_UNCONDITIONAL) "Vc unconditional" else "Vp conditional"
  )
} else {
  attr(model, "vcov_type") <- sprintf(
    "bam default (Bayesian posterior, %s)",
    if (VCOV_UNCONDITIONAL) "Vc unconditional" else "Vp conditional"
  )
}
conley_vcovs <- list(pm25 = V_conley_pm)


# ==============================================================================
# 10. EXTRACT LAG-RESPONSE CURVES PER AGE GROUP
# ==============================================================================

log_msg("\n--- Extracting lag-response curves per age group ---")

all_lag_curves    <- list()
cumulative_summary <- data.frame()

for (i in seq_along(GROUP_LEVELS)) {
  g         <- GROUP_LEVELS[i]
  g_clean   <- region_clean[i]
  label     <- GROUP_LABELS[g]
  pm_prefix <- paste0("dl_pm_", g_clean)

  lag_curve <- extract_lag_response_bam(
    model = model, lag_basis = B_pm,
    dl_prefix = pm_prefix, lag_positions = lags,
    scale_per = SCALE_PER, vcov_override = V_conley_pm
  )
  cum <- attr(lag_curve, "cumulative")
  log_msg(sprintf(
    "  %s -- PM2.5 cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
    label, SCALE_PER, THRESHOLD,
    cum$pct_change, cum$pct_change_lower, cum$pct_change_upper))

  all_lag_curves[[g]] <- lag_curve %>% dplyr::mutate(group = label)

  n_grp   <- sum(analysis_df$age_group == g, na.rm = TRUE)
  n_micro <- dplyr::n_distinct(analysis_df$code_micro[analysis_df$age_group == g])
  edf_pm  <- sum(model$edf[grepl(pm_prefix, names(coef(model)))])
  log_msg(sprintf("  %s -- edf: PM2.5=%.1f/%d", label, edf_pm, ncol(B_pm)))

  cumulative_summary <- dplyr::bind_rows(cumulative_summary, data.frame(
    group = label, pollutant = "PM2.5",
    pct_change = cum$pct_change,
    pct_change_lower = cum$pct_change_lower,
    pct_change_upper = cum$pct_change_upper,
    rr = cum$rr, rr_lower = cum$rr_lower, rr_upper = cum$rr_upper,
    beta = cum$beta, se = cum$se,
    n_obs = n_grp, n_micro = n_micro,
    edf = edf_pm, basis_dim = ncol(B_pm),
    stringsAsFactors = FALSE
  ))

  saveRDS(lag_curve,
    file.path(run_dirs$results_dir, paste0("lag_response_pm25_", g_clean, ".rds")))
}


# ==============================================================================
# 11. SAVE MODEL, CLIMATE LAG-RESPONSE, AND METADATA
# ==============================================================================

saveRDS(slim_bam_model(model),
  file.path(run_dirs$models_dir, "interaction_model.rds"))

extract_and_plot_climate_lag_response(
  model = model, cb_temp = cb_temp, cb_precip = cb_precip,
  scale_per_temp = SCALE_PER_TEMP, scale_per_precip = SCALE_PER_PRECIP,
  stage_label = "interaction", title_suffix = " - microregion age",
  results_dir = run_dirs$results_dir, plots_dir = run_dirs$plots_dir,
  file_suffix = "interaction"
)

saveRDS(cumulative_summary,
  file.path(run_dirs$results_dir, "cumulative_effects.rds"))
saveRDS(list(
  B_pm = B_pm, lags = lags, region_clean = region_clean,
  GROUP_LEVELS = GROUP_LEVELS, GROUP_LABELS = GROUP_LABELS,
  GROUP_COLORS = GROUP_COLORS,
  SCALE_PER = SCALE_PER, THRESHOLD = THRESHOLD,
  USE_PENALIZED = USE_PENALIZED, LAG_DF = LAG_DF, LAG_K = LAG_K,
  MIN_LAG = MIN_LAG, MAX_LAG = MAX_LAG,
  USE_AGE_SPECIFIC_POP = USE_AGE_SPECIFIC_POP,
  REFERENCE_GROUP = REFERENCE_GROUP,
  POLLUTANT_TYPE = POLLUTANT_TYPE, TYPE_CLEAN = TYPE_CLEAN,
  PM25_SOURCE = PM25_SOURCE,
  SPATIAL_UNIT = "microregion",
  conley_vcovs = conley_vcovs
), file.path(run_dirs$results_dir, "fit_metadata.rds"))

log_msg("\n--- Cumulative effects summary ---")
print(cumulative_summary)


# ==============================================================================
# 12. OMNIBUS INTERACTION TEST: HETEROGENEITY ACROSS AGE GROUPS (PM2.5)
# ==============================================================================

log_msg("\n--- Omnibus interaction test: PM2.5 heterogeneity across age groups ---")

w_pm <- colSums(B_pm)

all_coefs      <- names(coef(model))
region_idx     <- list()
region_cum_log <- numeric(length(GROUP_LEVELS))
for (i in seq_along(GROUP_LEVELS)) {
  pm_prefix_i <- paste0("dl_pm_", region_clean[i])
  idx_i <- which(grepl(pm_prefix_i, all_coefs))
  region_idx[[i]] <- idx_i
  region_cum_log[i] <- sum(w_pm * coef(model)[idx_i])
}

ref <- which(GROUP_LEVELS == REFERENCE_GROUP)
if (length(ref) != 1) ref <- 1
n_contrasts <- length(GROUP_LEVELS) - 1
comparators <- setdiff(seq_along(GROUP_LEVELS), ref)

# Use the JOINT Conley HAC vcov for the cb block (biome-style), Bayesian for rest.
V_full <- vcov(model, unconditional = VCOV_UNCONDITIONAL)
if (!is.null(V_conley_pm)) {
  pm_coef_in_full <- attr(V_conley_pm, "dl_names")
  joint_idx_pm    <- match(pm_coef_in_full, names(coef(model)))
  if (any(is.na(joint_idx_pm))) {
    stop("V_conley_pm names do not align with coef(model) names.")
  }
  V_full[joint_idx_pm, joint_idx_pm] <- V_conley_pm
  log_msg(sprintf(
    "  Inference: V_full[cb_block] replaced with JOINT Conley HAC (%d x %d)",
    length(joint_idx_pm), length(joint_idx_pm)))
}

contrast_diffs <- numeric(n_contrasts)
L_mat <- matrix(0, nrow = n_contrasts, ncol = length(coef(model)))
for (j in seq_len(n_contrasts)) {
  comp <- comparators[j]
  L_mat[j, region_idx[[comp]]] <-  w_pm
  L_mat[j, region_idx[[ref]]]  <- -w_pm
  contrast_diffs[j] <- region_cum_log[comp] - region_cum_log[ref]
}

if (!is.null(V_conley_pm)) {
  stopifnot(all(L_mat[, -joint_idx_pm] == 0))
}

V_contrast    <- L_mat %*% V_full %*% t(L_mat)
chi2_stat     <- as.numeric(t(contrast_diffs) %*% solve(V_contrast) %*% contrast_diffs)
p_val_omnibus <- pchisq(chi2_stat, df = n_contrasts, lower.tail = FALSE)

# DerSimonian-Laird heterogeneity
region_cum_var <- vapply(seq_along(GROUP_LEVELS), function(i) {
  idx_i <- region_idx[[i]]
  V_i   <- V_full[idx_i, idx_i, drop = FALSE]
  as.numeric(t(w_pm) %*% V_i %*% w_pm)
}, numeric(1))

k_strata   <- length(GROUP_LEVELS)
weights_fe <- 1 / region_cum_var
theta_bar  <- sum(weights_fe * region_cum_log) / sum(weights_fe)
Q_stat     <- sum(weights_fe * (region_cum_log - theta_bar)^2)
df_Q       <- k_strata - 1
p_Q        <- pchisq(Q_stat, df = df_Q, lower.tail = FALSE)
tau2_DL    <- max(0, (Q_stat - df_Q) /
  (sum(weights_fe) - sum(weights_fe^2) / sum(weights_fe)))
I2         <- max(0, 100 * (Q_stat - df_Q) / Q_stat)

.fmt_p <- function(p) {
  if (is.na(p))    return("NA")
  if (p < 1e-4)    return("< 0.0001")
  sprintf("%.4f", p)
}

log_msg(sprintf("  Reference group: %s", GROUP_LABELS[GROUP_LEVELS[ref]]))
log_msg(sprintf("  Omnibus Wald chi2(%d) = %.3f | p = %s",
  n_contrasts, chi2_stat, .fmt_p(p_val_omnibus)))
log_msg(sprintf("  Cochran Q(%d) = %.3f | p = %s",
  df_Q, Q_stat, .fmt_p(p_Q)))
log_msg(sprintf(
  "  tau^2 (DL) = %.4g | tau (per %d days) = %.4g | I^2 = %.1f%%",
  tau2_DL, SCALE_PER, sqrt(tau2_DL) * SCALE_PER, I2))
if (p_val_omnibus < 0.05) {
  log_msg("  => Significant heterogeneity in PM2.5 effect across age groups")
} else {
  log_msg("  => No significant heterogeneity at alpha = 0.05")
}

interaction_test <- data.frame(
  test             = "omnibus_chi2",
  reference_group  = GROUP_LABELS[GROUP_LEVELS[ref]],
  df               = n_contrasts,
  chi2_stat        = chi2_stat,
  p_value          = p_val_omnibus,
  Q_stat           = Q_stat,
  Q_df             = df_Q,
  Q_p_value        = p_Q,
  tau2_DL          = tau2_DL,
  I2               = I2,
  stringsAsFactors = FALSE
)
saveRDS(interaction_test,
  file.path(run_dirs$results_dir, "interaction_test_pm25.rds"))


# ==============================================================================
# 13. COMPARISON PLOTS
# ==============================================================================

log_msg("\nGenerating comparison plots...")

overlay_df <- dplyr::bind_rows(all_lag_curves) %>%
  dplyr::mutate(group = factor(group, levels = unname(GROUP_LABELS)))

p_overlay <- ggplot(overlay_df, aes(x = lag, color = group, fill = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
    alpha = 0.10, color = NA) +
  geom_line(aes(y = pct_change), linewidth = 0.9) +
  geom_point(aes(y = pct_change), size = 1.8) +
  scale_color_manual(values = GROUP_COLORS) +
  scale_fill_manual(values = GROUP_COLORS) +
  scale_x_continuous(breaks = seq(MIN_LAG, MAX_LAG, by = 2)) +
  labs(
    x = "Lag (months)",
    y = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER),
    title = sprintf("[Microregion] PM2.5 > %d Exceedance -> TB: By Age Group", THRESHOLD),
    subtitle = sprintf("%s | 95%% CI | p(heterogeneity)=%s",
      basis_label, .fmt_p(p_val_omnibus)),
    color = NULL, fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    panel.grid      = element_blank(),
    plot.title      = element_text(face = "bold"),
    legend.position = "bottom",
    axis.line       = element_line(colour = "black")
  )
ggsave(file.path(run_dirs$plots_dir, "comparison_overlay_pm25.pdf"),
  p_overlay, width = 10, height = 6, dpi = 300)

p_facet <- ggplot(overlay_df, aes(x = lag)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper, fill = group),
    alpha = 0.15) +
  geom_line(aes(y = pct_change, color = group), linewidth = 0.8) +
  geom_point(aes(y = pct_change, color = group), size = 1.2) +
  scale_color_manual(values = GROUP_COLORS) +
  scale_fill_manual(values = GROUP_COLORS) +
  scale_x_continuous(breaks = seq(MIN_LAG, MAX_LAG, by = 3)) +
  facet_wrap(~group, ncol = 1, scales = "free_y") +
  labs(
    x = "Lag (months)",
    y = sprintf("%% change\nper %d additional high-exposure days", SCALE_PER),
    title = sprintf("[Microregion] PM2.5 > %d: By Age Group", THRESHOLD),
    subtitle = sprintf("%s | p(heterogeneity)=%s", basis_label, .fmt_p(p_val_omnibus))
  ) +
  theme_classic(base_size = 10) +
  theme(
    panel.grid      = element_blank(),
    plot.title      = element_text(face = "bold", size = 11),
    legend.position = "none",
    strip.text      = element_text(face = "bold", size = 9),
    axis.line       = element_line(colour = "black")
  )
ggsave(file.path(run_dirs$plots_dir, "comparison_faceted_pm25.pdf"),
  p_facet, width = 7, height = 7, dpi = 300)

n_lags_model <- length(lags)
forest_df <- cumulative_summary %>%
  dplyr::mutate(
    avg_pct    = (rr^(1 / n_lags_model) - 1) * 100,
    avg_pct_lo = (rr_lower^(1 / n_lags_model) - 1) * 100,
    avg_pct_hi = (rr_upper^(1 / n_lags_model) - 1) * 100,
    group      = factor(group, levels = rev(unname(GROUP_LABELS)))
  )

p_forest <- ggplot(forest_df, aes(x = avg_pct, y = group, color = group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_pointrange(aes(xmin = avg_pct_lo, xmax = avg_pct_hi),
    size = 0.8, linewidth = 0.7) +
  scale_color_manual(values = GROUP_COLORS, guide = "none") +
  labs(
    x = sprintf("Avg monthly %% change\n(geometric mean, per %d additional high-exposure days)", SCALE_PER),
    y = NULL,
    title = sprintf("[Microregion] Average Monthly PM2.5 Effect by Age Group: >%d", THRESHOLD),
    subtitle = sprintf("%s | 95%% CI | p(heterogeneity)=%s",
      basis_label, .fmt_p(p_val_omnibus))
  ) +
  theme_classic(base_size = 12) +
  theme(
    panel.grid      = element_blank(),
    plot.title      = element_text(face = "bold"),
    axis.line       = element_line(colour = "black")
  )
ggsave(file.path(run_dirs$plots_dir, "avg_effect_forest.pdf"),
  p_forest, width = 8, height = 4, dpi = 300)

log_msg("All comparison plots saved")


# ==============================================================================
# 14. WRITE LOG
# ==============================================================================

log_msg(sprintf("\nRun completed: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

log_lines <- c(
  log_lines, "",
  strrep("=", 60), "SUMMARY (MICROREGION FE - AGE INTERACTION)", strrep("=", 60),
  "",
  sprintf("  PM2.5 source:       %s", PM25_SOURCE),
  sprintf("  Spatial unit:       IBGE microregion (~558 units)"),
  sprintf("  PM2.5 threshold:    %d", THRESHOLD),
  sprintf("  Lag range:          %d-%d months", MIN_LAG, MAX_LAG),
  sprintf("  Basis:              %s",
    if (USE_PENALIZED) paste0("Penalized P-spline, k=", LAG_K)
    else paste0("Unpenalized ns, df=", LAG_DF)),
  sprintf("  Offset:             %s",
    if (USE_AGE_SPECIFIC_POP) "age-specific population" else "total population"),
  sprintf("  Conley cutoff:      %s",
    if (is.null(CONLEY_CUTOFF)) "NULL" else paste0(CONLEY_CUTOFF, " km")),
  "",
  "--- MODEL RESULTS ---",
  sprintf("  AIC: %.1f | Deviance explained: %.1f%%",
    AIC(model), summary(model)$dev.expl * 100),
  sprintf("  Reference group: %s", GROUP_LABELS[GROUP_LEVELS[ref]]),
  sprintf("  Omnibus interaction test: chi2(%d)=%.3f, p=%s",
    n_contrasts, chi2_stat, .fmt_p(p_val_omnibus)),
  sprintf("  Cochran Q(%d)=%.3f, p=%s | I^2=%.1f%%",
    df_Q, Q_stat, .fmt_p(p_Q), I2),
  ""
)

for (i in seq_len(nrow(cumulative_summary))) {
  row <- cumulative_summary[i, ]
  log_lines <- c(log_lines, sprintf(
    "  %s / %s: %.3f%% [%.3f, %.3f] | n=%s | microregions=%d",
    row$group, row$pollutant,
    row$pct_change, row$pct_change_lower, row$pct_change_upper,
    format(row$n_obs, big.mark = ","), row$n_micro
  ))
}

log_lines <- c(log_lines, "", "Files saved:",
  paste0("  ", list.files(run_dirs$run_dir, recursive = TRUE)))

writeLines(log_lines, log_path)

cat("\n==============================================================\n")
cat("DONE (microregion age interaction). Run ID:", run_dirs$run_id, "\n")
cat("Outputs:", run_dirs$run_dir, "\n")
cat("Log:", log_path, "\n")
cat("==============================================================\n")
disarm_run_cleanup(.cleanup_state)
