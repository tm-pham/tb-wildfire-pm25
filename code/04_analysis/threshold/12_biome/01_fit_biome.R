# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: FIT: Biome Interaction -- Spline DLM
# ------------------------------------------------------------------------------
# Description:
# Fits a single Stage C model (PM2.5 exceedance + temperature + precipitation +
# NO2 exceedance + prop_geneXpert, spline DLM) with an interaction between the
# PM2.5 / NO2 lag blocks and the Brazilian biome (6 biomes).
#
# Biomes are assigned via the municipality-biome lookup table created by
# 04_assign_municipality_biomes.R. The six biomes are:
#   Amazonia, Cerrado, Caatinga, Mata Atlantica, Pampa, Pantanal
#
# The lag basis can be either:
#   - Unpenalized natural splines (ns, default): parametric cross-basis with
#     fixed degrees of freedom (LAG_DF). No paraPen needed.
#   - Penalized P-splines (smoothCon + paraPen): REML-selected smoothness.
#     Toggle via USE_PENALIZED.
#
# With 6 biomes x 2 pollutants = 12 interaction blocks.
#
# This script fits the model and saves results. Plots are created separately
# in 02_plot_biome.R.
#
# Run order:
#   1. Rscript code/02_data_processing/create_panel_data/04_assign_municipality_biomes.R
#      (one-shot: creates {DATA_PROCESSED}/biomes/municipality_biome_lookup.rds)
#   2. Rscript code/04_analysis/threshold/12_biome/01_fit_biome.R   (this file)
#   3. Rscript code/04_analysis/threshold/12_biome/02_plot_biome.R  (reads results from step 2)
#
# Outputs (each run in its own timestamped folder):
#   {PANEL_RESULTS}/biome_stratified/
#   +-- {YYYYMMDD_HHMMSS}_biome[_{suffix}]/
#       +-- README.txt
#       +-- models/   (interaction_model.rds)
#       +-- results/  (lag_response_*.rds, cumulative_effects.rds,
#       |              biome_distribution.rds, interaction_test_pm25.rds)
#       +-- log/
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
USE_PENALIZED <- T     # FALSE = unpenalized ns(); TRUE = penalized P-splines
LAG_DF        <- 3        # Degrees of freedom for unpenalized ns() (used when USE_PENALIZED = FALSE)

# --- Exposure definition ---
POLLUTANT_TYPE <- "PM2.5"
THRESHOLD      <- 25
TYPE_CLEAN     <- tolower(gsub("[^A-Za-z0-9]", "", POLLUTANT_TYPE))

# --- NO2 configuration ---
# Toggle whether to include NO2 in the model as a second set of biome-specific
# lag blocks. When FALSE, the model reduces to PM2.5 x biome + climate + FE
# (plus ADDITIONAL_COVARS) and nothing NO2-related is built, tested, or saved.
INCLUDE_NO2   <- F
NO2_THRESHOLD <- 25
NO2_LAG_DF    <- 4      # df for unpenalized NO2 basis
NO2_LAG_K     <- 8        # k  for penalized NO2 basis

# --- Model parameters ---
MAX_LAG    <- 24
MIN_LAG    <- 1
LAG_K      <- 8           # Basis dimension for penalized P-spline (used when USE_PENALIZED = TRUE); headline k=8
SCALE_PER  <- 14
NTHREADS   <- 1
TEMP_LAG_DF   <- 3 # df for temperature cross-basis (unpenalized only)
PRECIP_LAG_DF <- 3 # df for precipitation cross-basis (unpenalized only)
# When TRUE, fit climate covariate as a penalized P-spline over the lag
# index (paraPen, smoothness via fREML) using basis dimension *_LAG_K.
# When FALSE, use the fixed-df natural-spline cross-basis (*_LAG_DF).
# Independent of USE_PENALIZED (which controls the pollutant blocks).
TEMP_PENALIZED   <- F
PRECIP_PENALIZED <- F
TEMP_LAG_K       <- 8
PRECIP_LAG_K     <- 8
SCALE_PER_TEMP   <- 5   # Display scale for temperature lag-response (per +5 C)
SCALE_PER_PRECIP <- 10  # Display scale for precipitation lag-response (per +10 mm)
CONLEY_CUTOFF <- 300
# Posterior covariance for the cb block:
#   FALSE = mgcv default Vp (conditional on smoothing parameters)
#   TRUE  = Vc (Marra & Wood 2012; adds smoothing-parameter uncertainty).
# Used as Conley sandwich bread AND for the non-cb block of the V_full
# substitution that feeds omnibus / contrast inference.
VCOV_UNCONDITIONAL <- FALSE
# FALSE since 2026-11-23: Vc is not the inverse Hessian, so it is not a valid
# Conley bread (paneldlm 4ea78af); vcov_conley_bam() ignores TRUE anyway.
LAG_RANGE     <- c(MIN_LAG, MAX_LAG)

# --- Population weighting ---
USE_POP_WEIGHTS <- FALSE

# --- Sample restrictions ---
# "full" : apply all clean_panel_data() filters.
# "none" : drop first MAX_LAG months per muni + NA lat/lon only.
CLEAN_MODE <- "full"

# --- Covariates ---
# INCLUDE_PANDEMIC_PHASE = TRUE adds a 5-level pandemic-phase factor
# (pre_pandemic, wave1_ancestral, wave2_gamma, wave3_omicron, post_acute)
# as a covariate. See add_pandemic_phase() for the date cutoffs.
INCLUDE_PANDEMIC_PHASE <- T

# Pandemic adjustment representation (only meaningful when
# INCLUDE_PANDEMIC_PHASE = TRUE and INCLUDE_URBAN_PANDEMIC_INTERACTION = FALSE):
#   "factor": discrete state x pandemic_phase fixed effects (5 phases). Default.
#   "smooth": state-specific smooth in months_since_covid via the fs basis.
#     Materialized as a matrix column + single paraPen entry (NOT an s() term)
#     so it composes with bam's paraPen mechanism alongside the dl_pm_* and
#     climate cb blocks. bam(discrete=TRUE) cannot combine paraPen + s() +
#     matrix I() columns in one formula, but it handles N parallel single-
#     penalty paraPen entries fine.
#       months_since_covid = pmax(0, (date_month - 2020-03-01)/30.44)
#       basis              = smoothCon(s(months_since_covid, abbrev_state,
#                                       bs = "fs", k = 4))
#       penalty            = the single fs penalty matrix (shared lambda
#                            across all 27 states)
PANDEMIC_PHASE_MODE <- "factor"
stopifnot(PANDEMIC_PHASE_MODE %in% c("factor", "smooth"))

# INCLUDE_URBAN_PANDEMIC_INTERACTION = TRUE adds two pandemic-interaction
# fixed effects to the model:
#   - urban_typology x pandemic_phase  (5 x 5 = up to 25 levels)
#   - abbrev_state   x pandemic_phase  (27 x 5 = up to 135 levels)
# Urban typology is the IBGE 2017 Tipologia Rural-Urbana classification
# (Urbano, Intermediario Adjacente, Intermediario Remoto, Rural Adjacente,
# Rural Remoto), built from population density, demographic concentration
# and accessibility to urban centres. Lookup is created by
# 02_data_processing/create_panel_data/08_assign_municipality_urban_typology.R
# and lives at {DATA_PROCESSED}/urban_typology/municipality_urban_typology_lookup.rds.
#
# Rationale: TB notification dynamics during the pandemic differed sharply
# between urban and rural settings (lockdown reach, primary-care access,
# diagnostic disruption). The state x pandemic_phase term lets each state
# carry its own pandemic trajectory; the urban_typology x pandemic_phase
# term lets dense vs. remote municipalities carry their own trajectory on
# top of state-level shifts.
#
# Set to FALSE for the simpler baseline that uses pandemic_phase as a
# scalar covariate (no interactions). Requires INCLUDE_PANDEMIC_PHASE = TRUE.
INCLUDE_URBAN_PANDEMIC_INTERACTION <- F

# When the interaction flag is on, pandemic_phase main effect is absorbed by
# both interaction factors and would be aliased. Drop it from
# ADDITIONAL_COVARS in that case.
ADDITIONAL_COVARS <- c(
    "prop_geneXpert",
    if (INCLUDE_PANDEMIC_PHASE &&
        !INCLUDE_URBAN_PANDEMIC_INTERACTION &&
        PANDEMIC_PHASE_MODE == "factor") "state_pandemic_phase"
)

# --- Biome merging (optional) ---
# Set to NULL for the original 6 biomes. Set to a named character vector to
# merge biomes into larger groups. Names = original biome names, values = new
# group names. Any biome not listed keeps its original name.
# Example: merge Pantanal+Cerrado and Pampa+Mata Atlantica into 4 groups:
BIOME_MERGE <- c(
    "Pantanal"       = "Pantanal",
    "Cerrado"        = "Cerrado + Caatinga",
    "Caatinga"       = "Cerrado + Caatinga",
    "Pampa"          = "Mata Atlântica + Pampa",
    "Mata Atlântica" = "Mata Atlântica + Pampa"
)

# BIOME_MERGE <- c(
#   "Pantanal"       = "Pantanal",
#   "Cerrado"        = "Cerrado",
#   "Caatinga"       = "Mata Atlântica + Pampa + Caatinga",
#   "Pampa"          = "Mata Atlântica + Pampa + Caatinga",
#   "Mata Atlântica" = "Mata Atlântica + Pampa + Caatinga"
# )
# Set to NULL for 6 original biomes:
# BIOME_MERGE <- NULL

# Env override (reviewer R3-5 sensitivity): BIOME_GROUPING=six fits the six
# IBGE biomes separately; default "merged4" keeps the primary four groups.
BIOME_GROUPING <- Sys.getenv("BIOME_GROUPING", "merged4")
stopifnot(BIOME_GROUPING %in% c("merged4", "six"))
if (BIOME_GROUPING == "six") BIOME_MERGE <- NULL

# Pampa-specific year fixed effects (sensitivity): Pampa municipalities all lie
# in RS and share state_year with RS's Mata Atlântica municipalities, so a
# Pampa-specific trend in TB is otherwise only absorbable by Pampa's own
# exposure lags (its exposure is ~94% pre-2013). PAMPA_YEAR_FE=TRUE adds a
# Pampa x year factor (base = first fitted Pampa year, pooled with all
# non-Pampa rows; the Pampa level itself is carried by the municipality FE).
PAMPA_YEAR_FE <- as.logical(Sys.getenv("PAMPA_YEAR_FE", "FALSE"))

# Smoke test: SMOKE_MUNI_N=<n> keeps a random n municipalities per biome and
# writes under _smoke_tests/ (NOT a production run). 0 = full panel.
SMOKE_MUNI_N <- as.integer(Sys.getenv("SMOKE_MUNI_N", "0"))

# --- Biome colors ---
# BIOME_COLORS_6 (and the BIOME_COLORS / BIOME_LEVELS aliases) are loaded
# from 00_config/biome_palette.R via init.R. The merged-4 variant is
# analysis-design-specific and stays here; it pulls per-component colours
# from BIOME_COLORS_6 so palette updates propagate automatically.
BIOME_COLORS_4 <- c(
  "Amazônia"               = unname(BIOME_COLORS_6[["Amazônia"]]),
  "Cerrado + Caatinga"     = unname(BIOME_COLORS_6[["Cerrado"]]),
  "Pantanal"               = unname(BIOME_COLORS_6[["Pantanal"]]),
  "Mata Atlântica + Pampa" = unname(BIOME_COLORS_6[["Mata Atlântica"]])
)
BIOME_COLORS <- if (is.null(BIOME_MERGE)) BIOME_COLORS_6 else BIOME_COLORS_4

# --- Per-run identification ---
basis_label <- if (USE_PENALIZED) sprintf("penalized_k%d", LAG_K) else sprintf("ns_df%d", LAG_DF)
n_biome_groups <- if (is.null(BIOME_MERGE)) 6 else length(unique(BIOME_MERGE))
merge_label <- if (is.null(BIOME_MERGE)) "" else sprintf("_merged%d", n_biome_groups)
no2_label <- if (INCLUDE_NO2) "" else "_nono2"
urb_pand_label <- if (INCLUDE_URBAN_PANDEMIC_INTERACTION) "_urbpand" else ""
pampa_label <- if (PAMPA_YEAR_FE) "_pampaYearFE" else ""
RUN_SUFFIX <- sprintf("biome_exceed%d_%s_lag%d_%d%s%s%s%s",
    THRESHOLD, basis_label, MIN_LAG, MAX_LAG, merge_label, no2_label, urb_pand_label, pampa_label)
RUN_DESCRIPTION <- if (INCLUDE_NO2) {
    sprintf(
        "Biome interaction Stage C: %s > %d x biome + climate + NO2 > %d, %s, lag %d-%d",
        POLLUTANT_TYPE, THRESHOLD, NO2_THRESHOLD, basis_label, MIN_LAG, MAX_LAG
    )
} else {
    sprintf(
        "Biome interaction Stage B (no NO2): %s > %d x biome + climate, %s, lag %d-%d",
        POLLUTANT_TYPE, THRESHOLD, basis_label, MIN_LAG, MAX_LAG
    )
}

cat("==============================================================\n")
cat(sprintf("BIOME INTERACTION: %s > %d EXCEEDANCE\n", POLLUTANT_TYPE, THRESHOLD))
cat(sprintf("Basis: %s\n", if (USE_PENALIZED) paste0("Penalized P-spline, k=", LAG_K) else paste0("Unpenalized ns, df=", LAG_DF)))
cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. OUTPUT DIRECTORY SETUP
# ==============================================================================

output_base <- file.path(PANEL_RESULTS, "biome_stratified")
if (SMOKE_MUNI_N > 0) output_base <- file.path(output_base, "_smoke_tests")

# Run-dir pandemic tag: factor mode -> "_phaseFE" (backward compatible),
# smooth mode -> "_phaseSmooth", flag off -> "_nophaseFE".
pandemic_tag <- if (!INCLUDE_PANDEMIC_PHASE) {
    FALSE  # helper expands to "_nophaseFE"
} else if (PANDEMIC_PHASE_MODE == "smooth") {
    "phaseSmooth"
} else {
    TRUE   # helper expands to "_phaseFE"
}

run_dirs <- create_run_output_dir(
    base_dir    = output_base,
    run_label   = "biome",
    suffix      = RUN_SUFFIX,
    pandemic_phase = pandemic_tag,
    description = RUN_DESCRIPTION
)
.cleanup_state <- arm_run_cleanup(run_dirs$run_dir)

write_run_readme(
    run_dir     = run_dirs$run_dir,
    script_name = "01_fit_biome.R",
    description = RUN_DESCRIPTION,
    params = list(
        "PM25_SOURCE"       = PM25_SOURCE,
        "POLLUTANT_TYPE"    = POLLUTANT_TYPE,
        "THRESHOLD"         = THRESHOLD,
        "INCLUDE_NO2"       = INCLUDE_NO2,
        "NO2_THRESHOLD"     = if (INCLUDE_NO2) NO2_THRESHOLD else "n/a (NO2 excluded)",
        "NO2_LAG_DF"        = if (INCLUDE_NO2) NO2_LAG_DF    else "n/a (NO2 excluded)",
        "NO2_LAG_K"         = if (INCLUDE_NO2) NO2_LAG_K     else "n/a (NO2 excluded)",
        "INCLUDE_PANDEMIC_PHASE"            = INCLUDE_PANDEMIC_PHASE,
        "INCLUDE_URBAN_PANDEMIC_INTERACTION" = INCLUDE_URBAN_PANDEMIC_INTERACTION,
        "USE_PENALIZED"     = USE_PENALIZED,
        "MIN_LAG"           = MIN_LAG,
        "MAX_LAG"           = MAX_LAG,
        "LAG_K"             = LAG_K,
        "SCALE_PER"         = SCALE_PER,
        "TEMP_LAG_DF"       = TEMP_LAG_DF,
        "PRECIP_LAG_DF"     = PRECIP_LAG_DF,
        "TEMP_PENALIZED"    = TEMP_PENALIZED,
        "PRECIP_PENALIZED"  = PRECIP_PENALIZED,
        "TEMP_LAG_K"        = TEMP_LAG_K,
        "PRECIP_LAG_K"      = PRECIP_LAG_K,
        "CONLEY_CUTOFF"     = CONLEY_CUTOFF,
        "VCOV_UNCONDITIONAL" = VCOV_UNCONDITIONAL,
        "NTHREADS"          = NTHREADS,
        "USE_POP_WEIGHTS"   = USE_POP_WEIGHTS,
        "CLEAN_MODE"        = CLEAN_MODE,
        "BIOME_MERGE"       = if (is.null(BIOME_MERGE)) "NULL (6 original biomes)"
                              else paste(names(BIOME_MERGE), "->", BIOME_MERGE, collapse = "; "),
        "ADDITIONAL_COVARS" = ADDITIONAL_COVARS,
        "OUTCOME_VAR"       = OUTCOME_VAR,
        "START_DATE"        = as.character(START_DATE),
        "END_DATE"          = as.character(END_DATE)
    ),
    sections = list(
        "Model structure" = c(
            "Single bam() model with biome x lag interaction",
            if (INCLUDE_NO2) {
                sprintf("%d biome-specific penalized lag blocks each for PM2.5 and NO2 (%d total)",
                        n_biome_groups, 2 * n_biome_groups)
            } else {
                sprintf("%d biome-specific penalized lag blocks for PM2.5 only (NO2 excluded)",
                        n_biome_groups)
            },
            "Biomes: Amazonia, Cerrado, Caatinga, Mata Atlantica, Pampa, Pantanal",
            sprintf("Lag basis: %s", if (USE_PENALIZED) "penalized P-spline" else "fixed ns"),
            "Fitting engine: bam(fREML) with paraPen",
            sprintf(
                "Fixed effects: code_municip, state_year, state_month%s%s",
                if (INCLUDE_URBAN_PANDEMIC_INTERACTION)
                    ", state x pandemic_phase, urban_typology x pandemic_phase (IBGE 2017)"
                else "",
                if (PAMPA_YEAR_FE) ", Pampa x year (sensitivity)" else ""
            ),
            "Outcome: total_cases ~ offset(log(population)), Poisson log-link",
            sprintf(
                "Inference vcov: JOINT Conley spatial HAC across biome blocks (cutoff %s km), Bayesian posterior bread = %s (Wood 2017 §6.10; Wood, Pya & Saefken 2016 JASA; Marra & Wood 2012 SJS for Vc)",
                if (is.null(CONLEY_CUTOFF)) "n/a" else CONLEY_CUTOFF,
                if (VCOV_UNCONDITIONAL) "Vc unconditional" else "Vp conditional"
            )
        )
    )
)

run_timestamp <- run_dirs$run_timestamp
log_path <- file.path(
    run_dirs$log_dir,
    paste0("biome_run_", run_timestamp, ".txt")
)
log_lines <- character()



# ==============================================================================
# 2. LOAD AND PREPARE DATA
# ==============================================================================

log_msg("Loading analysis data...")

analysis_data <- readRDS(file.path(
    DATA_PROCESSED, "panel_regression_data",
    REGRESSION_DATA
)) %>%
    filter(date_month >= START_DATE & date_month <= END_DATE)

if (CLEAN_MODE == "full") {
    log_msg("Applying clean_panel_data() - full sample restrictions.")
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
} else {
    log_msg("CLEAN_MODE = 'none': dropping first MAX_LAG months per muni + NA lat/lon only.")
    n_before <- nrow(analysis_data)
    analysis_df <- analysis_data %>%
        group_by(code_municip) %>%
        arrange(date_month, .by_group = TRUE) %>%
        slice(-(1:MAX_LAG)) %>%
        ungroup() %>%
        filter(!is.na(lat), !is.na(lon))
    log_msg(sprintf("  %d -> %d rows (dropped %d)",
        n_before, nrow(analysis_df), n_before - nrow(analysis_df)))
}

append_run_readme_section(run_dirs$run_dir, "Data extent (observed)",
    summarize_data_extent(analysis_df))

log_msg(sprintf("Data: %d rows x %d cols", nrow(analysis_df), ncol(analysis_df)))
log_msg(sprintf("Municipalities: %d", n_distinct(analysis_df$code_municip)))

analysis_df <- prepare_bam_factors(analysis_df)

# Optional: pandemic-phase factor covariate (controlled by INCLUDE_PANDEMIC_PHASE)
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
        log_msg(sprintf(
            "  Only %d pandemic-phase level present in [%s, %s]; dropping pandemic_phase from covariates.",
            n_phase_levels, START_DATE, END_DATE
        ))
        ADDITIONAL_COVARS <- setdiff(ADDITIONAL_COVARS, "state_pandemic_phase")
    }
}

if (INCLUDE_PANDEMIC_PHASE &&
    PANDEMIC_PHASE_MODE == "smooth" &&
    !INCLUDE_URBAN_PANDEMIC_INTERACTION) {
    analysis_df$months_since_covid <- pmax(
        0,
        as.numeric(difftime(analysis_df$date_month,
                            as.Date("2020-03-01"),
                            units = "days")) / 30.44
    )
    # bs = "fs" requires the grouping covariate to be a factor.
    analysis_df$abbrev_state <- factor(analysis_df$abbrev_state)
    log_msg(sprintf(
        "Pandemic adjustment: SMOOTH via paraPen matrix term (states=%d); basis built after climate cb",
        nlevels(analysis_df$abbrev_state)
    ))
} else if (INCLUDE_PANDEMIC_PHASE && !INCLUDE_URBAN_PANDEMIC_INTERACTION) {
    log_msg("Pandemic adjustment: FACTOR (state_pandemic_phase fixed effects)")
}

# Population weights (normalized to avoid scale issues)
pop_wts <- if (USE_POP_WEIGHTS) analysis_df$population / mean(analysis_df$population) else NULL
if (USE_POP_WEIGHTS) log_msg("Population weighting: ENABLED")

log_msg(sprintf(
    "FE levels -- municipality: %d | state-year: %d | state-month: %d",
    nlevels(analysis_df$code_municip),
    nlevels(analysis_df$state_year),
    nlevels(analysis_df$state_month)
))


# ==============================================================================
# 3. DERIVE BIOME FROM MUNICIPALITY LOOKUP
# ==============================================================================

log_msg("\n--- Mapping municipalities to biomes ---")

# Load biome lookup created by 04_assign_municipality_biomes.R
biome_lookup <- readRDS(file.path(DATA_PROCESSED, "biomes", "municipality_biome_lookup.rds"))

# Merge biome onto analysis data by code_municip.
# The lookup has columns (code_municip, biome) where biome is a character
# string like "Amazônia", "Cerrado", etc.
analysis_df <- merge(analysis_df, biome_lookup, by = "code_municip", all.x = TRUE)

# Pampa flag from the ORIGINAL biome (before any merge); the Pampa x year
# factor itself is built just before the fit, on the final fitted rows.
if (PAMPA_YEAR_FE) {
    analysis_df$is_pampa <- !is.na(analysis_df$biome) & analysis_df$biome == "Pampa"
}

# Apply biome merging if configured
if (!is.null(BIOME_MERGE)) {
    log_msg(sprintf("  Merging biomes: %d original -> %d groups",
        length(unique(biome_lookup$biome)),
        length(unique(BIOME_MERGE))))
    for (orig in names(BIOME_MERGE)) {
        analysis_df$biome[analysis_df$biome == orig] <- BIOME_MERGE[[orig]]
        log_msg(sprintf("    %s -> %s", orig, BIOME_MERGE[[orig]]))
    }
}

# Convert to ordered factor (levels depend on whether merging was applied)
biome_levels <- if (is.null(BIOME_MERGE)) {
    c("Amazônia", "Cerrado", "Caatinga", "Mata Atlântica", "Pampa", "Pantanal")
} else {
    # Preserve order: use the order of first appearance in the original level set,
    # with merged names replacing their first constituent
    orig_order <- c("Amazônia", "Cerrado", "Caatinga", "Mata Atlântica", "Pampa", "Pantanal")
    mapped <- ifelse(orig_order %in% names(BIOME_MERGE), BIOME_MERGE[orig_order], orig_order)
    unique(mapped)
}
analysis_df$biome <- factor(analysis_df$biome, levels = biome_levels)

# Drop rows where biome is NA (municipalities not in lookup)
n_na_biome <- sum(is.na(analysis_df$biome))
if (n_na_biome > 0) {
    log_msg(sprintf("  Dropping %d rows with NA biome (municipalities not in lookup)", n_na_biome))
    analysis_df <- analysis_df[!is.na(analysis_df$biome), ]
}

if (SMOKE_MUNI_N > 0) {
    set.seed(1)
    muni_biome <- unique(analysis_df[, c("code_municip", "biome")])
    keep_munis <- unlist(lapply(split(muni_biome$code_municip, muni_biome$biome), function(x) {
        x <- as.character(x)
        if (length(x) <= SMOKE_MUNI_N) x else sample(x, SMOKE_MUNI_N)
    }))
    n_before <- nrow(analysis_df)
    analysis_df <- analysis_df[as.character(analysis_df$code_municip) %in% keep_munis, ]
    analysis_df <- droplevels(analysis_df)
    log_msg(sprintf("SMOKE_MUNI_N smoke-test: %d munis/biome -> %s of %s rows (NOT a production run)",
        SMOKE_MUNI_N, format(nrow(analysis_df), big.mark = ","), format(n_before, big.mark = ",")))
}

# Log biome distribution
GROUP_LEVELS <- levels(analysis_df$biome)

biome_dist <- data.frame()
for (reg in GROUP_LEVELS) {
    n_obs <- sum(analysis_df$biome == reg, na.rm = TRUE)
    n_mun <- n_distinct(analysis_df$code_municip[analysis_df$biome == reg])
    total_pop <- sum(analysis_df$population[analysis_df$biome == reg], na.rm = TRUE)
    total_cases <- sum(analysis_df[[OUTCOME_VAR]][analysis_df$biome == reg], na.rm = TRUE)
    log_msg(sprintf(
        "  %s: %s obs, %d municipalities, pop=%s, cases=%s",
        reg, format(n_obs, big.mark = ","), n_mun, format(total_pop, big.mark = ","),
        format(total_cases, big.mark = ",")
    ))
    biome_dist <- bind_rows(biome_dist, data.frame(
        biome = reg, n_obs = n_obs, n_municip = n_mun, total_pop = total_pop,
        total_cases = total_cases,
        stringsAsFactors = FALSE
    ))
}

# Save biome distribution for plotting script
saveRDS(biome_dist, file.path(run_dirs$results_dir, "biome_distribution.rds"))


# ==============================================================================
# 3b. OPTIONAL: URBAN TYPOLOGY x PANDEMIC + STATE x PANDEMIC INTERACTIONS
# ==============================================================================
# When INCLUDE_URBAN_PANDEMIC_INTERACTION is TRUE, build two factor variables
# for entry as fixed-effect terms in the model formula:
#   - urban_typ_pandemic = urban_typology x pandemic_phase
#   - state_pandemic     = abbrev_state   x pandemic_phase
# Both are added on top of the existing code_municip + state_year + state_month
# FE structure. The pandemic_phase main effect is removed from
# ADDITIONAL_COVARS at the top of the script when this flag is on (it would
# otherwise be aliased with the interaction levels).

if (INCLUDE_URBAN_PANDEMIC_INTERACTION) {
    if (!INCLUDE_PANDEMIC_PHASE) {
        stop("INCLUDE_URBAN_PANDEMIC_INTERACTION = TRUE requires INCLUDE_PANDEMIC_PHASE = TRUE.")
    }
    if (!"pandemic_phase" %in% names(analysis_df)) {
        stop("pandemic_phase column missing — was add_pandemic_phase() called and not dropped?")
    }
    if (!"abbrev_state" %in% names(analysis_df)) {
        stop("abbrev_state column missing from analysis_df.")
    }

    log_msg("\n--- Mapping municipalities to IBGE Tipologia Rural-Urbana (2017) ---")
    typology_lookup_path <- file.path(
        DATA_PROCESSED, "urban_typology",
        "municipality_urban_typology_lookup.rds"
    )
    if (!file.exists(typology_lookup_path)) {
        stop(sprintf(
            "Urban typology lookup not found: %s\nRun code/02_data_processing/create_panel_data/08_assign_municipality_urban_typology.R first.",
            typology_lookup_path
        ))
    }
    typology_lookup <- readRDS(typology_lookup_path)

    # Merge typology onto analysis data by code_municip
    n_before <- nrow(analysis_df)
    analysis_df <- merge(
        analysis_df,
        typology_lookup[, c("code_municip", "urban_typology")],
        by = "code_municip", all.x = TRUE
    )

    n_na_typ <- sum(is.na(analysis_df$urban_typology))
    if (n_na_typ > 0) {
        log_msg(sprintf(
            "  Dropping %d rows with NA urban_typology (municipalities not in IBGE lookup)",
            n_na_typ
        ))
        analysis_df <- analysis_df[!is.na(analysis_df$urban_typology), ]
    }
    log_msg(sprintf("  Rows: %d -> %d after typology merge", n_before, nrow(analysis_df)))

    # Build the two interaction factors as plain string-derived factors so
    # bam(discrete=TRUE) treats them as ordinary categorical FE terms.
    analysis_df$urban_typ_pandemic <- factor(paste(
        as.character(analysis_df$urban_typology),
        as.character(analysis_df$pandemic_phase),
        sep = " | "
    ))
    analysis_df$state_pandemic <- factor(paste(
        as.character(analysis_df$abbrev_state),
        as.character(analysis_df$pandemic_phase),
        sep = " | "
    ))

    log_msg(sprintf(
        "  urban_typ_pandemic: %d levels  |  state_pandemic: %d levels",
        nlevels(analysis_df$urban_typ_pandemic),
        nlevels(analysis_df$state_pandemic)
    ))

    # Distribution of municipalities per typology (for the README / log)
    typ_dist <- analysis_df %>%
        group_by(urban_typology) %>%
        summarise(
            n_obs = n(),
            n_municip = n_distinct(code_municip),
            total_cases = sum(.data[[OUTCOME_VAR]], na.rm = TRUE),
            .groups = "drop"
        )
    log_msg("  Urban typology distribution:")
    for (i in seq_len(nrow(typ_dist))) {
        log_msg(sprintf(
            "    %-26s : %d municipalities, %s obs, cases=%s",
            as.character(typ_dist$urban_typology[i]),
            typ_dist$n_municip[i],
            format(typ_dist$n_obs[i], big.mark = ","),
            format(typ_dist$total_cases[i], big.mark = ",")
        ))
    }
    saveRDS(typ_dist, file.path(run_dirs$results_dir, "urban_typology_distribution.rds"))
} else {
    log_msg("\nUrban x pandemic interaction: DISABLED (INCLUDE_URBAN_PANDEMIC_INTERACTION = FALSE)")
}


# ==============================================================================
# 4. DERIVED CONFIGURATION
# ==============================================================================

EXCEED_LAG_VARS    <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo")
TEMP_LAG_VARS      <- paste0("avg_temp_mean_lag", 1:MAX_LAG, "mo")
PRECIP_LAG_VARS    <- paste0("avg_precip_mean_lag", 1:MAX_LAG, "mo")
NO2_EXCEED_LAG_VARS <- if (INCLUDE_NO2) {
    paste0("no2_exceed", NO2_THRESHOLD, "_dist_lag", 1:MAX_LAG, "mo")
} else {
    character()
}

stopifnot(all(EXCEED_LAG_VARS %in% names(analysis_df)))
stopifnot(all(TEMP_LAG_VARS %in% names(analysis_df)))
stopifnot(all(PRECIP_LAG_VARS %in% names(analysis_df)))
if (INCLUDE_NO2) {
    stopifnot(all(NO2_EXCEED_LAG_VARS %in% names(analysis_df)))
}

log_msg(sprintf(
    "Config: threshold=%d, max_lag=%d, min_lag=%d, %s, scale_per=%d",
    THRESHOLD, MAX_LAG, MIN_LAG, basis_label, SCALE_PER
))


# ==============================================================================
# 5. CREATE INTERACTION LAG BLOCKS
# ==============================================================================

log_msg("\n--- Building interaction lag blocks ---")

# ---- Subset lag variables to LAG_RANGE ----
lag_vars_pm <- EXCEED_LAG_VARS
if (!is.null(LAG_RANGE)) {
    idx <- seq_along(lag_vars_pm)
    lag_vars_pm <- lag_vars_pm[idx >= LAG_RANGE[1] & idx <= LAG_RANGE[2]]
}
n_lags <- length(lag_vars_pm)
lags <- if (!is.null(LAG_RANGE)) seq(LAG_RANGE[1], LAG_RANGE[2]) else seq_len(n_lags)

if (INCLUDE_NO2) {
    lag_vars_no2 <- NO2_EXCEED_LAG_VARS
    if (!is.null(LAG_RANGE)) {
        idx <- seq_along(lag_vars_no2)
        lag_vars_no2 <- lag_vars_no2[idx >= LAG_RANGE[1] & idx <= LAG_RANGE[2]]
    }
} else {
    lag_vars_no2 <- character()
}

# ---- Build PM2.5 basis ----
if (USE_PENALIZED) {
    log_msg(sprintf("  Basis mode: PENALIZED P-spline (k=%d)", LAG_K))
    sc_pm <- smoothCon(
        s(lags, bs = "ps", k = LAG_K),
        data = data.frame(lags = lags),
        absorb.cons = FALSE
    )
    B_pm <- sc_pm[[1]]$X
    S_pm <- sc_pm[[1]]$S[[1]]
} else {
    log_msg(sprintf("  Basis mode: UNPENALIZED ns (df=%d)", LAG_DF))
    B_pm <- splines::ns(lags, df = LAG_DF, Boundary.knots = range(lags))
    S_pm <- NULL
}

# ---- Build NO2 basis (only if NO2 is included) ----
B_no2 <- NULL
S_no2 <- NULL
Z_no2 <- NULL
if (INCLUDE_NO2) {
    if (USE_PENALIZED) {
        sc_no2 <- smoothCon(
            s(lags, bs = "ps", k = NO2_LAG_K),
            data = data.frame(lags = lags),
            absorb.cons = FALSE
        )
        B_no2 <- sc_no2[[1]]$X
        S_no2 <- sc_no2[[1]]$S[[1]]
    } else {
        B_no2 <- splines::ns(lags, df = NO2_LAG_DF, Boundary.knots = range(lags))
        S_no2 <- NULL
    }
}

log_msg(sprintf("  PM2.5 basis: %d lags x %d basis functions", nrow(B_pm), ncol(B_pm)))
if (INCLUDE_NO2) {
    log_msg(sprintf("  NO2 basis:   %d lags x %d basis functions", nrow(B_no2), ncol(B_no2)))
} else {
    log_msg("  NO2 basis:   SKIPPED (INCLUDE_NO2 = FALSE)")
}

# ---- Project raw lag matrices ----
lag_mat_pm  <- as.matrix(analysis_df[, lag_vars_pm, drop = FALSE])
Z_pm  <- lag_mat_pm %*% B_pm

if (INCLUDE_NO2) {
    lag_mat_no2 <- as.matrix(analysis_df[, lag_vars_no2, drop = FALSE])
    Z_no2 <- lag_mat_no2 %*% B_no2
}

# ---- Create group-specific blocks ----
# Explicit clean names to avoid encoding issues with accented characters
# Generate clean names from the actual GROUP_LEVELS (handles both 6 and merged)
region_clean <- tolower(gsub("[^a-zA-Z0-9]+", "_", GROUP_LEVELS))
region_clean <- gsub("_$", "", region_clean)  # trim trailing underscores

dl_pm_names  <- character()
dl_no2_names <- character()
paraPen_list <- list()

for (i in seq_along(GROUP_LEVELS)) {
    reg <- GROUP_LEVELS[i]
    reg_clean <- region_clean[i]
    indicator <- as.numeric(analysis_df$biome == reg)

    pm_name <- paste0("dl_pm_", reg_clean)
    analysis_df[[pm_name]] <- I(Z_pm * indicator)
    dl_pm_names <- c(dl_pm_names, pm_name)
    if (USE_PENALIZED) paraPen_list[[pm_name]] <- list(as.matrix(S_pm))

    if (INCLUDE_NO2) {
        no2_name <- paste0("dl_no2_", reg_clean)
        analysis_df[[no2_name]] <- I(Z_no2 * indicator)
        dl_no2_names <- c(dl_no2_names, no2_name)
        if (USE_PENALIZED) paraPen_list[[no2_name]] <- list(as.matrix(S_no2))
        log_msg(sprintf("  Created %s and %s", pm_name, no2_name))
    } else {
        log_msg(sprintf("  Created %s", pm_name))
    }
}

if (USE_PENALIZED) {
    log_msg(sprintf("  Total penalized blocks: %d", length(paraPen_list)))
} else {
    log_msg(sprintf("  Total unpenalized blocks: %d (%d + %d)",
        length(dl_pm_names) + length(dl_no2_names),
        length(dl_pm_names), length(dl_no2_names)
    ))
}


# ==============================================================================
# 6. BUILD CLIMATE CROSS-BASES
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

# When climate is penalized, the matrix-term name (e.g. "temp_cb") goes
# into the formula RHS and a penalty matrix joins paraPen_list; when
# unpenalized, the expanded cb_b1...cb_bk scalar columns go in directly.
if (TEMP_PENALIZED)   paraPen_list$temp_cb   <- list(as.matrix(cb_temp$penalty_S))
if (PRECIP_PENALIZED) paraPen_list$precip_cb <- list(as.matrix(cb_precip$penalty_S))

# Smooth pandemic adjustment: build a state-specific P-spline manually so the
# whole thing is one matrix column + one penalty matrix. The mgcv "fs" basis
# (which we'd use in a one-liner s() call) returns two penalty matrices —
# wiggliness + null-space shrinkage — and bam's paraPen takes only one. We
# replicate the spirit of fs without the null-space penalty:
#   * marginal basis: P-spline on months_since_covid, absorb.cons = TRUE
#     (no per-state intercept; state_year FE handles those)
#   * tensor with state indicators -> n_states copies of the marginal basis
#   * penalty: block_diag(S_marg, n_states times) -> one matrix, single lambda
#     -> per-state wiggliness penalized with shared smoothness across states.
sp_smooth_construct <- NULL
if (INCLUDE_PANDEMIC_PHASE &&
    PANDEMIC_PHASE_MODE == "smooth" &&
    !INCLUDE_URBAN_PANDEMIC_INTERACTION) {
    sc_marg <- mgcv::smoothCon(
        s(months_since_covid, bs = "ps", k = 4),
        data = analysis_df,
        absorb.cons = TRUE
    )[[1]]
    B_marg <- sc_marg$X
    S_marg <- sc_marg$S[[1]]
    sp_state_levels <- levels(analysis_df$abbrev_state)
    n_states        <- length(sp_state_levels)
    n_basis         <- ncol(B_marg)

    X_full <- matrix(0, nrow = nrow(analysis_df), ncol = n_states * n_basis)
    for (i in seq_along(sp_state_levels)) {
        ind  <- as.numeric(analysis_df$abbrev_state == sp_state_levels[i])
        cols <- ((i - 1) * n_basis + 1):(i * n_basis)
        X_full[, cols] <- B_marg * ind
    }
    S_full <- kronecker(diag(n_states), as.matrix(S_marg))

    analysis_df$state_pandemic_smooth  <- I(X_full)
    paraPen_list$state_pandemic_smooth <- list(S_full)

    # Stash lean construct for diagnostics. Drop X from sc_marg (rebuilt via
    # PredictMat on a new grid); keep knots, constraint matrix, etc.
    sc_marg$X <- NULL
    sp_smooth_construct <- list(
        marg_construct = sc_marg,
        state_levels   = sp_state_levels,
        n_basis        = n_basis
    )

    log_msg(sprintf(
        "  state-pandemic smooth: %d basis cols (%d states x %d marginal P-spline, k=4 absorb.cons), 1 penalty",
        ncol(X_full), n_states, n_basis
    ))
}


# ==============================================================================
# 7. FIT INTERACTION MODEL
# ==============================================================================

log_msg("\n============================================================")
log_msg(sprintf("FITTING INTERACTION MODEL: PM2.5 x biome%s (%s)",
    if (INCLUDE_NO2) " + NO2 x biome" else " (no NO2)",
    if (USE_PENALIZED) "penalized" else "unpenalized"
))
log_msg("============================================================")

fe_terms <- c("code_municip", "state_year", "state_month")
if (INCLUDE_URBAN_PANDEMIC_INTERACTION) {
    fe_terms <- c(fe_terms, "state_pandemic", "urban_typ_pandemic")
    log_msg(sprintf(
        "  FE additions: state_pandemic (%d lvls), urban_typ_pandemic (%d lvls)",
        nlevels(analysis_df$state_pandemic),
        nlevels(analysis_df$urban_typ_pandemic)
    ))
}
if (PAMPA_YEAR_FE) {
    # Base = first fitted Pampa year, pooled with all non-Pampa rows, so the
    # Pampa x year dummies are not collinear with the Pampa municipality FE.
    # Rows with incomplete lag history (the warm-up months) are dropped by
    # bam's na.omit, so the base must be the first year that is actually fitted.
    .yr <- as.integer(format(as.Date(analysis_df$date_month), "%Y"))
    .fitted <- rowSums(is.na(Z_pm)) == 0 &
        !is.na(analysis_df[[OUTCOME_VAR]]) & !is.na(analysis_df$population)
    .base_yr <- min(.yr[analysis_df$is_pampa & .fitted])
    analysis_df$pampa_year <- ifelse(analysis_df$is_pampa & .yr != .base_yr,
                                     paste0("pampa_", .yr), "base")
    analysis_df$pampa_year <- factor(analysis_df$pampa_year,
        levels = c("base", sort(setdiff(unique(analysis_df$pampa_year), "base"))))
    fe_terms <- c(fe_terms, "pampa_year")
    log_msg(sprintf(
        "  FE additions: pampa_year (%d Pampa municipalities, %d year levels; base year %d pooled with non-Pampa rows)",
        length(unique(analysis_df$code_municip[analysis_df$is_pampa])),
        nlevels(analysis_df$pampa_year) - 1, .base_yr))
}
climate_covars <- c(
    if (TEMP_PENALIZED)   "temp_cb"   else cb_temp$cb_names,
    if (PRECIP_PENALIZED) "precip_cb" else cb_precip$cb_names,
    ADDITIONAL_COVARS
)

# State-pandemic smooth (when active) is just another matrix column with a
# paraPen entry; it sits in the RHS alongside temp_cb / precip_cb / dl_pm_*.
sp_smooth_term <- if (!is.null(sp_smooth_construct)) "state_pandemic_smooth" else character()

rhs_parts <- c(
    paste0("0 + ", paste(dl_pm_names, collapse = " + ")),
    if (INCLUDE_NO2) paste(dl_no2_names, collapse = " + ") else NULL,
    "biome",
    climate_covars,
    sp_smooth_term,
    fe_terms
)
rhs <- paste(rhs_parts, collapse = " + ")
fml <- as.formula(sprintf("%s ~ %s + offset(log(population))", OUTCOME_VAR, rhs))

if (USE_PENALIZED) {
    log_msg(sprintf(
        "  Penalized blocks: %d (%s)",
        length(paraPen_list), paste(names(paraPen_list), collapse = ", ")
    ))
}

log_msg("\nFitting bam(fREML, discrete = TRUE) model...")
t0 <- Sys.time()
bam_args <- list(
    formula = fml,
    data = analysis_df,
    family = poisson(link = "log"),
    method = "fREML",
    discrete = TRUE,
    nthreads = NTHREADS,
    drop.unused.levels = TRUE,
    control = gam.control(trace = TRUE)
)
# Attach paraPen whenever there's at least one penalty matrix — supports
# climate-only penalization when USE_PENALIZED=FALSE, and carries the smooth
# pandemic adjustment when PANDEMIC_PHASE_MODE = "smooth".
if (length(paraPen_list) > 0) bam_args$paraPen <- paraPen_list
if (!is.null(pop_wts)) bam_args$weights <- pop_wts

model <- do.call(bam, bam_args)

# Stash the smooth construct so diagnostics can rebuild the prediction design
# matrix. abbrev_state enters the formula only inside the I() matrix term, so
# mgcv does not register it in model$xlevels — the construct holds its own
# copy of the state levels and the marginal P-spline construct.
if (!is.null(sp_smooth_construct)) {
    attr(model, "sp_smooth_construct") <- sp_smooth_construct
}
elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
attr(model, "elapsed_min") <- elapsed
attr(model, "basis_mode") <- if (USE_PENALIZED) "penalized_ps" else "unpenalized_ns"

log_msg(sprintf("Model fitted in %.1f minutes", elapsed))
log_msg(sprintf(
    "  AIC: %.1f | Deviance explained: %.1f%%",
    AIC(model), summary(model)$dev.expl * 100
))

# ---- FE rank diagnostics --------------------------------------------------
# Report nominal vs effective number of estimated coefficients for each
# parametric FE. mgcv drops empty factor levels (drop.unused.levels = TRUE)
# and perfectly-aliased columns appear as NA in coef(model). The reviewer
# flagged that state_pandemic has nominal 27 x 5 = 135 levels but is
# largely collinear with state_year outside the three split years
# (2020/2021/2022); effective added rank should be ~80, not 135.
.coef_nm <- names(coef(model))
.coef_na <- is.na(coef(model))
fe_rank_summary <- function(prefix, nominal_levels) {
    matched <- which(grepl(paste0("^", prefix), .coef_nm))
    n_total <- length(matched)
    n_eff   <- sum(!.coef_na[matched])
    log_msg(sprintf(
        "  FE rank -- %-22s : nominal levels=%d, columns in design=%d, non-NA coefs=%d",
        prefix, nominal_levels, n_total, n_eff
    ))
}
log_msg("Parametric FE rank (effective vs nominal):")
fe_rank_summary("code_municip", nlevels(analysis_df$code_municip))
fe_rank_summary("state_year",   nlevels(analysis_df$state_year))
fe_rank_summary("state_month",  nlevels(analysis_df$state_month))
if (PAMPA_YEAR_FE) fe_rank_summary("pampa_year", nlevels(analysis_df$pampa_year))
if (INCLUDE_URBAN_PANDEMIC_INTERACTION) {
    fe_rank_summary("state_pandemic",     nlevels(analysis_df$state_pandemic))
    fe_rank_summary("urban_typ_pandemic", nlevels(analysis_df$urban_typ_pandemic))
}
log_msg(sprintf(
    "  Total coefs in model: %d | non-NA: %d | dropped (NA, aliased): %d",
    length(.coef_nm), sum(!.coef_na), sum(.coef_na)
))


# ==============================================================================
# 8. CONLEY SPATIAL HAC VCOV — JOINT OVER ALL BIOME BLOCKS
# ==============================================================================
# Per-block Conley sandwiches assume zero cross-block spatial covariance,
# which would be wrong for biomes that share borders, weather systems, and
# fire-season smoke transport (e.g. Pantanal x Cerrado). vcov_conley_bam()
# already supports a vector dl_prefix: it stacks all matched design columns
# into one X_dl, computes scores S = X_dl * raw_resid, aggregates by unique
# (lat, lon), applies the haversine kernel ONCE on the full stack, and
# returns one (sum_i k_i)^2 sandwich whose off-diagonal blocks are the
# cross-block spatial covariances the omnibus test needs.
#
# Bread = Bayesian posterior vcov(model). For penalized bam() the
# frequentist Hessian inverse is unstable on penalized terms; the Bayesian
# posterior is the calibrated frequentist alternative under penalization.
# Supplement citations:
#   - Conley (1999, J Econometrics 92(1):1-45,
#     https://doi.org/10.1016/S0304-4076(98)00084-0) — spatial HAC meat.
#   - Marra & Wood (2012, Scand J Stat 39(1):53-74,
#     https://doi.org/10.1111/j.1467-9469.2011.00760.x) — primary anchor
#     for using the Bayesian posterior as a frequentist covariance under
#     penalization (across-the-function coverage).
#   - Wood, Pya & Saefken (2016, JASA 111(516):1548-1563,
#     https://doi.org/10.1080/01621459.2016.1180986) — secondary.
#   - Wood (2017) Generalized Additive Models, §6.10 — textbook secondary.
# The bread × meat combination on a penalized GAM is a project-level
# construction: cite by analogy with Marra & Wood; there is no canonical
# published derivation of "Conley meat × Bayesian bread on a penalized GAM."

V_conley_pm  <- NULL
V_conley_no2 <- NULL

if (!is.null(CONLEY_CUTOFF)) {
    log_msg(sprintf(
        "\n--- Computing JOINT Conley spatial HAC vcov: PM2.5 across biomes (bread = %s) ---",
        if (VCOV_UNCONDITIONAL) "Vc unconditional" else "Vp conditional"
    ))
    V_conley_pm <- vcov_conley_bam(
        model         = model,
        data          = analysis_df,
        cutoff        = CONLEY_CUTOFF,
        dl_prefix     = dl_pm_names,
        lat           = "lat",
        lon           = "lon",
        unconditional = VCOV_UNCONDITIONAL,
        verbose       = TRUE
    )

    if (INCLUDE_NO2) {
        log_msg("\n--- Computing JOINT Conley spatial HAC vcov: NO2 across biomes ---")
        V_conley_no2 <- vcov_conley_bam(
            model         = model,
            data          = analysis_df,
            cutoff        = CONLEY_CUTOFF,
            dl_prefix     = dl_no2_names,
            lat           = "lat",
            lon           = "lon",
            unconditional = VCOV_UNCONDITIONAL,
            verbose       = TRUE
        )
    }

    # ---- Sanity check: cross-biome blocks must be non-trivially non-zero --
    # If they came out near-zero, the kernel construction or the score
    # aggregation is broken. Per-block diagonal magnitudes set the scale.
    diag_off_block_summary <- function(V, prefixes, label) {
        coef_nm <- attr(V, "dl_names")
        biome_of <- vapply(coef_nm, function(nm) {
            for (i in seq_along(prefixes)) {
                if (startsWith(nm, prefixes[i])) return(i)
            }
            NA_integer_
        }, integer(1))
        absV <- abs(V)
        log_msg(sprintf("  %s — mean |V| per block (diagonal vs cross-biome):",
                        label))
        for (i in seq_along(prefixes)) {
            idx_i   <- which(biome_of == i)
            idx_off <- which(biome_of != i)
            d_norm  <- mean(absV[idx_i, idx_i])
            o_norm  <- if (length(idx_off)) mean(absV[idx_i, idx_off]) else NA_real_
            log_msg(sprintf(
                "    %-22s diag=%.3e  off=%.3e  ratio=%.3f",
                GROUP_LEVELS[i], d_norm, o_norm, o_norm / d_norm
            ))
        }
    }
    diag_off_block_summary(V_conley_pm, dl_pm_names, "PM2.5 joint Conley")
    if (INCLUDE_NO2) {
        diag_off_block_summary(V_conley_no2, dl_no2_names, "NO2 joint Conley")
    }

    attr(model, "vcov_type") <- sprintf(
        "Conley spatial HAC, JOINT across biome blocks (cutoff = %g km, bread = %s)",
        CONLEY_CUTOFF,
        if (VCOV_UNCONDITIONAL) "Vc unconditional" else "Vp conditional"
    )
} else {
    attr(model, "vcov_type") <- sprintf(
        "bam default (Bayesian posterior, %s)",
        if (VCOV_UNCONDITIONAL) "Vc unconditional" else "Vp conditional"
    )
}

# Backward-compat alias: extract_lag_response_bam() slices the supplied
# vcov_override by coefficient name, so the same JOINT matrix serves all
# six per-biome extractions. The list is kept for fit_metadata.rds
# consumers but now stores the two joint matrices, not 6+6 per-block ones.
conley_vcovs <- list(pm25 = V_conley_pm, no2 = V_conley_no2)


# ==============================================================================
# 9. EXTRACT LAG-RESPONSE CURVES PER BIOME
# ==============================================================================

log_msg("\n--- Extracting lag-response curves ---")

all_lag_curves_pm  <- list()
all_lag_curves_no2 <- list()
cumulative_summary <- data.frame()

for (i in seq_along(GROUP_LEVELS)) {
    reg <- GROUP_LEVELS[i]
    reg_clean <- region_clean[i]
    pm_prefix  <- paste0("dl_pm_", reg_clean)
    no2_prefix <- paste0("dl_no2_", reg_clean)

    # PM2.5 lag-response. Pass the JOINT Conley matrix; the function slices
    # vcov_override[gamma_names, gamma_names] by name, so each biome receives
    # its own (k_pm)x(k_pm) diagonal block of the joint sandwich, which
    # already incorporates cross-biome propagation through the joint bread.
    lag_curve_pm <- extract_lag_response_bam(
        model         = model,
        lag_basis     = B_pm,
        dl_prefix     = pm_prefix,
        lag_positions = lags,
        scale_per     = SCALE_PER,
        vcov_override = V_conley_pm
    )
    cum_pm <- attr(lag_curve_pm, "cumulative")
    log_msg(sprintf(
        "  %s -- PM2.5 cumulative (per %d days >%d): %.3f%% [%.3f, %.3f]",
        reg, SCALE_PER, THRESHOLD,
        cum_pm$pct_change, cum_pm$pct_change_lower, cum_pm$pct_change_upper
    ))

    # NO2 lag-response (skipped when NO2 is excluded)
    lag_curve_no2 <- NULL
    cum_no2 <- NULL
    edf_no2 <- NA_real_
    if (INCLUDE_NO2) {
        lag_curve_no2 <- extract_lag_response_bam(
            model         = model,
            lag_basis     = B_no2,
            dl_prefix     = no2_prefix,
            lag_positions = lags,
            scale_per     = SCALE_PER,
            vcov_override = V_conley_no2
        )
        cum_no2 <- attr(lag_curve_no2, "cumulative")
        log_msg(sprintf(
            "  %s -- NO2>%d cumulative (per %d days): %.3f%% [%.3f, %.3f]",
            reg, NO2_THRESHOLD, SCALE_PER,
            cum_no2$pct_change, cum_no2$pct_change_lower, cum_no2$pct_change_upper
        ))
        edf_no2 <- sum(model$edf[grepl(no2_prefix, names(coef(model)))])
    }

    # Store
    all_lag_curves_pm[[reg]]  <- lag_curve_pm %>% mutate(group = reg)
    if (INCLUDE_NO2) {
        all_lag_curves_no2[[reg]] <- lag_curve_no2 %>% mutate(group = reg)
    }

    n_grp <- sum(analysis_df$biome == reg, na.rm = TRUE)
    n_mun <- n_distinct(analysis_df$code_municip[analysis_df$biome == reg])

    # Effective df per block (sum of edf for coefficients matching the prefix)
    edf_pm  <- sum(model$edf[grepl(pm_prefix, names(coef(model)))])
    if (INCLUDE_NO2) {
        log_msg(sprintf("  %s -- edf: PM2.5=%.1f/%d, NO2=%.1f/%d",
            reg, edf_pm, ncol(B_pm), edf_no2, ncol(B_no2)))
    } else {
        log_msg(sprintf("  %s -- edf: PM2.5=%.1f/%d", reg, edf_pm, ncol(B_pm)))
    }

    cumulative_summary <- bind_rows(cumulative_summary, data.frame(
        group = reg,
        pollutant = "PM2.5",
        pct_change = cum_pm$pct_change,
        pct_change_lower = cum_pm$pct_change_lower,
        pct_change_upper = cum_pm$pct_change_upper,
        rr = cum_pm$rr, rr_lower = cum_pm$rr_lower, rr_upper = cum_pm$rr_upper,
        beta = cum_pm$beta, se = cum_pm$se,
        n_obs = n_grp, n_municip = n_mun,
        edf = edf_pm, basis_dim = ncol(B_pm),
        stringsAsFactors = FALSE
    ))
    if (INCLUDE_NO2) {
        cumulative_summary <- bind_rows(cumulative_summary, data.frame(
            group = reg,
            pollutant = sprintf("NO2>%d", NO2_THRESHOLD),
            pct_change = cum_no2$pct_change,
            pct_change_lower = cum_no2$pct_change_lower,
            pct_change_upper = cum_no2$pct_change_upper,
            rr = cum_no2$rr, rr_lower = cum_no2$rr_lower, rr_upper = cum_no2$rr_upper,
            beta = cum_no2$beta, se = cum_no2$se,
            n_obs = n_grp, n_municip = n_mun,
            edf = edf_no2, basis_dim = ncol(B_no2),
            stringsAsFactors = FALSE
        ))
    }

    # --- Save per-biome results ---
    saveRDS(lag_curve_pm, file.path(run_dirs$results_dir, paste0("lag_response_pm25_", reg_clean, ".rds")))
    if (INCLUDE_NO2) {
        saveRDS(lag_curve_no2, file.path(run_dirs$results_dir, paste0("lag_response_no2_", reg_clean, ".rds")))
    }
}


# ==============================================================================
# 10. SAVE MODEL AND CUMULATIVE SUMMARY
# ==============================================================================

saveRDS(slim_bam_model(model), file.path(run_dirs$models_dir, "interaction_model.rds"))

# --- Climate (temperature + precipitation) lag-response ---
extract_and_plot_climate_lag_response(
    model            = model,
    cb_temp          = cb_temp,
    cb_precip        = cb_precip,
    scale_per_temp   = SCALE_PER_TEMP,
    scale_per_precip = SCALE_PER_PRECIP,
    stage_label      = "interaction",
    title_suffix     = " - biome",
    results_dir      = run_dirs$results_dir,
    plots_dir        = run_dirs$plots_dir,
    file_suffix      = "interaction"
)
saveRDS(cumulative_summary, file.path(run_dirs$results_dir, "cumulative_effects.rds"))
# Save lag bases for the plotting script. B_no2 and NO2_THRESHOLD are NULL
# when INCLUDE_NO2 = FALSE so downstream code can detect the no-NO2 case.
saveRDS(list(
    B_pm = B_pm, B_no2 = B_no2,
    lags = lags, region_clean = region_clean,
    GROUP_LEVELS = GROUP_LEVELS,
    SCALE_PER = SCALE_PER, THRESHOLD = THRESHOLD,
    INCLUDE_NO2 = INCLUDE_NO2,
    NO2_THRESHOLD = if (INCLUDE_NO2) NO2_THRESHOLD else NULL,
    USE_PENALIZED = USE_PENALIZED,
    LAG_DF = LAG_DF, LAG_K = LAG_K,
    MIN_LAG = MIN_LAG, MAX_LAG = MAX_LAG,
    BIOME_MERGE = BIOME_MERGE,
    POLLUTANT_TYPE = POLLUTANT_TYPE,
    TYPE_CLEAN = TYPE_CLEAN,
    PM25_SOURCE = PM25_SOURCE,
    REGRESSION_DATA = REGRESSION_DATA,
    conley_vcovs = conley_vcovs
), file.path(run_dirs$results_dir, "fit_metadata.rds"))

log_msg("\n--- Cumulative effects summary ---")
print(cumulative_summary)


# ==============================================================================
# 11. OMNIBUS INTERACTION TEST: HETEROGENEITY ACROSS BIOMES (PM2.5)
# ==============================================================================

log_msg("\n--- Omnibus interaction test: PM2.5 effect heterogeneity across biomes ---")

# Wald test: H0 = cumulative PM2.5 effect is equal across all 6 biomes
# We test 5 contrasts (each biome vs. the reference, Amazonia) jointly.
#
# The test is performed on the log-scale (linear predictor), where the
# normal approximation for the Wald statistic holds. The cumulative log-RR
# for biome i is: theta_i = w' gamma_i, where w = colSums(B_pm) maps
# the basis coefficients to the cumulative effect for a 1-unit increase in
# high-exposure days. SCALE_PER is applied only for display, not in the test.
w_pm <- colSums(B_pm)

# Get coefficient indices for each biome's PM2.5 block
all_coefs <- names(coef(model))
region_idx <- list()
region_cum_log <- numeric()  # cumulative on log-RR scale (per 1 exceedance day)
for (i in seq_along(GROUP_LEVELS)) {
    reg_clean_i <- region_clean[i]
    pm_prefix_i <- paste0("dl_pm_", reg_clean_i)
    idx_i <- which(grepl(pm_prefix_i, all_coefs))
    region_idx[[i]] <- idx_i
    gamma_i <- coef(model)[idx_i]
    region_cum_log[i] <- sum(w_pm * gamma_i)
}

# Use reference biome = first (Amazonia)
ref <- 1
n_contrasts <- length(GROUP_LEVELS) - 1

# Build contrast matrix on log-scale (each row: theta_j - theta_ref).
# Substitute the JOINT Conley sandwich into the cb-block of V_full so the
# Wald, Cochran Q, and DL within-stratum variances all inherit clustering
# through the same L V L' projection used by per-biome cumulative SEs.
# Critical: this is NOT a block-diagonal substitution — V_conley_pm carries
# the cross-biome off-diagonal spatial covariances, exactly the terms a
# block-diagonal would zero out. Without those, the omnibus would assume
# Pantanal and Cerrado are spatially independent, defeating the purpose.
V_full <- vcov(model, unconditional = VCOV_UNCONDITIONAL)
if (!is.null(V_conley_pm)) {
    pm_coef_in_full <- attr(V_conley_pm, "dl_names")
    joint_idx_pm    <- match(pm_coef_in_full, names(coef(model)))
    if (any(is.na(joint_idx_pm))) {
        stop("V_conley_pm names do not align with coef(model) names.")
    }
    V_full[joint_idx_pm, joint_idx_pm] <- V_conley_pm
    log_msg(sprintf(
        "  Inference: V_full[cb_block] replaced with JOINT Conley HAC (%d x %d, cutoff %g km)",
        length(joint_idx_pm), length(joint_idx_pm), CONLEY_CUTOFF
    ))
}
contrast_diffs <- numeric(n_contrasts)
L_mat <- matrix(0, nrow = n_contrasts, ncol = length(coef(model)))

for (j in seq_len(n_contrasts)) {
    comp <- j + 1
    L_mat[j, region_idx[[comp]]] <- w_pm
    L_mat[j, region_idx[[ref]]]  <- -w_pm
    contrast_diffs[j] <- region_cum_log[comp] - region_cum_log[ref]
}

# Safety: L V L' is identical to L_cb V_J L_cb' iff L is zero outside the cb
# subspace. If a future contrast ever touches a non-cb coefficient (a biome
# main effect, climate, ADDITIONAL_COVARS), the resulting SE would silently
# mix Bayesian-bread and Conley-bread variance — a quiet inference bug.
if (!is.null(V_conley_pm)) {
    stopifnot(all(L_mat[, -joint_idx_pm] == 0))
}

V_contrast <- L_mat %*% V_full %*% t(L_mat)
chi2_stat <- as.numeric(t(contrast_diffs) %*% solve(V_contrast) %*% contrast_diffs)
p_val_omnibus <- pchisq(chi2_stat, df = n_contrasts, lower.tail = FALSE)

# ---- DerSimonian-Laird heterogeneity (tau^2, I^2, Cochran Q) -----------
# Treat each biome's cumulative log-RR (per 1 high-exposure day) as a stratum-
# level effect estimate theta_i with within-stratum variance v_i = w' V_ii w.
# Cross-biome covariance is ignored here (standard meta-analytic assumption);
# the omnibus Wald above does account for it via L V L'.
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
    if (is.na(p))      return("NA")
    if (p < 1e-4)      return("< 0.0001")
    sprintf("%.4f", p)
}

log_msg(sprintf(
    "  Omnibus Wald chi2(%d) = %.3f | p = %s",
    n_contrasts, chi2_stat, .fmt_p(p_val_omnibus)
))
log_msg(sprintf(
    "  Cochran Q(%d) = %.3f | p = %s",
    df_Q, Q_stat, .fmt_p(p_Q)
))
log_msg(sprintf(
    "  tau^2 (DL, log-RR^2 per day) = %.4g | tau (log-RR per %d days) = %.4g | I^2 = %.1f%%",
    tau2_DL, SCALE_PER, sqrt(tau2_DL) * SCALE_PER, I2
))
if (p_val_omnibus < 0.05) {
    log_msg("  => Significant heterogeneity in cumulative PM2.5 effect across biomes")
} else {
    log_msg("  => No significant heterogeneity at alpha = 0.05")
}

# Log per-biome cumulative effects (scaled for display)
for (i in seq_along(GROUP_LEVELS)) {
    log_msg(sprintf(
        "  %s: cumulative %.3f%% per %d high-exposure days",
        GROUP_LEVELS[i], (exp(region_cum_log[i] * SCALE_PER) - 1) * 100, SCALE_PER
    ))
}

interaction_test <- data.frame(
    test = "omnibus_chi2",
    reference_region = GROUP_LEVELS[ref],
    df = n_contrasts,
    chi2_stat = chi2_stat,
    p_value = p_val_omnibus,
    Q_stat = Q_stat,
    Q_df = df_Q,
    Q_p_value = p_Q,
    tau2_DL = tau2_DL,
    I2 = I2,
    stringsAsFactors = FALSE
)
saveRDS(interaction_test, file.path(run_dirs$results_dir, "interaction_test_pm25.rds"))


# ==============================================================================
# 12. MODEL DIAGNOSTICS
# ==============================================================================

log_msg("\n--- Model diagnostics ---")

log_msg(sprintf(
    "\nModel -- AIC: %.1f | Deviance explained: %.1f%% | Elapsed: %.1f min",
    AIC(model), summary(model)$dev.expl * 100, elapsed
))

for (i in seq_along(GROUP_LEVELS)) {
    reg <- GROUP_LEVELS[i]
    lc_pm <- all_lag_curves_pm[[reg]]
    log_msg(sprintf("\nPM2.5 lag-specific effects (%s):", reg))
    lc_pm %>%
        mutate(sig = ifelse(pct_change_lower > 0 | pct_change_upper < 0, "*", " ")) %>%
        select(lag, pct_change, pct_change_lower, pct_change_upper, rr, sig) %>%
        print(digits = 4)

    if (INCLUDE_NO2) {
        lc_no2 <- all_lag_curves_no2[[reg]]
        log_msg(sprintf("NO2>%d lag-specific effects (%s):", NO2_THRESHOLD, reg))
        lc_no2 %>%
            mutate(sig = ifelse(pct_change_lower > 0 | pct_change_upper < 0, "*", " ")) %>%
            select(lag, pct_change, pct_change_lower, pct_change_upper, rr, sig) %>%
            print(digits = 4)
    }
}


# ==============================================================================
# 13. WRITE LOG
# ==============================================================================

log_msg(sprintf("\nRun completed: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

log_lines <- c(
    log_lines, "",
    strrep("=", 60), "SUMMARY", strrep("=", 60),
    "",
    "--- USER CONFIGURATION ---",
    sprintf("  PM2.5 source:          %s", PM25_SOURCE),
    sprintf("  Pollutant:             %s", POLLUTANT_TYPE),
    sprintf("  PM2.5 threshold:       %d", THRESHOLD),
    sprintf("  Include NO2:           %s", if (INCLUDE_NO2) "YES" else "NO"),
    sprintf("  NO2 threshold:         %s",
            if (INCLUDE_NO2) as.character(NO2_THRESHOLD) else "n/a (NO2 excluded)"),
    sprintf("  Lag range:             %d-%d months", MIN_LAG, MAX_LAG),
    sprintf("  Basis mode:            %s", if (USE_PENALIZED) paste0("Penalized P-spline, k=", LAG_K) else paste0("Unpenalized ns, df=", LAG_DF)),
    sprintf("  Scale per:             %d high-exposure days", SCALE_PER),
    sprintf("  Threads:               %d", NTHREADS),
    sprintf("  Conley cutoff:         %s", if (is.null(CONLEY_CUTOFF)) "NULL (bam default)" else paste0(CONLEY_CUTOFF, " km")),
    sprintf("  Posterior vcov bread:  %s", if (VCOV_UNCONDITIONAL) "Vc (unconditional, Marra & Wood 2012)" else "Vp (conditional)"),
    sprintf("  Population weights:    %s", if (USE_POP_WEIGHTS) "YES" else "NO"),
    sprintf("  Pandemic phase:        %s", if (INCLUDE_PANDEMIC_PHASE) "YES" else "NO"),
    sprintf("  Urban x pandemic FE:   %s",
            if (INCLUDE_URBAN_PANDEMIC_INTERACTION)
                "YES (urban_typology x pandemic_phase + state x pandemic_phase)"
            else "NO (pandemic_phase as scalar covariate only)"),
    sprintf("  Additional covariates: %s", paste(ADDITIONAL_COVARS, collapse = ", ")),
    "",
    "--- BIOME DISTRIBUTION ---",
    sprintf("  Biomes: %s", paste(GROUP_LEVELS, collapse = ", "))
)

for (i in seq_len(nrow(biome_dist))) {
    row <- biome_dist[i, ]
    log_lines <- c(log_lines, sprintf(
        "  %s: %d municipalities, %s obs, pop=%s",
        row$biome, row$n_municip,
        format(row$n_obs, big.mark = ","),
        format(row$total_pop, big.mark = ",")
    ))
}

log_lines <- c(log_lines, "",
    "--- MODEL RESULTS ---",
    sprintf("  Model type: Biome interaction (6 biomes)"),
    sprintf(
        "  AIC: %.1f | Deviance explained: %.1f%%",
        AIC(model), summary(model)$dev.expl * 100
    ),
    sprintf("  Omnibus interaction test: chi2(%d)=%.3f, p=%.4f",
        n_contrasts, chi2_stat, p_val_omnibus
    ),
    ""
)

for (i in seq_len(nrow(cumulative_summary))) {
    row <- cumulative_summary[i, ]
    log_lines <- c(log_lines, sprintf(
        "  %s / %s: %.3f%% [%.3f, %.3f] | n=%s | municip=%d",
        row$group, row$pollutant,
        row$pct_change, row$pct_change_lower, row$pct_change_upper,
        format(row$n_obs, big.mark = ","), row$n_municip
    ))
}

log_lines <- c(
    log_lines, "",
    "Files saved:",
    paste0("  ", list.files(run_dirs$run_dir, recursive = TRUE))
)

writeLines(log_lines, log_path)

cat("\n==============================================================\n")
cat("DONE. Run ID:", run_dirs$run_id, "\n")
cat("Outputs:", run_dirs$run_dir, "\n")
cat("Log:", log_path, "\n")
cat("==============================================================\n")
disarm_run_cleanup(.cleanup_state)
