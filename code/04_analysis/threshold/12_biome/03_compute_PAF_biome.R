# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Compute PAF for the biome interaction model
# ------------------------------------------------------------------------------
# Description:
# Loads the biome interaction model fitted by 01_fit_biome.R and computes the
# population attributable fraction (PAF) of TB incidence due to PM2.5
# exceedance days. Adapts the G-computation framework of Gasparrini & Leone
# (2014, BMC Med Res Methodol 14:55) to a model with separate PM2.5 lag
# blocks per biome (`dl_pm_<biome>`).
#
# Per-biome PAF is computed by restricting data to rows in that biome and
# calling attributable_paf_bam() with dl_prefix = "dl_pm_<biome_clean>" and
# the shared P-spline basis B_pm. National PAF is aggregated by summing per-
# biome AN draws (this matches the per-block Conley variance setup, which
# already assumes between-block independence).
#
# Run order:
#   1. 01_fit_biome.R        (produces interaction_model.rds + fit_metadata.rds)
#   2. This script
#
# Outputs (saved alongside the model run):
#   {RUN_DIR}/results/
#     paf_by_biome.rds / .csv          - one row per fitted (possibly merged) group
#     paf_by_biome_original.rds / .csv - one row per ORIGINAL (un-merged) biome,
#                                        applying the merged group's coefficient
#                                        block. sum AN_orig within group == AN_group.
#     paf_global.rds   / .csv
#   {RUN_DIR}/plots/   (PNG only to save disk)
#     paf_by_biome.png             - forest plot (fitted groups)
#     paf_by_biome_an.png          - attributable cases bar chart (fitted groups)
#     paf_biome_map_{paf,paf_exposed,an}.png - biome choropleths at the original-
#                                              biome level (caption notes merging)
#     paf_by_biome_rate_per_100k.png - attributable cases per 100k person-years,
#                                      pseudo-log x-axis (one row per original biome)
#     paf_convergence_<biome>.png  - per-biome MC convergence
#     paf_convergence_national.png - national MC convergence
# ==============================================================================


# ==============================================================================
# USER CONFIGURATION
# ==============================================================================

# --- Point to a previous 01_fit_biome.R output ---
# Set RUN_DIR to the full path. Leave "" to auto-detect the most recent run.
FOLDER <- file.path(normalizePath(file.path(here::here(), "..")), "output/models/panel_regression/biome_stratified/")
RUN_DIR <- paste0(FOLDER, 
                  "20261123_183230_GFED_fire_biome_biome_exceed25_penalized_k8_lag1_24_merged3_nono2_phaseFE")  # <-- SET THIS to the full path of the run directory

# Model file inside {RUN_DIR}/models/
MODEL_FILE <- "interaction_model.rds"

# --- PAF parameters ---
COUNTERFACTUAL <- 0       # cap/set exceedance to this value (0 = eliminate all)
CF_TYPE        <- "cap"   # "cap" = pmin(observed, cf); "set" = set all to cf
N_DRAWS        <- 5000    # Monte Carlo draws for empirical CIs
SEED           <- 123
CI_LEVEL       <- 0.95

# --- Data loading ---
# "full" : apply clean_panel_data() with standard restrictions
# "none" : drop first MAX_LAG months per muni + NA lat/lon only (matches fit)
CLEAN_MODE <- "none"

cat("==============================================================\n")
cat("PAF COMPUTATION — BIOME INTERACTION MODEL\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 0. RESOLVE PM25_SOURCE BEFORE SOURCING init.R
# ==============================================================================
# REGRESSION_DATA in 00_config/config.R is set conditionally on PM25_SOURCE,
# so the source must be resolved (from the saved fit metadata, or parsed from
# the run-dir name) before init.R runs. We do a minimal manual lookup here.

# Resolve PROJECT_ROOT and PANEL_RESULTS without sourcing the full config.
# (config.R defines: PROJECT_ROOT <- here::here(".."); PANEL_RESULTS <- ...)
.PROJECT_ROOT_TMP   <- here::here("..")
.PANEL_RESULTS_TMP  <- file.path(.PROJECT_ROOT_TMP,
                                  "output/models/panel_regression")
.BIOME_FOLDER_TMP   <- file.path(.PANEL_RESULTS_TMP, "biome_stratified")

if (RUN_DIR == "") {
    all_runs <- list.dirs(.BIOME_FOLDER_TMP, full.names = TRUE,
                          recursive = FALSE)
    if (length(all_runs) == 0) stop("No biome runs found in ",
                                     .BIOME_FOLDER_TMP)
    RUN_DIR <- sort(all_runs, decreasing = TRUE)[1]
    cat("Auto-detected most recent run:", basename(RUN_DIR), "\n")
}

# Try fit_metadata first (newer runs)
.meta_path <- file.path(RUN_DIR, "results", "fit_metadata.rds")
.pm_source_resolved <- NULL
if (file.exists(.meta_path)) {
    .meta_tmp <- readRDS(.meta_path)
    .pm_source_resolved <- .meta_tmp$PM25_SOURCE
    rm(.meta_tmp)
}
# Fallback: parse from run dir basename (e.g. "..._GFED_fire_biome_...")
if (is.null(.pm_source_resolved)) {
    .b <- basename(RUN_DIR)
    if (grepl("GFED_fire", .b))      .pm_source_resolved <- "GFED_fire"
    else if (grepl("_total_", .b))   .pm_source_resolved <- "total"
    else                              .pm_source_resolved <- "wildfire"
    cat("PM25_SOURCE inferred from run-dir name:", .pm_source_resolved, "\n")
}
Sys.setenv(PM25_SOURCE = .pm_source_resolved)
PM25_SOURCE <- .pm_source_resolved

source(here::here("00_config/init.R"))


# ==============================================================================
# 1. RESOLVE OUTPUT DIRECTORIES
# ==============================================================================

results_dir <- file.path(RUN_DIR, "results")
models_dir  <- file.path(RUN_DIR, "models")
plots_dir   <- file.path(RUN_DIR, "plots")
stopifnot(dir.exists(results_dir), dir.exists(models_dir))
if (!dir.exists(plots_dir)) dir.create(plots_dir, recursive = TRUE)

cat("Run directory:", RUN_DIR, "\n")
cat("Model file:   ", MODEL_FILE, "\n")
cat("PM25_SOURCE:  ", PM25_SOURCE, "\n\n")


# ==============================================================================
# 2. LOAD MODEL + METADATA
# ==============================================================================

model <- readRDS(file.path(models_dir, MODEL_FILE))
cat(sprintf("Model class: %s | %d coefficients\n",
    class(model)[1], length(coef(model))))

meta_path <- file.path(results_dir, "fit_metadata.rds")
if (!file.exists(meta_path)) {
    stop("Missing fit_metadata.rds. Re-run 01_fit_biome.R to regenerate.")
}
fit_meta <- readRDS(meta_path)

B_pm          <- fit_meta$B_pm
lags          <- fit_meta$lags
region_clean  <- fit_meta$region_clean
GROUP_LEVELS  <- fit_meta$GROUP_LEVELS
THRESHOLD     <- fit_meta$THRESHOLD
SCALE_PER     <- fit_meta$SCALE_PER
MIN_LAG       <- fit_meta$MIN_LAG
MAX_LAG       <- fit_meta$MAX_LAG
TYPE_CLEAN    <- fit_meta$TYPE_CLEAN  %||% "pm25"
POLLUTANT_TYPE <- fit_meta$POLLUTANT_TYPE %||% "PM2.5"
conley_vcovs  <- fit_meta$conley_vcovs

# Defensive fallbacks for downstream sprintf() labels. THRESHOLD and
# SCALE_PER must be defined before any plot title/subtitle uses them; if
# fit_metadata is missing them (older runs) or this section was skipped
# (e.g., partial re-run from RStudio), parse from the run-dir basename.
if (is.null(THRESHOLD)) {
    thr_match <- regmatches(basename(RUN_DIR),
        regexpr("exceed(\\d+)", basename(RUN_DIR)))
    if (length(thr_match) == 1 && nzchar(thr_match)) {
        THRESHOLD <- as.integer(sub("exceed", "", thr_match))
        cat(sprintf("  THRESHOLD inferred from run-dir: %d\n", THRESHOLD))
    } else {
        stop("THRESHOLD not in fit_metadata and could not be parsed from RUN_DIR.")
    }
}
if (is.null(SCALE_PER)) {
    SCALE_PER <- 14L
    warning("SCALE_PER not in fit_metadata -- defaulting to 14 days. ",
            "Cumulative effects will be reported per 14 additional ",
            "high-exposure days.")
}

# Recover the biome merge mapping. Older runs may not have BIOME_MERGE in
# fit_metadata; derive it from GROUP_LEVELS by parsing " + "-joined labels.
BIOME_MERGE <- fit_meta$BIOME_MERGE
if (is.null(BIOME_MERGE)) {
    derived <- character()
    for (lbl in GROUP_LEVELS) {
        parts <- strsplit(lbl, " \\+ ")[[1]]
        if (length(parts) > 1) {
            for (p in trimws(parts)) derived[p] <- lbl
        }
    }
    BIOME_MERGE <- if (length(derived) == 0) NULL else derived
    if (!is.null(BIOME_MERGE)) {
        cat("Derived BIOME_MERGE from GROUP_LEVELS (run pre-dates explicit save).\n")
    }
}

cat(sprintf("PM2.5 basis: %d lags x %d basis functions (lag %d-%d)\n",
    nrow(B_pm), ncol(B_pm), min(lags), max(lags)))
cat(sprintf("Biome groups (%d): %s\n",
    length(GROUP_LEVELS), paste(GROUP_LEVELS, collapse = ", ")))
cat(sprintf("Threshold: %d µg/m³ | Scale: per %d days\n", THRESHOLD, SCALE_PER))


# ==============================================================================
# 3. LOAD ANALYSIS DATA
# ==============================================================================

cat("\nLoading analysis data...\n")

fit_start_date <- attr(model, "train_start_date")
fit_end_date   <- attr(model, "train_end_date")

if (is.null(fit_start_date) || is.null(fit_end_date)) {
    readme_path <- file.path(RUN_DIR, "README.txt")
    if (file.exists(readme_path)) {
        readme_lines <- readLines(readme_path)
        actual <- grep("^\\s*Actual date range\\s*:", readme_lines, value = TRUE)
        if (length(actual) >= 1) {
            m <- regmatches(actual[1], regexec(
                "(\\d{4}-\\d{2}-\\d{2})\\s+to\\s+(\\d{4}-\\d{2}-\\d{2})",
                actual[1]))[[1]]
            if (length(m) >= 3) {
                if (is.null(fit_start_date)) fit_start_date <- as.Date(m[2])
                if (is.null(fit_end_date))   fit_end_date   <- as.Date(m[3])
                cat("  Fit window from README\n")
            }
        }
    }
}
if (is.null(fit_start_date)) {
    fit_start_date <- START_DATE
    warning("Could not determine fit START_DATE — falling back to global ",
            as.character(START_DATE))
}
if (is.null(fit_end_date)) {
    fit_end_date <- END_DATE
    warning("Could not determine fit END_DATE — falling back to global ",
            as.character(END_DATE))
}
cat(sprintf("  Fit window: %s to %s\n", fit_start_date, fit_end_date))

regression_data_file <- fit_meta$REGRESSION_DATA %||% REGRESSION_DATA
cat(sprintf("  REGRESSION_DATA: %s\n", regression_data_file))

analysis_data <- readRDS(file.path(
    DATA_PROCESSED, "panel_regression_data", regression_data_file
)) %>%
    filter(date_month >= fit_start_date & date_month <= fit_end_date)

if (CLEAN_MODE == "full") {
    cat("Applying clean_panel_data()\n")
    cleaned_result <- clean_panel_data(
        data = analysis_data,
        min_population = 30000,
        max_zero_frac = 0.85,
        min_pm25_coverage = 0.5,
        max_lag = 24,
        require_full_panel = TRUE,
        analysis_start_year = 2003
    )
    analysis_df <- cleaned_result$data
} else {
    cat("CLEAN_MODE = 'none': dropping first MAX_LAG months per muni + NA lat/lon only.\n")
    analysis_df <- analysis_data %>%
        dplyr::group_by(code_municip) %>%
        dplyr::arrange(date_month, .by_group = TRUE) %>%
        dplyr::slice(-(1:MAX_LAG)) %>%
        dplyr::ungroup() %>%
        filter(!is.na(lat), !is.na(lon))
}

cat(sprintf("  %s rows, %d municipalities\n",
    format(nrow(analysis_df), big.mark = ","),
    dplyr::n_distinct(analysis_df$code_municip)))


# ==============================================================================
# 4. ATTACH BIOME (must mirror 01_fit_biome.R exactly)
# ==============================================================================

biome_lookup_path <- file.path(DATA_PROCESSED, "biomes",
                                "municipality_biome_lookup.rds")
if (!file.exists(biome_lookup_path)) {
    stop("Biome lookup not found: ", biome_lookup_path,
         "\nRun 04_assign_municipality_biomes.R first.")
}
biome_lookup <- readRDS(biome_lookup_path)
analysis_df  <- merge(analysis_df, biome_lookup, by = "code_municip", all.x = TRUE)

# Preserve the original (un-merged) biome label for downstream per-biome
# disaggregation (used for choropleth maps when BIOME_MERGE is non-NULL).
analysis_df$biome_orig <- analysis_df$biome

if (!is.null(BIOME_MERGE)) {
    cat(sprintf("Applying biome merge (%d -> %d groups)\n",
        length(unique(biome_lookup$biome)), length(unique(BIOME_MERGE))))
    for (orig in names(BIOME_MERGE)) {
        analysis_df$biome[analysis_df$biome == orig] <- BIOME_MERGE[[orig]]
    }
}
analysis_df$biome <- factor(analysis_df$biome, levels = GROUP_LEVELS)

n_na_biome <- sum(is.na(analysis_df$biome))
if (n_na_biome > 0) {
    cat(sprintf("  Dropping %d rows with NA biome\n", n_na_biome))
    analysis_df <- analysis_df[!is.na(analysis_df$biome), ]
}

# Original-biome levels (one row per geobr biome polygon for the map)
ORIGINAL_BIOMES <- sort(unique(as.character(analysis_df$biome_orig)))

# Map each original biome -> merged group label (identity if not merged) and
# -> the dl_pm_<reg_clean> prefix used in the model.
group_for_orig <- setNames(as.character(ORIGINAL_BIOMES), ORIGINAL_BIOMES)
if (!is.null(BIOME_MERGE)) {
    for (orig in names(BIOME_MERGE)) {
        if (orig %in% names(group_for_orig)) {
            group_for_orig[orig] <- BIOME_MERGE[[orig]]
        }
    }
}
prefix_for_orig <- vapply(group_for_orig, function(g) {
    paste0("dl_pm_", region_clean[match(g, GROUP_LEVELS)])
}, character(1))


# ==============================================================================
# 5. RECONSTRUCT lag_varnames AND VERIFY
# ==============================================================================

lag_varnames <- paste0(TYPE_CLEAN, "_exceed", THRESHOLD,
                       "_dist_lag", lags, "mo")
missing_lags <- setdiff(lag_varnames, names(analysis_df))
if (length(missing_lags) > 0) {
    stop("Missing lag columns in data: ",
         paste(head(missing_lags, 5), collapse = ", "))
}
cat(sprintf("Lag variables: %s ... %s (%d cols)\n",
    lag_varnames[1], lag_varnames[length(lag_varnames)],
    length(lag_varnames)))

# Restrict to the fitted sample. bam() silently drops rows with NA in any model
# input (NA population of newly created municipalities, NA prop_geneXpert), but
# the PAF uses only the exposure terms, so those rows would otherwise enter the
# denominators (22 Nov runs: 1,504,361 cases vs 1,504,346 fitted = Table 1).
.fit_inputs <- intersect(
    c("population", lag_varnames,
      if ("prop_geneXpert" %in% names(coef(model))) "prop_geneXpert",
      paste0("avg_temp_mean_lag",   seq_len(max(lags)), "mo"),
      paste0("avg_precip_mean_lag", seq_len(max(lags)), "mo")),
    names(analysis_df))
.n_cc <- nrow(analysis_df)
analysis_df <- analysis_df[stats::complete.cases(as.data.frame(analysis_df)[, .fit_inputs, drop = FALSE]), ]
cat(sprintf("Fitted-sample filter (complete model inputs): %s -> %s rows\n",
    format(.n_cc, big.mark = ","), format(nrow(analysis_df), big.mark = ",")))

# Restrict to the municipalities the model was fitted on. The fit applied
# clean_panel_data() (CLEAN_MODE = "full"), which drops municipalities with
# fewer than 1,000 inhabitants or < 50% PM2.5 coverage; this script loads the
# panel without those restrictions (22 Nov run: 5,547 vs 5,544 municipalities,
# 1,504,361 vs 1,504,346 cases).
.fit_munis <- model$xlevels$code_municip
if (!is.null(.fit_munis)) {
    .n_m <- dplyr::n_distinct(analysis_df$code_municip)
    analysis_df <- analysis_df[as.character(analysis_df$code_municip) %in% .fit_munis, ]
    cat(sprintf("  Fitted-municipality filter: %d -> %d municipalities\n",
        .n_m, dplyr::n_distinct(analysis_df$code_municip)))
}


# ==============================================================================
# 6. COMPUTE PAF PER BIOME (calls attributable_paf_bam once per biome)
# ==============================================================================

cat("\n--- Computing PAF per biome ---\n")
cat(sprintf("  Counterfactual: %s at %g | MC draws: %d | CI: %.0f%%\n",
    CF_TYPE, COUNTERFACTUAL, N_DRAWS, 100 * CI_LEVEL))

per_biome_results <- list()
per_biome_an_draws <- list()

for (i in seq_along(GROUP_LEVELS)) {
    reg       <- GROUP_LEVELS[i]
    reg_clean <- region_clean[i]
    pm_prefix <- paste0("dl_pm_", reg_clean)

    df_b <- analysis_df %>% filter(biome == reg) %>% as.data.frame()
    if (nrow(df_b) == 0) {
        cat(sprintf("  %s: 0 rows — skipped\n", reg))
        next
    }

    # Verify the model has a block for this biome
    gamma_match <- grep(paste0("^", pm_prefix, "\\d+$"),
                        names(coef(model)), value = TRUE)
    if (length(gamma_match) != ncol(B_pm)) {
        warning(sprintf(
            "Biome '%s': expected %d coefficients matching ^%s\\d+$, found %d. Skipping.",
            reg, ncol(B_pm), pm_prefix, length(gamma_match)))
        next
    }

    paf_b <- attributable_paf_bam(
        model          = model,
        data           = df_b,
        lag_varnames   = lag_varnames,
        lag_basis      = B_pm,
        dl_prefix      = pm_prefix,
        counterfactual = COUNTERFACTUAL,
        cf_type        = CF_TYPE,
        n_draws        = N_DRAWS,
        seed           = SEED,
        by_year        = FALSE,
        vcov_override  = conley_vcovs[[pm_prefix]],
        ci_level       = CI_LEVEL
    )
    paf_b$group <- reg
    per_biome_results[[reg]]   <- paf_b
    per_biome_an_draws[[reg]]  <- attr(paf_b, "an_draws")  # length N_DRAWS

    cat(sprintf(
        "  %-30s  PAF = %5.2f%% [%5.2f, %5.2f]  AN = %.0f [%.0f, %.0f]  n=%s\n",
        reg, paf_b$paf, paf_b$paf_lo, paf_b$paf_hi,
        paf_b$attributable_cases,
        paf_b$attributable_cases_lo, paf_b$attributable_cases_hi,
        format(paf_b$n_obs, big.mark = ",")
    ))

    # Per-biome MC convergence diagnostic
    plot_paf_convergence(
        paf_b,
        path = file.path(plots_dir,
            sprintf("paf_convergence_%s.png", reg_clean)),
        title = sprintf("PAF MC convergence - %s", reg)
    )
}

paf_biome <- dplyr::bind_rows(per_biome_results) %>%
    dplyr::select(group, dplyr::everything()) %>%
    dplyr::mutate(group = factor(group, levels = GROUP_LEVELS))

saveRDS(paf_biome, file.path(results_dir, "paf_by_biome.rds"))
write.csv(paf_biome, file.path(results_dir, "paf_by_biome.csv"),
    row.names = FALSE)


# ==============================================================================
# 6b. PAF DISAGGREGATED TO ORIGINAL (UN-MERGED) BIOMES
# ==============================================================================
# When biomes were merged for fitting, each original biome shares the merged
# group's coefficient block. We still want per-original-biome AN/PAF for the
# choropleth map so each geobr polygon gets a number. We obtain these by
# restricting data to one original biome at a time and calling
# attributable_paf_bam() with the merged group's dl_pm_<reg_clean> prefix.
#
# By construction: sum_{b in g} AN_b == AN_g (linearity in Y) so the
# disaggregation is consistent with the merged-group totals. PAF differs
# across original biomes within a merged group because Y_obs differs.
# ==============================================================================

cat("\n--- Computing PAF per ORIGINAL biome (for maps) ---\n")
if (!is.null(BIOME_MERGE)) {
    cat("  Original biomes within a merged group share the merged-group's\n")
    cat("  coefficient block (same dose-response curve).\n")
}

per_orig_results <- list()

for (orig in ORIGINAL_BIOMES) {
    g_lab     <- group_for_orig[[orig]]
    pm_prefix <- prefix_for_orig[[orig]]

    df_o <- analysis_df %>%
        filter(as.character(biome_orig) == orig) %>%
        as.data.frame()
    if (nrow(df_o) == 0) {
        cat(sprintf("  %s: 0 rows - skipped\n", orig))
        next
    }

    # Sanity check the merged-group's coefficient block exists
    gamma_match <- grep(paste0("^", pm_prefix, "\\d+$"),
                        names(coef(model)), value = TRUE)
    if (length(gamma_match) != ncol(B_pm)) {
        warning(sprintf(
            "Original biome '%s' (group '%s'): expected %d coefficients matching ^%s\\d+$, found %d. Skipping.",
            orig, g_lab, ncol(B_pm), pm_prefix, length(gamma_match)))
        next
    }

    paf_o <- attributable_paf_bam(
        model          = model,
        data           = df_o,
        lag_varnames   = lag_varnames,
        lag_basis      = B_pm,
        dl_prefix      = pm_prefix,
        counterfactual = COUNTERFACTUAL,
        cf_type        = CF_TYPE,
        n_draws        = N_DRAWS,
        seed           = SEED,
        by_year        = FALSE,
        vcov_override  = conley_vcovs[[pm_prefix]],
        ci_level       = CI_LEVEL
    )
    paf_o$group       <- orig          # original biome (matches geobr name_biome)
    paf_o$merged_group <- g_lab         # merged-group label (== group when no merge)
    paf_o$is_merged   <- g_lab != orig
    per_orig_results[[orig]] <- paf_o

    cat(sprintf(
        "  %-20s [coef block: %-22s]  PAF = %5.2f%% [%5.2f, %5.2f]  AN = %.0f [%.0f, %.0f]\n",
        orig, g_lab, paf_o$paf, paf_o$paf_lo, paf_o$paf_hi,
        paf_o$attributable_cases,
        paf_o$attributable_cases_lo, paf_o$attributable_cases_hi
    ))
}

paf_biome_orig <- dplyr::bind_rows(per_orig_results) %>%
    dplyr::select(group, merged_group, is_merged, dplyr::everything())

# Person-years per original biome: each row is a muni-month, so
# sum(population) is person-months and /12 converts to person-years.
# Approximation: uses all rows in analysis_df rather than just the rows
# that survived NA filtering inside attributable_paf_bam(); for typical
# panels the discrepancy is <1%.
py_by_biome <- analysis_df %>%
    dplyr::group_by(biome_orig) %>%
    dplyr::summarise(person_years = sum(population, na.rm = TRUE) / 12,
                     .groups = "drop") %>%
    dplyr::mutate(biome_orig = as.character(biome_orig))

paf_biome_orig <- paf_biome_orig %>%
    dplyr::left_join(py_by_biome, by = c("group" = "biome_orig")) %>%
    dplyr::mutate(
        rate_per_100k    = attributable_cases    / person_years * 1e5,
        rate_per_100k_lo = attributable_cases_lo / person_years * 1e5,
        rate_per_100k_hi = attributable_cases_hi / person_years * 1e5
    )

# 80% inner CI for the rate, when attributable_paf_bam() returned _inner cols.
if (all(c("attributable_cases_lo_inner", "attributable_cases_hi_inner") %in%
        names(paf_biome_orig))) {
    paf_biome_orig <- paf_biome_orig %>%
        dplyr::mutate(
            rate_per_100k_lo80 = attributable_cases_lo_inner / person_years * 1e5,
            rate_per_100k_hi80 = attributable_cases_hi_inner / person_years * 1e5
        )
}
HAS_INNER_CI <- "paf_lo_inner" %in% names(paf_biome)

saveRDS(paf_biome_orig, file.path(results_dir, "paf_by_biome_original.rds"))
write.csv(paf_biome_orig, file.path(results_dir, "paf_by_biome_original.csv"),
    row.names = FALSE)


# ==============================================================================
# 7. NATIONAL PAF — sum AN draws across biomes
# ==============================================================================
# Each per-biome MC uses its own block of vcov(model), drawn independently
# (the same SEED gives a deterministic coupling but the marginals are
# independent). Per-biome conley vcovs already assume between-block
# independence, so summing AN draws is consistent with the existing
# variance setup.

cat("\n--- Aggregating national PAF ---\n")

an_draws_mat <- do.call(cbind, per_biome_an_draws)  # N_DRAWS x n_biomes
total_an_draws <- rowSums(an_draws_mat)             # length N_DRAWS

total_y_obs               <- sum(paf_biome$total_cases_observed,           na.rm = TRUE)
total_y_exposed           <- sum(paf_biome$total_cases_exposed,            na.rm = TRUE)
total_y_exposed_muni_ever <- sum(paf_biome$total_cases_exposed_muni_ever,  na.rm = TRUE)
total_an_point            <- sum(paf_biome$attributable_cases,             na.rm = TRUE)

paf_national       <- 100 * total_an_point / total_y_obs
paf_national_draws <- 100 * total_an_draws / total_y_obs

paf_national_exposed <- if (total_y_exposed > 0) {
    100 * total_an_point / total_y_exposed
} else NA_real_
paf_national_exposed_draws <- if (total_y_exposed > 0) {
    100 * total_an_draws / total_y_exposed
} else rep(NA_real_, N_DRAWS)

paf_national_exposed_muni_ever <- if (total_y_exposed_muni_ever > 0) {
    100 * total_an_point / total_y_exposed_muni_ever
} else NA_real_
paf_national_exposed_muni_ever_draws <- if (total_y_exposed_muni_ever > 0) {
    100 * total_an_draws / total_y_exposed_muni_ever
} else rep(NA_real_, N_DRAWS)

alpha <- 1 - CI_LEVEL
q_lo  <- alpha / 2
q_hi  <- 1 - alpha / 2

paf_global <- tibble::tibble(
    group                  = "National (all biomes)",
    n_obs                  = sum(paf_biome$n_obs),
    total_cases_observed   = total_y_obs,
    total_cases_exposed    = total_y_exposed,
    total_cases_exposed_muni_ever = total_y_exposed_muni_ever,
    attributable_cases     = total_an_point,
    attributable_cases_lo  = quantile(total_an_draws, q_lo, na.rm = TRUE),
    attributable_cases_hi  = quantile(total_an_draws, q_hi, na.rm = TRUE),
    paf                    = paf_national,
    paf_lo                 = quantile(paf_national_draws, q_lo, na.rm = TRUE),
    paf_hi                 = quantile(paf_national_draws, q_hi, na.rm = TRUE),
    paf_exposed            = paf_national_exposed,
    paf_exposed_lo         = quantile(paf_national_exposed_draws, q_lo, na.rm = TRUE),
    paf_exposed_hi         = quantile(paf_national_exposed_draws, q_hi, na.rm = TRUE),
    paf_exposed_muni_ever  = paf_national_exposed_muni_ever,
    paf_exposed_muni_ever_lo = quantile(paf_national_exposed_muni_ever_draws, q_lo, na.rm = TRUE),
    paf_exposed_muni_ever_hi = quantile(paf_national_exposed_muni_ever_draws, q_hi, na.rm = TRUE),
    significant            = !is.na(paf_national) &
        quantile(paf_national_draws, q_lo, na.rm = TRUE) > 0,
    counterfactual         = COUNTERFACTUAL,
    cf_type                = CF_TYPE,
    n_draws                = N_DRAWS,
    ci_level               = CI_LEVEL
)
attr(paf_global, "paf_draws")        <- paf_national_draws
attr(paf_global, "paf_running_mean") <- cumsum(paf_national_draws) /
    seq_len(N_DRAWS)
attr(paf_global, "an_draws")         <- total_an_draws

cat(sprintf("  National PAF                       = %.2f%% [%.2f, %.2f]\n",
    paf_global$paf, paf_global$paf_lo, paf_global$paf_hi))
cat(sprintf("  National PAF (exposed rows only)   = %.2f%% [%.2f, %.2f]\n",
    paf_global$paf_exposed,
    paf_global$paf_exposed_lo, paf_global$paf_exposed_hi))
cat(sprintf("  National PAF (ever-exposed munis)  = %.2f%% [%.2f, %.2f]\n",
    paf_global$paf_exposed_muni_ever,
    paf_global$paf_exposed_muni_ever_lo, paf_global$paf_exposed_muni_ever_hi))
cat(sprintf("  Attributable cases                 = %.0f [%.0f, %.0f]\n",
    paf_global$attributable_cases,
    paf_global$attributable_cases_lo, paf_global$attributable_cases_hi))
cat(sprintf("  Total observed: %.0f (exposed rows: %.0f, ever-exposed munis: %.0f) | n_obs: %s\n",
    paf_global$total_cases_observed,
    paf_global$total_cases_exposed,
    paf_global$total_cases_exposed_muni_ever,
    format(paf_global$n_obs, big.mark = ",")))

saveRDS(paf_global, file.path(results_dir, "paf_global.rds"))
write.csv(paf_global, file.path(results_dir, "paf_global.csv"),
    row.names = FALSE)

# National convergence diagnostic
plot_paf_convergence(
    paf_global,
    path = file.path(plots_dir, "paf_convergence_national.png"),
    title = "National PAF MC convergence (sum across biomes)"
)


# ==============================================================================
# 8. PLOTS — forest plot + AN bar chart
# ==============================================================================

cat("\nGenerating per-biome PAF plots...\n")

# Default biome colors when applicable; otherwise generate a palette.
# default_colors_6 is loaded from 00_config/biome_palette.R via init.R
# (BIOME_COLORS_6).
default_colors_6 <- BIOME_COLORS_6
if (all(GROUP_LEVELS %in% names(default_colors_6))) {
    BIOME_COLORS <- default_colors_6[GROUP_LEVELS]
} else {
    BIOME_COLORS <- setNames(
        scales::hue_pal()(length(GROUP_LEVELS)),
        GROUP_LEVELS
    )
}

paf_biome_plot <- paf_biome %>%
    dplyr::mutate(group = factor(group, levels = rev(GROUP_LEVELS)))

# Forest plot — PAF (95% thin outer + 80% thick inner)
p_forest <- ggplot(paf_biome_plot,
        aes(x = paf, y = group, color = group)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(xmin = paf_lo, xmax = paf_hi),
        width = 0.18, linewidth = 0.4, orientation = "y")
if (HAS_INNER_CI) {
    p_forest <- p_forest +
        geom_linerange(aes(xmin = paf_lo_inner, xmax = paf_hi_inner),
            linewidth = 1.8)
}
p_forest <- p_forest +
    geom_point(size = 2.8) +
    scale_color_manual(values = BIOME_COLORS, guide = "none") +
    labs(
        x = "PAF (%)",
        y = NULL,
        title = "Population Attributable Fraction by Biome",
        subtitle = sprintf(
            "National PAF: %.2f%% [%.2f, %.2f] | 80%% (thick) and 95%% (thin) CI | cf=%g | %d MC draws",
            paf_global$paf, paf_global$paf_lo, paf_global$paf_hi,
            COUNTERFACTUAL, N_DRAWS
        )
    ) +
    theme_project(base_size = 11) +
    theme(
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(color = "grey40", size = 9)
    )

ggsave(file.path(plots_dir, "paf_by_biome.png"),
    p_forest, width = 8, height = 5, dpi = 300, bg = "white")

# Forest plot — exposed muni-months only (denominator = cases in rows whose
# 24-month lag window has any nonzero exceedance day; row-level definition)
p_forest_exp <- ggplot(paf_biome_plot,
        aes(x = paf_exposed, y = group, color = group)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(xmin = paf_exposed_lo, xmax = paf_exposed_hi),
        width = 0.18, linewidth = 0.4, orientation = "y")
if (HAS_INNER_CI) {
    p_forest_exp <- p_forest_exp +
        geom_linerange(aes(xmin = paf_exposed_lo_inner,
                            xmax = paf_exposed_hi_inner),
            linewidth = 1.8)
}
p_forest_exp <- p_forest_exp +
    geom_point(size = 2.8) +
    scale_color_manual(values = BIOME_COLORS, guide = "none") +
    labs(
        x = "PAF among exposed muni-months (%)",
        y = NULL,
        title = "PAF Among Exposed Muni-Months by Biome",
        subtitle = sprintf(
            "Denom: cases in rows w/ any nonzero lag exceedance | National: %.2f%% [%.2f, %.2f] | 80%%/95%% CI | cf=%g",
            paf_global$paf_exposed,
            paf_global$paf_exposed_lo, paf_global$paf_exposed_hi,
            COUNTERFACTUAL
        )
    ) +
    theme_project(base_size = 11) +
    theme(
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(color = "grey40", size = 9)
    )
ggsave(file.path(plots_dir, "paf_by_biome_exposed.png"),
    p_forest_exp, width = 8, height = 5, dpi = 300, bg = "white")

# Forest plot — among ever-exposed municipalities
# (denominator = cases in all rows from any muni with >=1 exposed row in the
# panel; broader muni-level definition)
p_forest_exp_muni <- ggplot(paf_biome_plot,
        aes(x = paf_exposed_muni_ever, y = group, color = group)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(xmin = paf_exposed_muni_ever_lo,
                       xmax = paf_exposed_muni_ever_hi),
        width = 0.18, linewidth = 0.4, orientation = "y")
if (HAS_INNER_CI && all(c("paf_exposed_muni_ever_lo_inner",
                          "paf_exposed_muni_ever_hi_inner") %in%
                        names(paf_biome_plot))) {
    p_forest_exp_muni <- p_forest_exp_muni +
        geom_linerange(aes(xmin = paf_exposed_muni_ever_lo_inner,
                            xmax = paf_exposed_muni_ever_hi_inner),
            linewidth = 1.8)
}
p_forest_exp_muni <- p_forest_exp_muni +
    geom_point(size = 2.8) +
    scale_color_manual(values = BIOME_COLORS, guide = "none") +
    labs(
        x = "PAF among ever-exposed municipalities (%)",
        y = NULL,
        title = "PAF Among Ever-Exposed Municipalities by Biome",
        subtitle = sprintf(
            "Denom: cases in all rows from munis ever exposed | National: %.2f%% [%.2f, %.2f] | 80%%/95%% CI | cf=%g",
            paf_global$paf_exposed_muni_ever,
            paf_global$paf_exposed_muni_ever_lo,
            paf_global$paf_exposed_muni_ever_hi,
            COUNTERFACTUAL
        )
    ) +
    theme_project(base_size = 11) +
    theme(
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(color = "grey40", size = 9)
    )
ggsave(file.path(plots_dir, "paf_by_biome_exposed_muni_ever.png"),
    p_forest_exp_muni, width = 8, height = 5, dpi = 300, bg = "white")

# Attributable cases bar chart with dual-CI overlay
p_an <- ggplot(paf_biome_plot,
        aes(x = attributable_cases, y = group, fill = group)) +
    geom_col(alpha = 0.85, width = 0.6) +
    geom_errorbar(
        aes(xmin = attributable_cases_lo, xmax = attributable_cases_hi),
        width = 0.18, linewidth = 0.4
    )
if (HAS_INNER_CI) {
    p_an <- p_an +
        geom_linerange(
            aes(xmin = attributable_cases_lo_inner,
                 xmax = attributable_cases_hi_inner),
            linewidth = 1.8, color = "grey20"
        )
}
p_an <- p_an +
    scale_fill_manual(values = BIOME_COLORS, guide = "none") +
    labs(
        x = "Attributable TB cases",
        y = NULL,
        title = "Attributable TB Cases by Biome",
        subtitle = sprintf("Total AN: %.0f [%.0f, %.0f] | 80%% (thick) and 95%% (thin) CI",
            paf_global$attributable_cases,
            paf_global$attributable_cases_lo,
            paf_global$attributable_cases_hi)
    ) +
    theme_project(base_size = 11) +
    theme(
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(color = "grey40", size = 9)
    )
ggsave(file.path(plots_dir, "paf_by_biome_an.png"),
    p_an, width = 8, height = 5, dpi = 300, bg = "white")


# ==============================================================================
# 9. CHOROPLETH MAPS
# ==============================================================================
# Maps are always drawn at the original (un-merged) biome level so each
# geobr polygon gets a value. When biomes were merged for fitting, the
# constituent original biomes share the merged-group's coefficient block;
# this is documented in the plot caption.

cat("\nGenerating biome choropleth maps...\n")

map_caption <- NULL
if (!is.null(BIOME_MERGE)) {
    merged_groups <- unique(group_for_orig[group_for_orig != names(group_for_orig)])
    merge_lines <- vapply(merged_groups, function(g) {
        members <- names(group_for_orig)[group_for_orig == g]
        sprintf("%s: %s", g, paste(members, collapse = " + "))
    }, character(1))
    map_caption <- paste0(
        "Note: original biomes within a merged group share the same ",
        "coefficient block.\nMerged groups: ",
        paste(merge_lines, collapse = "; ")
    )
}

plot_paf_biome_map(
    paf_biome    = paf_biome_orig,
    path_prefix  = file.path(plots_dir, "paf_biome_map"),
    title_suffix = sprintf(" (PM2.5 >%d, cf=%g)",
        THRESHOLD, COUNTERFACTUAL),
    formats      = "png",
    caption      = map_caption
)


# ==============================================================================
# 10. ATTRIBUTABLE RATE PER 100,000 PERSON-YEARS (PSEUDO-LOG)
# ==============================================================================
# Horizontal pointrange plot of attributable TB cases per 100k person-years
# per original biome. Pseudo-log x-axis (scales::pseudo_log_trans) is used
# because rates span orders of magnitude across biomes and CIs may include
# zero or slightly negative values; pseudo-log keeps a near-linear region
# around zero so error bars never get silently dropped.

cat("\nGenerating per-biome attributable-rate plot...\n")

# Color palette keyed on ORIGINAL biomes (not merged groups). Reuses
# default_colors_6 defined in section 8; falls back to hue_pal() if any
# original biome is missing from that palette.
if (all(ORIGINAL_BIOMES %in% names(default_colors_6))) {
    BIOME_COLORS_ORIG <- default_colors_6[ORIGINAL_BIOMES]
} else {
    BIOME_COLORS_ORIG <- setNames(
        scales::hue_pal()(length(ORIGINAL_BIOMES)),
        ORIGINAL_BIOMES
    )
}

paf_rate_plot <- paf_biome_orig %>%
    dplyr::mutate(group = factor(group, levels = rev(ORIGINAL_BIOMES)))

# Choose pseudo-log breaks bracketing the data range.
.rate_breaks <- c(-10, -1, -0.1, 0, 0.1, 1, 10, 100, 1000, 10000)
.rate_range  <- range(c(paf_rate_plot$rate_per_100k_lo,
                         paf_rate_plot$rate_per_100k_hi), na.rm = TRUE)
.rate_breaks <- .rate_breaks[
    .rate_breaks >= min(.rate_range, 0) - 1e-9 &
    .rate_breaks <= max(.rate_range, 0) * 1.5 + 1e-9
]

p_rate <- ggplot(paf_rate_plot,
        aes(x = rate_per_100k, y = group, color = group)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(
        aes(xmin = rate_per_100k_lo, xmax = rate_per_100k_hi),
        width = 0.18, linewidth = 0.4, orientation = "y"
    )
if (HAS_INNER_CI && all(c("rate_per_100k_lo80", "rate_per_100k_hi80") %in%
                        names(paf_rate_plot))) {
    p_rate <- p_rate +
        geom_linerange(
            aes(xmin = rate_per_100k_lo80, xmax = rate_per_100k_hi80),
            linewidth = 1.8
        )
}
p_rate <- p_rate +
    geom_point(size = 2.6) +
    scale_color_manual(values = BIOME_COLORS_ORIG, guide = "none") +
    scale_x_continuous(
        trans  = scales::pseudo_log_trans(sigma = 0.5, base = 10),
        breaks = .rate_breaks,
        labels = function(x) ifelse(x == 0, "0",
                                    formatC(x, format = "g", digits = 2))
    ) +
    labs(
        x = "Attributable TB cases per 100,000 person-years (pseudo-log)",
        y = NULL,
        title = "Attributable TB Rate by Biome",
        subtitle = sprintf(
            "PM2.5 > %d ug/m3 (cf=%g) | 80%% (thick) and 95%% (thin) CI | %d MC draws | denom = sum(pop)/12",
            THRESHOLD, COUNTERFACTUAL, N_DRAWS
        ),
        caption = map_caption
    ) +
    theme_project(base_size = 11) +
    theme(
        plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(color = "grey40", size = 9),
        plot.caption  = element_text(color = "grey40", size = 8,
                                     hjust = 0, lineheight = 1.1)
    )

ggsave(file.path(plots_dir, "paf_by_biome_rate_per_100k.png"),
    p_rate, width = 8.5, height = 5, dpi = 300, bg = "white")


# ==============================================================================
# DONE
# ==============================================================================

cat("\n==============================================================\n")
cat("PAF COMPUTATION COMPLETE — biome interaction\n")
cat(sprintf("  National PAF:                  %.2f%% [%.2f, %.2f]\n",
    paf_global$paf, paf_global$paf_lo, paf_global$paf_hi))
cat(sprintf("  National PAF (exposed rows):   %.2f%% [%.2f, %.2f]\n",
    paf_global$paf_exposed,
    paf_global$paf_exposed_lo, paf_global$paf_exposed_hi))
cat(sprintf("  National PAF (ever-exp munis): %.2f%% [%.2f, %.2f]\n",
    paf_global$paf_exposed_muni_ever,
    paf_global$paf_exposed_muni_ever_lo, paf_global$paf_exposed_muni_ever_hi))
cat(sprintf("  Results: %s\n", results_dir))
cat(sprintf("  Plots:   %s\n", plots_dir))
cat("==============================================================\n")
