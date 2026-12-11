# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: BUILD: Distant-municipality pairing + augmented panel for NCE test
# ------------------------------------------------------------------------------
# Description:
# Negative control exposure (NCE) prep step. For every municipality, identify
# the geographically most distant municipality (centroid-to-centroid in
# EPSG:5880 / SIRGAS 2000 Brazil Polyconic). The resulting lookup table lets
# us attach a "distant" PM2.5 exposure series to each municipality-month, so
# that downstream falsification models can fit local + distant PM2.5 jointly
# and check whether the distant block is null (no plausible smoke transport).
#
# This is a one-shot data prep script. It writes:
#   {DATA_PROCESSED}/distant_pairs/
#   ├── distant_pairs_lookup.rds
#   ├── distant_pairs_diagnostics.txt
#   ├── distant_pairs_examples.pdf
#   └── panel_with_distant_pm25_{PM25_SOURCE}.rds
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================

Sys.setenv(PM25_SOURCE = "wildfire")
PM25_SOURCE <- Sys.getenv("PM25_SOURCE")

source(here::here("00_config/init.R"))

suppressPackageStartupMessages({
    library(sf)
    library(dplyr)
    library(tidyr)
    library(ggplot2)
})


# ==============================================================================
# USER CONFIGURATION (parameterized — no hardcoded values inside the logic)
# ==============================================================================

THRESHOLDS  <- TEST_PM25_THRESHOLDS    # e.g. c(15, 25, 35)
MAX_LAG     <- MAX_PM25_LAG_MONTHS     # e.g. 24
MIN_DIST_KM <- 0                       # 0 = always take farthest. >0 = enforce a floor.
PROJ_CRS    <- 5880                    # SIRGAS 2000 / Brazil Polyconic (metres)
N_EXAMPLES  <- 10                      # number of example pairs to draw on the map

# Coverage-aware pair selection: among candidate distant municipalities,
# require non-NA coverage on the reference collapsed-lag column to be
# >= MIN_TARGET_COVERAGE. This prevents the most common failure mode where
# the farthest muni has sparse PM2.5 data and the join produces NA on a
# large fraction of rows. If no eligible candidate exists, fall back to the
# farthest overall (and record the muni in the diagnostics).
REF_THRESHOLD       <- 35   # PM2.5 exceedance threshold for the coverage check
REF_LAG             <- 12   # collapsed-lag window (months) for the coverage check
MIN_TARGET_COVERAGE <- 1.0 # minimum non-NA fraction of the ref lag column

cat("==============================================================\n")
cat("DISTANT MUNICIPALITY PAIRING\n")
cat("PM25_SOURCE :", PM25_SOURCE, "\n")
cat("THRESHOLDS  :", paste(THRESHOLDS, collapse = ", "), "\n")
cat("MAX_LAG     :", MAX_LAG, "\n")
cat("MIN_DIST_KM :", MIN_DIST_KM, "\n")
cat("==============================================================\n\n")

out_dir <- file.path(DATA_PROCESSED, "distant_pairs")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)


# ==============================================================================
# 1. LOAD PANEL & EXTRACT CENTROIDS
# ==============================================================================

cat("Loading panel data...\n")
panel <- readRDS(file.path(DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA))

stopifnot(all(c("code_municip", "date_month", "lat", "lon") %in% names(panel)))

# IMPORTANT: pair only over municipalities that will survive the analysis
# cleaning. Otherwise the farthest pair for a surviving municipality may be
# one of the dropped ones, and the merged distant lag columns become NA →
# bam() silently drops the row, shrinking the analysis sample dramatically.
# Use the same clean_panel_data() arguments as the downstream analysis script.
cat("Restricting to municipalities that survive clean_panel_data()...\n")
cleaned_for_pairing <- clean_panel_data(
    data                = panel %>% filter(date_month >= START_DATE & date_month <= END_DATE),
    min_population      = 500,
    max_zero_frac       = 0.3,
    min_pm25_coverage   = 0.5,
    max_lag             = 18,
    require_full_panel  = TRUE,
    analysis_start_year = 2003
)
surviving_munis <- unique(cleaned_for_pairing$data$code_municip)
cat(sprintf("  %d surviving municipalities (of %d in raw panel)\n",
    length(surviving_munis), n_distinct(panel$code_municip)
))

centroids <- panel %>%
    filter(code_municip %in% surviving_munis) %>%
    distinct(code_municip, lat, lon) %>%
    filter(!is.na(lat) & !is.na(lon)) %>%
    arrange(code_municip)

cat(sprintf("  %d unique municipalities with coordinates\n", nrow(centroids)))

# ----------------------------------------------------------------------------
# Per-municipality coverage of the reference collapsed-lag column. This drives
# the eligibility filter in pick_farthest() so that we only pick distant
# targets whose lag column is mostly non-NA on the analysis date range.
# ----------------------------------------------------------------------------
ref_lag_var <- sprintf("pm25_exceed%d_lag%dmo", REF_THRESHOLD, REF_LAG)
if (!ref_lag_var %in% names(cleaned_for_pairing$data)) {
    stop("Reference lag column not found in cleaned panel: ", ref_lag_var,
         "\nCheck REF_THRESHOLD/REF_LAG and that the panel was rebuilt.")
}
cat(sprintf("Computing %s coverage per municipality...\n", ref_lag_var))
coverage_tbl <- cleaned_for_pairing$data %>%
    group_by(code_municip) %>%
    summarise(coverage = mean(!is.na(.data[[ref_lag_var]])), .groups = "drop")

# Align coverage vector to centroids row order (== row order of D_km)
coverage_vec <- coverage_tbl$coverage[
    match(centroids$code_municip, coverage_tbl$code_municip)
]
coverage_vec[is.na(coverage_vec)] <- 0  # munis without ref column => ineligible

n_eligible <- sum(coverage_vec >= MIN_TARGET_COVERAGE)
cat(sprintf(
    "  %d / %d municipalities have coverage >= %.0f%% on %s\n",
    n_eligible, length(coverage_vec), 100 * MIN_TARGET_COVERAGE, ref_lag_var
))


# ==============================================================================
# 2. PAIRWISE DISTANCES + FARTHEST PAIR
# ==============================================================================

cat("\nProjecting centroids to EPSG:", PROJ_CRS, "...\n", sep = "")
cent_sf <- st_as_sf(centroids, coords = c("lon", "lat"), crs = 4326) %>%
    st_transform(crs = PROJ_CRS)

cat("Computing pairwise distance matrix (",
    nrow(cent_sf), "x", nrow(cent_sf), ")...\n", sep = ""
)
t0 <- Sys.time()
D_m <- st_distance(cent_sf)            # metres, dense matrix
D_km <- as.numeric(D_m) / 1000
dim(D_km) <- dim(D_m)
diag(D_km) <- -Inf
cat(sprintf("  done in %.1f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

# For each row pick the farthest municipality whose reference lag column has
# coverage >= MIN_TARGET_COVERAGE (and optionally distance >= MIN_DIST_KM).
# If no eligible candidate exists, fall back to the farthest overall and
# record the muni in `fallback_idx` for diagnostics.
fallback_idx <- logical(nrow(D_km))
pick_farthest <- function(i) {
    row <- D_km[i, ]
    eligible <- coverage_vec >= MIN_TARGET_COVERAGE
    if (MIN_DIST_KM > 0) eligible <- eligible & (row >= MIN_DIST_KM)
    eligible[i] <- FALSE  # exclude self
    if (any(eligible)) {
        cand <- which(eligible)
        return(cand[which.max(row[cand])])
    }
    # Fallback: farthest overall (respecting MIN_DIST_KM)
    fallback_idx[i] <<- TRUE
    if (MIN_DIST_KM > 0) {
        cand <- which(row >= MIN_DIST_KM)
        if (length(cand) == 0) return(NA_integer_)
        return(cand[which.max(row[cand])])
    }
    which.max(row)
}
j_far <- vapply(seq_len(nrow(D_km)), pick_farthest, integer(1))

pair_lookup <- tibble(
    code_municip         = centroids$code_municip,
    code_municip_distant = centroids$code_municip[j_far],
    dist_km              = D_km[cbind(seq_len(nrow(D_km)), j_far)],
    target_coverage      = coverage_vec[j_far],
    is_fallback          = fallback_idx
)

cat(sprintf(
    "  %d municipalities used fallback (no eligible distant target)\n",
    sum(fallback_idx)
))


# ==============================================================================
# 3. DIAGNOSTICS
# ==============================================================================

diag_lines <- character()
add <- function(...) {
    line <- sprintf(...)
    diag_lines <<- c(diag_lines, line)
    cat(line, "\n")
}

add("\n=== Pair distance summary (km) ===")
qs <- quantile(pair_lookup$dist_km, probs = c(0, .05, .25, .5, .75, .95, 1), na.rm = TRUE)
for (i in seq_along(qs)) add("  %5s : %8.1f", names(qs)[i], qs[[i]])
add("  mean  : %8.1f", mean(pair_lookup$dist_km, na.rm = TRUE))

add("\n=== Coverage-aware eligibility (ref %s, min coverage %.2f) ===",
    ref_lag_var, MIN_TARGET_COVERAGE)
add("  eligible targets    : %d / %d (%.1f%%)",
    n_eligible, length(coverage_vec),
    100 * n_eligible / length(coverage_vec))
add("  fallback pairs      : %d (%.1f%%)",
    sum(fallback_idx), 100 * sum(fallback_idx) / nrow(pair_lookup))
if (any(!fallback_idx)) {
    add("  dist (eligible) med : %.1f km",
        median(pair_lookup$dist_km[!fallback_idx], na.rm = TRUE))
}
if (any(fallback_idx)) {
    add("  dist (fallback) med : %.1f km",
        median(pair_lookup$dist_km[fallback_idx], na.rm = TRUE))
}

add("\n=== Pairs above distance cutoffs ===")
for (cut in c(1000, 1500, 2000, 2500, 3000)) {
    n <- sum(pair_lookup$dist_km > cut, na.rm = TRUE)
    add("  > %5d km : %5d (%.1f%%)", cut, n, 100 * n / nrow(pair_lookup))
}


# ==============================================================================
# 4. ATTACH DISTANT EXPOSURE TO PANEL (reuse precomputed lag columns)
# ==============================================================================

cat("\nAttaching distant exposure for thresholds:",
    paste(THRESHOLDS, collapse = ", "), "\n"
)

# Add the pairing column once
panel <- panel %>%
    left_join(pair_lookup %>% select(code_municip, code_municip_distant),
        by = "code_municip"
    )

for (T in THRESHOLDS) {
    src_cols <- paste0("pm25_exceed", T, "_dist_lag", 1:MAX_LAG, "mo")
    have <- src_cols %in% names(panel)
    if (!all(have)) {
        warning(sprintf(
            "Skipping threshold %d: missing %d/%d expected lag columns (e.g. %s)",
            T, sum(!have), length(src_cols), src_cols[which(!have)[1]]
        ))
        next
    }
    dst_cols <- paste0("pm25_exceed", T, "_distant_dist_lag", 1:MAX_LAG, "mo")

    distant_slice <- panel %>%
        select(code_municip, date_month, all_of(src_cols)) %>%
        rename(code_municip_distant = code_municip)
    names(distant_slice)[match(src_cols, names(distant_slice))] <- dst_cols

    panel <- panel %>%
        left_join(distant_slice, by = c("code_municip_distant", "date_month"))

    cat(sprintf("  ✓ threshold %2d: added %d distant lag columns\n", T, length(dst_cols)))
}


# ==============================================================================
# 5. CORRELATION DIAGNOSTICS (local vs distant)
# ==============================================================================

add("\n=== Local vs distant correlations (PM2.5 exceedance) ===")
cor_records <- list()
for (T in THRESHOLDS) {
    for (lg in c(1, 12)) {
        local_v   <- panel[[sprintf("pm25_exceed%d_dist_lag%dmo", T, lg)]]
        distant_v <- panel[[sprintf("pm25_exceed%d_distant_dist_lag%dmo", T, lg)]]
        if (is.null(local_v) || is.null(distant_v)) next
        ok <- complete.cases(local_v, distant_v)
        if (sum(ok) < 100) next
        rp <- cor(local_v[ok], distant_v[ok], method = "pearson")
        rs <- cor(local_v[ok], distant_v[ok], method = "spearman")
        cor_records[[length(cor_records) + 1]] <- tibble(
            threshold = T, lag = lg, pearson = rp, spearman = rs, n = sum(ok)
        )
        add("  T=%2d lag=%2d  Pearson=%+.3f  Spearman=%+.3f  (n=%d)",
            T, lg, rp, rs, sum(ok))
    }
}


# ==============================================================================
# 6. EXAMPLE-PAIRS MAP
# ==============================================================================

cat("\nDrawing example pairs map...\n")
set.seed(42)
sample_idx <- sample(seq_len(nrow(pair_lookup)),
    size = min(N_EXAMPLES, nrow(pair_lookup))
)
example_pairs <- pair_lookup[sample_idx, ]

cent_ll <- centroids %>% select(code_municip, lat, lon)
example_lines <- example_pairs %>%
    left_join(cent_ll, by = "code_municip") %>%
    rename(lat_a = lat, lon_a = lon) %>%
    left_join(cent_ll, by = c("code_municip_distant" = "code_municip")) %>%
    rename(lat_b = lat, lon_b = lon)

p_map <- ggplot() +
    geom_point(data = centroids, aes(x = lon, y = lat),
        size = 0.15, color = "grey80"
    ) +
    geom_segment(data = example_lines,
        aes(x = lon_a, y = lat_a, xend = lon_b, yend = lat_b),
        color = "#2166AC", alpha = 0.8, linewidth = 0.6
    ) +
    geom_point(data = example_lines, aes(x = lon_a, y = lat_a),
        color = "#B2182B", size = 1.4
    ) +
    geom_point(data = example_lines, aes(x = lon_b, y = lat_b),
        color = "#1B7837", size = 1.4
    ) +
    coord_quickmap() +
    labs(
        title = sprintf("Example distant-municipality pairs (n = %d)", nrow(example_pairs)),
        subtitle = "Red = source municipality, Green = farthest pair",
        x = "Longitude", y = "Latitude"
    ) +
    theme_project()

ggsave(file.path(out_dir, "distant_pairs_examples.pdf"),
    p_map, width = 7, height = 7, dpi = 200
)


# ==============================================================================
# 6b. DIAGNOSTICS PLOT (distance distribution + correlation bars)
# ==============================================================================

cat("Drawing diagnostics plot...\n")

# Distance histogram with cutoff reference lines
p_hist <- ggplot(pair_lookup, aes(x = dist_km)) +
    geom_histogram(bins = 50, fill = "#2166AC", color = "white", linewidth = 0.2) +
    geom_vline(xintercept = c(1000, 1500, 2000, 2500, 3000),
        linetype = "dashed", color = "grey40", linewidth = 0.3
    ) +
    labs(
        title = "Distance to farthest municipality",
        subtitle = sprintf("n = %d pairs | min = %.0f km | median = %.0f km | max = %.0f km",
            nrow(pair_lookup),
            min(pair_lookup$dist_km, na.rm = TRUE),
            median(pair_lookup$dist_km, na.rm = TRUE),
            max(pair_lookup$dist_km, na.rm = TRUE)
        ),
        x = "Distance (km)", y = "Number of municipalities"
    ) +
    theme_project()

# Correlation bars (Pearson + Spearman, faceted by lag)
if (length(cor_records) > 0) {
    cor_df <- bind_rows(cor_records) %>%
        tidyr::pivot_longer(c(pearson, spearman),
            names_to = "method", values_to = "correlation"
        ) %>%
        mutate(
            method   = tools::toTitleCase(method),
            lag_lab  = sprintf("lag %d mo", lag),
            thr_lab  = factor(threshold, levels = sort(unique(threshold)))
        )

    p_cor <- ggplot(cor_df, aes(x = thr_lab, y = correlation, fill = method)) +
        geom_col(position = position_dodge(width = 0.7), width = 0.6) +
        geom_hline(yintercept = 0, color = "grey30", linewidth = 0.3) +
        facet_wrap(~ lag_lab) +
        scale_fill_manual(values = c("Pearson" = "#2166AC", "Spearman" = "#B2182B")) +
        coord_cartesian(ylim = c(-0.3, 0.5)) +
        labs(
            title = "Local vs distant PM2.5 exceedance correlations",
            subtitle = "Should be close to zero under a valid negative control",
            x = "Exceedance threshold", y = "Correlation",
            fill = NULL
        ) +
        theme_project() +
        theme(legend.position = "bottom")

    p_diag <- patchwork::wrap_plots(p_hist, p_cor, ncol = 1, heights = c(1, 1.2))
} else {
    p_diag <- p_hist
}

ggsave(file.path(out_dir, "distant_pairs_diagnostics.pdf"),
    p_diag, width = 8, height = 9, dpi = 200
)


# ==============================================================================
# 7. SAVE
# ==============================================================================

cat("\nWriting outputs...\n")

saveRDS(pair_lookup, file.path(out_dir, "distant_pairs_lookup.rds"))
writeLines(diag_lines, file.path(out_dir, "distant_pairs_diagnostics.txt"))

panel_out <- file.path(out_dir,
    sprintf("panel_with_distant_pm25_%s.rds", PM25_SOURCE)
)
saveRDS(panel, panel_out)

cat(sprintf("✓ Lookup           : %s\n",
    file.path(out_dir, "distant_pairs_lookup.rds")))
cat(sprintf("✓ Diagnostics txt  : %s\n",
    file.path(out_dir, "distant_pairs_diagnostics.txt")))
cat(sprintf("✓ Diagnostics plot : %s\n",
    file.path(out_dir, "distant_pairs_diagnostics.pdf")))
cat(sprintf("✓ Example map      : %s\n",
    file.path(out_dir, "distant_pairs_examples.pdf")))
cat(sprintf("✓ Augmented panel  : %s\n", panel_out))
cat("\n==============================================================\n")
cat("✓ DISTANT PAIRING DONE\n")
cat("==============================================================\n")
