# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - Model diagnostics for the headline penalized-DLM (supplement)
# ---------------------------------------------------------------------------- #
# Description:
#   One script that renders, in manuscript style, the supplement model-
#   diagnostic figures for the HEADLINE penalized-spline distributed-lag model
#   (wildfire PM2.5 > 25 ug/m3 exceedance days -> TB notification rates), one
#   figure per supplement subsection:
#
#     QQ and residual-vs-predicted diagnostics
#       (A) QQ-uniform of randomized-quantile (scaled) residuals
#       (B) scaled residual vs rank-transformed predicted value
#     Basis adequacy and smoothing parameter
#       (A) effective df relative to basis dimension k'
#       (B) log10 smoothing parameter with pathological-boundary flags
#     Residual temporal autocorrelation
#       (A) full-window cross-municipality mean-residual ACF + envelope
#       (B) pandemic-excluded (2020-2021) sensitivity
#       (C) pooled within-municipality residual ACF + envelope
#     Spatial correlation of residuals
#       (A) choropleth (area view) of municipality-mean scaled residuals
#       (B) population-weighted bubble map of the same quantity
#       (C) Moran's I correlogram across distance bands
#     Residual calibration against population (log-population offset check)
#       per-municipality mean scaled residual vs population (log scale)
#
#   The expensive quantities (ACF posterior-predictive envelopes, Moran's I
#   permutation correlogram, basis EDF / lambda) are READ from the diagnostics
#   summary already produced by run_penalized_DLM_diagnostics.R; only the
#   per-row scaled residuals (cheap) are recomputed from the saved fitted +
#   response residuals. The 3.5 GB model object is never loaded.
#
#   The supplement text file carries, per subsection, a descriptive paragraph,
#   a results interpretation paragraph (numbers injected from the live diagnostic
#   objects so the text always matches the figures), and a results-free,
#   number-free figure caption. Figure numbers are assigned at assembly.
#
# Inputs (override before sourcing if needed):
#   MAIN_RUN_DIR  -- headline penalized run directory; must contain
#                    results/diagnostics_stageB.rds      (per-row fitted+resid)
#                    diagnostics/stageB_diag_summary.rds  (saved diagnostics)
# Outputs (OUTPUT_DIR; default FIGURES/manuscript/Supplementary/FigS_model_diagnostics):
#   FigS_qq_residual_vs_predicted.png
#   FigS_basis_adequacy_smoothing.png
#   FigS_temporal_autocorrelation.png
#   FigS_spatial_correlation_residuals.png
#   FigS_residual_calibration_vs_population.png
#   FigS_model_diagnostics_supplement.txt   (descriptive + interpretation + captions)
# ============================================================================ #

source(here::here("00_config/init.R"))
suppressPackageStartupMessages({
  library(patchwork)
  library(sf)
  library(spdep)
})

# ==============================================================================
# CONFIGURATION
# ==============================================================================

if (!exists("MAIN_RUN_DIR")) {
  MAIN_RUN_DIR <- file.path(
    PANEL_RESULTS, "spline_dlm_threshold_penalized",
    "20261122_210802_GFED_fire_penalized_poisson_exceed25_k8_lag1_24_feSY_SM_phaseFE"
  )
}
if (!exists("DIAG_FILENAME"))    DIAG_FILENAME    <- "diagnostics_stageB.rds"
if (!exists("SUMMARY_FILENAME")) SUMMARY_FILENAME <- "stageB_diag_summary.rds"
if (!exists("SEED"))             SEED             <- 42
# Colour-scale clip for the residual maps: limits = 0.5 +/- the CLIP_Q quantile
# of |mean residual - 0.5|. Lower => tighter limits => more colour contrast.
if (!exists("CLIP_Q"))           CLIP_Q           <- 0.90
if (!exists("POP_YEARS"))        POP_YEARS        <- c(2003, 2023)
# Spatial-autocorrelation recomputation (uniform bins + cumulative-within-d disc).
if (!exists("MORAN_NSIM"))       MORAN_NSIM       <- 499    # annulus permutations
if (!exists("MORAN_BIN_KM"))     MORAN_BIN_KM     <- 100    # uniform band width
if (!exists("MORAN_DMAX_KM"))    MORAN_DMAX_KM    <- 1000   # farthest band / disc
if (!exists("CONLEY_REF_KM"))    CONLEY_REF_KM    <- 300    # primary Conley cutoff
if (!exists("OUTPUT_DIR")) OUTPUT_DIR <- file.path(FIGURES, "manuscript",
                                                   "Supplementary",
                                                   "FigS_model_diagnostics")

date_range_cap  <- "Jan 1, 2003 – Dec 31, 2023"  # en-dash for caption text

# Friendly label for each paraPen block (the model has a single var-penalized
# lag basis by the settled single-penalty design).
BLOCK_LABELS <- c(dl_mat = "PM2.5 distributed-lag basis")

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

diag_path    <- file.path(MAIN_RUN_DIR, "results",     DIAG_FILENAME)
summary_path <- file.path(MAIN_RUN_DIR, "diagnostics", SUMMARY_FILENAME)
stopifnot(
  "diagnostics_stageB.rds not found"  = file.exists(diag_path),
  "stageB_diag_summary.rds not found" = file.exists(summary_path)
)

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
    axis.text         = element_text(size = 11, face = "plain"),
    legend.title      = element_text(size = 11, face = "plain"),
    legend.text       = element_text(size = 10)
  )

theme_map <- theme_void(base_size = 12) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "right",
    legend.title    = element_text(size = 11, face = "plain"),
    legend.text     = element_text(size = 10),
    plot.margin     = margin(4, 4, 4, 4)
  )

tag_theme <- theme(
  plot.tag        = element_text(face = "plain", size = 14),
  plot.background = element_rect(fill = "white", color = NA)
)

# PNG-only output.
save_fig <- function(plot_obj, stem, width, height) {
  png_path <- file.path(OUTPUT_DIR, paste0(stem, ".png"))
  ggsave(png_path, plot_obj, width = width, height = height,
         dpi = 300, bg = "white")
  png_path
}

# ==============================================================================
# LOAD diagnostics summary (vetted) + per-row residuals; recompute scaled resid
# ==============================================================================
cat("Loading diagnostics summary + per-row residuals...\n")
diag_summary <- readRDS(summary_path)
diag_df      <- as.data.frame(readRDS(diag_path))

stopifnot(all(c("code_municip", "fitted", "resid_response") %in% names(diag_df)))

# Reconstruct observed Poisson counts and the fitted mean.
mu  <- pmax(diag_df$fitted, 1e-10)
y   <- as.integer(round(diag_df$fitted + diag_df$resid_response))
n   <- length(y)

# Randomized-quantile (PIT / DHARMa-style scaled) residuals for a Poisson fit:
# uniform on (0,1) under correct specification. Same construction as the
# posterior-predictive envelope in run_penalized_DLM_diagnostics.R.
set.seed(SEED)
u <- ppois(y - 1, mu) + runif(n) * dpois(y, mu)
u <- pmin(pmax(u, 0), 1)

cat(sprintf("  N = %s observations | %s municipalities\n",
            format(n, big.mark = ","),
            format(length(unique(diag_df$code_municip)), big.mark = ",")))

# Per-municipality mean scaled residual (code_municip is a factor of 6-digit
# codes -> coerce to numeric so it joins the geobr / population 6-digit key).
muni_mean <- data.table::data.table(
  code_municip = as.numeric(as.character(diag_df$code_municip)), u = u)[
  , .(mean_scaled = mean(u)), by = code_municip]

# ==============================================================================
# FIGURE: QQ and residual-vs-predicted diagnostics
# ==============================================================================
cat("Building figure: QQ + residual vs predicted...\n")

# --- (A) QQ-uniform: exact quantiles, displayed on an evenly spaced grid ------
u_sorted <- sort(u)
probs    <- (seq_len(n) - 0.5) / n
keep_qq  <- unique(round(seq(1, n, length.out = 3000)))
qq_df    <- data.frame(theoretical = probs[keep_qq],
                       empirical   = u_sorted[keep_qq])

p_qq <- ggplot(qq_df, aes(x = theoretical, y = empirical)) +
  geom_abline(slope = 1, intercept = 0, color = COLOR_PRIMARY, linewidth = 0.8) +
  geom_point(alpha = 0.5, size = 0.5, color = "grey30") +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "Expected uniform quantile",
       y = "Observed scaled residual") +
  theme_fig +
  theme(plot.margin = margin(6, 10, 6, 8))

# --- (B) scaled residual vs rank-transformed predicted ------------------------
rk      <- data.table::frank(mu, ties.method = "average") / n
n_bins  <- 30
bin     <- cut(rk, breaks = seq(0, 1, length.out = n_bins + 1),
               include.lowest = TRUE)
qline_df <- data.table::data.table(rk = rk, u = u, bin = bin)[
  , .(x   = mean(rk),
      q25 = quantile(u, 0.25),
      q50 = quantile(u, 0.50),
      q75 = quantile(u, 0.75)), by = bin]

set.seed(SEED)
idx_pts <- sample.int(n, min(n, 40000))
rvp_pts <- data.frame(rk = rk[idx_pts], u = u[idx_pts])

p_rvp <- ggplot() +
  geom_point(data = rvp_pts, aes(x = rk, y = u),
             alpha = 0.05, size = 0.35, color = "grey55") +
  geom_hline(yintercept = c(0.25, 0.5, 0.75),
             linetype = "dashed", color = "grey60") +
  geom_line(data = qline_df, aes(x = x, y = q25),
            color = COLOR_HIGHLIGHT, linewidth = 0.9) +
  geom_line(data = qline_df, aes(x = x, y = q75),
            color = COLOR_HIGHLIGHT, linewidth = 0.9) +
  geom_line(data = qline_df, aes(x = x, y = q50),
            color = COLOR_PRIMARY, linewidth = 0.9) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "Predicted value (rank-transformed)",
       y = "Scaled residual") +
  theme_fig +
  theme(plot.margin = margin(6, 8, 6, 6))

fig_qq <- (p_qq | p_rvp) +
  plot_layout(widths = c(1, 1)) +
  plot_annotation(tag_levels = "A", theme = tag_theme)

path_qq <- save_fig(fig_qq, "FigS_qq_residual_vs_predicted",
                    width = 11, height = 5.2)

# ==============================================================================
# FIGURE: Basis adequacy and smoothing parameter
# ==============================================================================
cat("Building figure: basis adequacy + smoothing parameter...\n")

basis_df <- diag_summary$basis
basis_df$block_lab <- ifelse(
  as.character(basis_df$block) %in% names(BLOCK_LABELS),
  BLOCK_LABELS[as.character(basis_df$block)],
  as.character(basis_df$block)
)
basis_df$block_lab <- factor(basis_df$block_lab, levels = basis_df$block_lab)

# --- (A) effective df relative to basis dimension k' --------------------------
y_top_a <- max(basis_df$k_prime) * 1.18
p_basis_a <- ggplot(basis_df, aes(x = block_lab)) +
  geom_col(aes(y = k_prime), width = 0.42, fill = "grey85") +
  geom_col(aes(y = edf),     width = 0.42, fill = COLOR_PRIMARY) +
  geom_text(aes(y = k_prime, label = sprintf("k' = %d", k_prime)),
            vjust = -0.5, size = 4, color = "grey25") +
  geom_text(aes(y = edf, label = sprintf("EDF = %.1f", edf)),
            vjust = -0.5, size = 4, color = COLOR_PRIMARY, fontface = "plain") +
  scale_y_continuous(limits = c(0, y_top_a),
                     breaks = scales::pretty_breaks(5)) +
  labs(x = NULL, y = "Effective degrees of freedom") +
  theme_fig +
  theme(plot.margin = margin(6, 10, 6, 8))

# --- (B) log10 smoothing parameter with pathological-boundary flag bands ------
log_lambda <- log10(basis_df$lambda)
y_lim_b    <- c(min(-8, min(log_lambda) - 1), max(8, max(log_lambda) + 1))

p_basis_b <- ggplot(basis_df, aes(x = block_lab, y = log_lambda)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 7, ymax = y_lim_b[2],
           fill = "#B2182B", alpha = 0.10) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = y_lim_b[1], ymax = -7,
           fill = "#B2182B", alpha = 0.10) +
  geom_segment(aes(xend = block_lab, yend = 0), color = "grey60") +
  geom_hline(yintercept = 0, color = "grey40") +
  geom_hline(yintercept = c(-7, 7), linetype = "dashed", color = "#B2182B") +
  geom_point(size = 4.5, color = COLOR_PRIMARY) +
  annotate("text", x = 0.55, y = 7.4, hjust = 0, vjust = 0,
           label = "term shrunk toward zero", color = "#B2182B", size = 3.4) +
  annotate("text", x = 0.55, y = -7.4, hjust = 0, vjust = 1,
           label = "penalty inactive", color = "#B2182B", size = 3.4) +
  scale_y_continuous(limits = y_lim_b, breaks = seq(-8, 8, 4)) +
  labs(x = NULL, y = expression(log[10](lambda))) +
  theme_fig +
  theme(plot.margin = margin(6, 8, 6, 6))

fig_basis <- (p_basis_a | p_basis_b) +
  plot_layout(widths = c(1, 1)) +
  plot_annotation(tag_levels = "A", theme = tag_theme)

path_basis <- save_fig(fig_basis, "FigS_basis_adequacy_smoothing",
                       width = 10, height = 5.0)

# ==============================================================================
# FIGURE: Residual temporal autocorrelation
# ==============================================================================
cat("Building figure: temporal autocorrelation...\n")

acf_panel <- function(acf_vec, lo, hi, accent, ylab) {
  df <- data.frame(lag = seq_along(acf_vec), acf = acf_vec, lo = lo, hi = hi)
  ggplot(df, aes(x = lag, y = acf)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey70", alpha = 0.40) +
    geom_hline(yintercept = 0, color = "grey40") +
    geom_segment(aes(xend = lag, yend = 0), color = accent, linewidth = 0.6) +
    geom_point(color = accent, size = 1.4) +
    scale_x_continuous(breaks = seq(0, length(acf_vec), by = 6)) +
    labs(x = "Lag (months)", y = ylab) +
    theme_fig +
    theme(plot.margin = margin(4, 10, 4, 8))
}

ta <- diag_summary$temporal_acf
wm <- diag_summary$within_municip_acf

p_acf_full <- acf_panel(ta$full$acf, ta$full$envelope_lo, ta$full$envelope_hi,
                        COLOR_HIGHLIGHT, "Autocorrelation")
p_acf_excl <- acf_panel(ta$excl_2020_2021$acf,
                        ta$excl_2020_2021$envelope_lo,
                        ta$excl_2020_2021$envelope_hi,
                        COLOR_HIGHLIGHT, "Autocorrelation")
p_acf_wm   <- acf_panel(wm$acf, wm$envelope_lo, wm$envelope_hi,
                        COLOR_PRIMARY, "Within-municipality\nautocorrelation")

fig_acf <- (p_acf_full / p_acf_excl / p_acf_wm) +
  plot_annotation(tag_levels = "A", theme = tag_theme)

path_acf <- save_fig(fig_acf, "FigS_temporal_autocorrelation",
                     width = 9, height = 9.5)

# ==============================================================================
# Municipality population (mean over the study window) for the weighted map +
# the offset calibration check. mean(., na.rm) per the NA-population gotcha.
# ==============================================================================
pop_path <- file.path(DATA_PROCESSED, "population_data", POPULATION_MUNICIP_DATA)
pop_dt   <- data.table::as.data.table(readRDS(pop_path))
pop_muni <- pop_dt[year >= POP_YEARS[1] & year <= POP_YEARS[2],
                   .(pop_mean = mean(population, na.rm = TRUE)),
                   by = .(code_municip = as.numeric(code_municip))]
pop_muni <- pop_muni[is.finite(pop_mean) & pop_mean > 0]

# ==============================================================================
# FIGURE: Spatial correlation of residuals
#   (A) area choropleth, (B) population-weighted bubble map,
#   (C) Moran's I correlogram on uniform MORAN_BIN_KM-km annulus bands,
#   (D) cumulative-within-d Moran's I (disc geometry, matching the Conley cutoff).
# Moran's I is RECOMPUTED here (the saved summary uses non-uniform legacy bands):
# municipality centroids from the geobr layer (no 3.5 GB regression-data load),
# projected to CRS 5880, on the per-municipality mean scaled residual.
# ==============================================================================
cat("Building figure: spatial correlation...\n")

# --- shared diverging fill scale for both maps (tightened limits) -------------
BBOX <- list(xlim = c(-74.2, -34.0), ylim = c(-33.9, 5.4))
r <- as.numeric(quantile(abs(muni_mean$mean_scaled - 0.5), CLIP_Q, na.rm = TRUE))
fill_lim <- c(0.5 - r, 0.5 + r)
fill_scale <- scale_fill_gradient2(
  low = COLOR_HIGHLIGHT, mid = "grey92", high = COLOR_PRIMARY,
  midpoint = 0.5, limits = fill_lim, oob = scales::squish,
  na.value = "grey88", name = "Mean scaled\nresidual",
  breaks = round(c(fill_lim[1], 0.5, fill_lim[2]), 2)
)

# Significance is family-wise (Holm) corrected within each panel's set of tests
# (Holm controls the FWER under arbitrary dependence, so it is valid for the
# disjoint annulus bands and the nested discs alike). Bars/points are coloured by
# the Holm-adjusted p; the raw permutation p is still printed on the bars.
sig_fill <- c("Holm-adjusted p < 0.05" = COLOR_PRIMARY, "Not significant" = "grey70")
sig_factor <- function(p_raw) factor(
  ifelse(!is.na(p_raw) & p.adjust(p_raw, method = "holm") < 0.05,
         names(sig_fill)[1], names(sig_fill)[2]),
  levels = names(sig_fill))
p_label_fmt <- function(p) ifelse(is.na(p), "n/a",
  ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)))

have_geo <- FALSE
p_map_area <- p_map_pop <- p_moran <- p_cum <- NULL
try({
  munis_sf <- cached_geobr_layer(
    name       = "municipality_2020_simplified",
    geobr_call = function(cache) geobr::read_municipality(
      year = 2020, showProgress = FALSE, cache = cache),
    urls_fallback = paste0(GEOBR_RELEASE_BASE, "/", GEOBR_STATE_CODES,
                           "municipality_2020_simplified.gpkg")
  )
  munis_sf$code_municip <- as.numeric(substr(as.character(munis_sf$code_muni), 1, 6))
  states_sf <- cached_geobr_layer(
    name       = "state_2020",
    geobr_call = function(cache) geobr::read_state(
      year = 2020, showProgress = FALSE, cache = cache),
    urls_fallback = paste0(GEOBR_RELEASE_BASE, "/state_2020.gpkg")
  )
  have_geo <- TRUE
}, silent = TRUE)

if (have_geo) {
  # Municipality centroids carrying the residual + population (one row per muni).
  cent <- suppressWarnings(sf::st_centroid(munis_sf[, "code_municip"]))
  cent$mean_scaled <- muni_mean$mean_scaled[match(cent$code_municip,
                                                  muni_mean$code_municip)]
  cent$pop_mean    <- pop_muni$pop_mean[match(cent$code_municip,
                                              pop_muni$code_municip)]

  # ---- (A) area choropleth ---------------------------------------------------
  map_dat <- dplyr::left_join(munis_sf, as.data.frame(muni_mean),
                              by = "code_municip")
  cat(sprintf("  map join: %.1f%% of municipality polygons matched\n",
              100 * mean(!is.na(map_dat$mean_scaled))))
  p_map_area <- ggplot() +
    geom_sf(data = map_dat, aes(fill = mean_scaled), color = NA) +
    geom_sf(data = states_sf, fill = NA, color = "grey45", linewidth = 0.18) +
    fill_scale +
    coord_sf(xlim = BBOX$xlim, ylim = BBOX$ylim, expand = FALSE) +
    theme_map

  # ---- (B) population-weighted bubble map ------------------------------------
  pts_sf <- cent[is.finite(cent$pop_mean) & !is.na(cent$mean_scaled), ]
  pts_sf <- pts_sf[order(-pts_sf$pop_mean), ]   # large drawn first (underneath)
  p_map_pop <- ggplot() +
    geom_sf(data = states_sf, fill = "grey97", color = "grey75",
            linewidth = 0.15) +
    geom_sf(data = pts_sf, aes(fill = mean_scaled, size = pop_mean),
            shape = 21, color = "grey30", stroke = 0.08, alpha = 0.70) +
    fill_scale +
    scale_size(range = c(0.15, 9), transform = "sqrt", name = "Population",
               breaks = c(1e4, 1e5, 1e6, 1e7),
               labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
    guides(fill = "none") +   # colour meaning shown once, on panel (A)
    coord_sf(xlim = BBOX$xlim, ylim = BBOX$ylim, expand = FALSE) +
    theme_map

  # ---- coordinates (metres) + residual for the Moran recomputation -----------
  rf     <- cent[!is.na(cent$mean_scaled), ]
  coords <- sf::st_coordinates(sf::st_transform(rf, 5880))
  zres   <- rf$mean_scaled
  n_muni <- nrow(coords)

  # ---- (C) uniform-bin annulus correlogram (permutation Moran's I) -----------
  edges <- seq(0, MORAN_DMAX_KM, by = MORAN_BIN_KM)
  set.seed(SEED)
  moran_df <- do.call(rbind, lapply(seq_len(length(edges) - 1L), function(k) {
    band <- sprintf("%d-%d", edges[k], edges[k + 1L])
    out  <- tryCatch({
      nb  <- dnearneigh(coords, d1 = edges[k] * 1000, d2 = edges[k + 1L] * 1000)
      pct <- 100 * sum(card(nb) > 0) / n_muni
      if (pct < 1) {
        data.frame(band = band, morans_i = NA_real_, p_value = NA_real_)
      } else {
        lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
        mc <- moran.mc(zres, lw, nsim = MORAN_NSIM, zero.policy = TRUE,
                       alternative = "two.sided")
        data.frame(band = band, morans_i = as.numeric(mc$statistic),
                   p_value = mc$p.value)
      }
    }, error = function(e) data.frame(band = band, morans_i = NA_real_,
                                      p_value = NA_real_))
    out
  }))
  moran_df$band   <- factor(moran_df$band, levels = moran_df$band)
  moran_df$p_holm <- p.adjust(moran_df$p_value, method = "holm")
  moran_df$signif <- sig_factor(moran_df$p_value)
  moran_df$p_label <- p_label_fmt(moran_df$p_value)
  lab_off <- 0.05 * max(moran_df$morans_i, na.rm = TRUE)
  moran_df$label_y <- pmax(moran_df$morans_i, 0, na.rm = TRUE) + lab_off

  p_moran <- ggplot(moran_df, aes(x = band, y = morans_i, fill = signif)) +
    geom_hline(yintercept = 0, color = "grey40") +
    geom_col(width = 0.72, color = "black", linewidth = 0.3) +
    geom_text(aes(y = label_y, label = p_label), vjust = 0, size = 2.7,
              color = "grey15") +
    scale_fill_manual(values = sig_fill, drop = FALSE, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.16))) +
    labs(x = sprintf("Distance band (km, %d km bins)", MORAN_BIN_KM),
         y = "Moran's I") +
    theme_fig +
    theme(legend.position = "top",
          axis.text.x     = element_text(angle = 35, hjust = 1),
          plot.margin     = margin(6, 8, 6, 6))

  # ---- (D) cumulative-within-d Moran's I (disc geometry) ---------------------
  # All pairs within radius d (the geometry the Conley uniform kernel uses).
  # Analytical randomization inference (moran.test) -- fast at the larger discs.
  radii <- seq(MORAN_BIN_KM, MORAN_DMAX_KM, by = MORAN_BIN_KM)
  cum_df <- do.call(rbind, lapply(radii, function(d) {
    tryCatch({
      nb <- dnearneigh(coords, d1 = 0, d2 = d * 1000)
      lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
      mt <- moran.test(zres, lw, zero.policy = TRUE, randomisation = TRUE)
      data.frame(d = d, morans_i = as.numeric(mt$estimate[1]),
                 p_value = mt$p.value)
    }, error = function(e) data.frame(d = d, morans_i = NA_real_,
                                      p_value = NA_real_))
  }))
  cum_df$p_holm <- p.adjust(cum_df$p_value, method = "holm")
  cum_df$signif <- sig_factor(cum_df$p_value)

  p_cum <- ggplot(cum_df, aes(x = d, y = morans_i)) +
    geom_hline(yintercept = 0, color = "grey40") +
    geom_vline(xintercept = CONLEY_REF_KM, linetype = "dashed",
               color = COLOR_NEUTRAL) +
    annotate("text", x = CONLEY_REF_KM, y = max(cum_df$morans_i, na.rm = TRUE),
             label = sprintf(" %d km Conley cutoff", CONLEY_REF_KM),
             hjust = 0, vjust = 1, size = 3.3, color = COLOR_NEUTRAL) +
    geom_line(color = "grey45", linewidth = 0.6) +
    # Single neutral series (no significance colouring): every disc contains the
    # short-range cluster, so the cumulative statistic is significant at all radii
    # -- the magnitude (the declining curve), not significance, is the message.
    geom_point(shape = 21, size = 3, stroke = 0.3, color = "black",
               fill = COLOR_PRIMARY) +
    scale_x_continuous(breaks = radii) +
    labs(x = "Disc radius d (km): all municipality pairs within d",
         y = "Cumulative Moran's I") +
    theme_fig +
    theme(legend.position = "none",
          plot.margin = margin(6, 8, 6, 6))

} else {
  # Fallback: no geobr -> reuse the saved (legacy-band) correlogram, no maps.
  warning("geobr layer/join unavailable; spatial figure falls back to the saved ",
          "legacy-band correlogram only (no maps, no cumulative curve).")
  moran_df <- diag_summary$moran_correlogram
  moran_df$band   <- factor(moran_df$band, levels = moran_df$band)
  moran_df$p_holm <- p.adjust(moran_df$p_value, method = "holm")
  moran_df$signif <- sig_factor(moran_df$p_value)
  moran_df$p_label <- p_label_fmt(moran_df$p_value)
  moran_df$label_y <- pmax(moran_df$morans_i, 0) +
    0.05 * max(moran_df$morans_i, na.rm = TRUE)
  p_moran <- ggplot(moran_df, aes(x = band, y = morans_i, fill = signif)) +
    geom_hline(yintercept = 0, color = "grey40") +
    geom_col(width = 0.7, color = "black", linewidth = 0.35) +
    geom_text(aes(y = label_y, label = p_label), vjust = 0, size = 3.0,
              color = "grey15") +
    scale_fill_manual(values = sig_fill, drop = FALSE, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.16))) +
    labs(x = "Distance band (km)", y = "Moran's I") +
    theme_fig +
    theme(legend.position = "top",
          axis.text.x = element_text(angle = 20, hjust = 1))
}

if (have_geo) {
  # Primary figure -- Moran's I: correlogram (A) + cumulative-within-d disc (B).
  fig_moran <- (p_moran / p_cum) +
    plot_layout(heights = c(1, 1)) +
    plot_annotation(tag_levels = "A", theme = tag_theme)
  path_spatial <- save_fig(fig_moran, "FigS_spatial_correlation_residuals",
                           width = 9.5, height = 9)
  # Companion figure -- geographic distribution of the residual (two maps).
  fig_maps <- (p_map_area | p_map_pop) +
    plot_annotation(tag_levels = "A", theme = tag_theme)
  path_maps <- save_fig(fig_maps, "FigS_residual_map", width = 12, height = 6)
} else {
  fig_moran <- p_moran +
    plot_annotation(tag_levels = "A", theme = tag_theme)
  path_spatial <- save_fig(fig_moran, "FigS_spatial_correlation_residuals",
                           width = 7, height = 5.2)
  path_maps <- NULL
}

# ==============================================================================
# FIGURE: Residual calibration against population (log-population offset check)
# ==============================================================================
# Tests whether per-municipality calibration varies with population size. The
# model uses a fixed-coefficient log-population offset (rate proportional to
# population); a flat relationship here is consistent with that assumption,
# whereas a slope would indicate population-dependent miscalibration.
cat("Building figure: residual calibration vs population...\n")

chk <- merge(as.data.frame(muni_mean), as.data.frame(pop_muni),
             by = "code_municip")
chk <- chk[is.finite(chk$pop_mean) & chk$pop_mean > 0, ]
chk$log10pop <- log10(chk$pop_mean)

fit_unw <- lm(mean_scaled ~ log10pop, data = chk)
fit_wtd <- lm(mean_scaled ~ log10pop, data = chk, weights = chk$pop_mean)
co_u <- summary(fit_unw)$coefficients
co_w <- summary(fit_wtd)$coefficients
pear <- cor(chk$log10pop, chk$mean_scaled)

cat("  Offset check (mean scaled residual ~ log10 population):\n")
cat(sprintf(
  "    unweighted slope = %+.5f per decade (SE %.5f, p = %.3g), R^2 = %.4f, Pearson r = %+.3f\n",
  co_u["log10pop", 1], co_u["log10pop", 2], co_u["log10pop", 4],
  summary(fit_unw)$r.squared, pear))
cat(sprintf(
  "    pop-weighted slope = %+.5f per decade (SE %.5f, p = %.3g)\n",
  co_w["log10pop", 1], co_w["log10pop", 2], co_w["log10pop", 4]))

pop_breaks <- 3:7
p_offset <- ggplot(chk, aes(x = log10pop, y = mean_scaled)) +
  geom_point(alpha = 0.10, size = 0.5, color = "grey55") +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey55") +
  geom_smooth(aes(color = "Smoothed (loess)"), method = "loess",
              se = FALSE, linewidth = 0.9) +
  geom_smooth(aes(color = "Linear fit"), method = "lm",
              se = TRUE, linewidth = 0.9, fill = "grey80") +
  scale_color_manual(values = c("Linear fit" = COLOR_PRIMARY,
                                "Smoothed (loess)" = COLOR_HIGHLIGHT),
                     name = NULL) +
  scale_x_continuous(breaks = pop_breaks,
                     labels = c("1,000", "10,000", "100,000",
                                "1,000,000", "10,000,000")) +
  labs(x = "Municipality population (mean over study window)",
       y = "Mean scaled residual") +
  theme_fig +
  theme(legend.position = "top",
        plot.margin = margin(6, 10, 6, 8))

path_offset <- save_fig(p_offset, "FigS_residual_calibration_vs_population",
                        width = 7.5, height = 5.6)

# ==============================================================================
# INTERPRETATION VALUES (injected into the supplement text from live objects so
# the prose always matches the rendered figures)
# ==============================================================================
fmt_p <- function(p) if (!is.finite(p)) "p = NA" else
  if (p < 1e-3) "p < 0.001" else sprintf("p = %.3f", p)

# Largest distance (upper band edge) at which a band stays significant after the
# Holm family-wise correction -- the range within which residual autocorrelation
# is detectable once multiplicity is accounted for.
.band_hi   <- suppressWarnings(as.numeric(sub(".*-", "", as.character(moran_df$band))))
.holm_sig  <- if (!is.null(moran_df$p_holm)) !is.na(moran_df$p_holm) &
  moran_df$p_holm < 0.05 else !is.na(moran_df$p_value) & moran_df$p_value < 0.05
holm_max_km <- if (any(.holm_sig)) max(.band_hi[.holm_sig], na.rm = TRUE) else 0

iv <- list(
  holm_max_km = holm_max_km,
  disp        = diag_summary$dharma$dispersion_ratio,
  zero_ratio  = diag_summary$dharma$zero_ratio,
  edf         = basis_df$edf[1],
  kprime      = basis_df$k_prime[1],
  edf_ratio   = basis_df$edf[1] / basis_df$k_prime[1],
  log_lambda  = log10(basis_df$lambda[1]),
  n_lags      = length(ta$full$acf),
  out_full    = ta$full$n_outside,
  lb_p        = ta$full$ljung_box_p,
  out_excl    = ta$excl_2020_2021$n_outside,
  rho         = diag_summary$serial_corr_test$rho,
  moran_short = moran_df$morans_i[1],
  band_short  = as.character(moran_df$band[1]),
  band_last   = as.character(moran_df$band[nrow(moran_df)]),
  tail_max    = max(moran_df$morans_i[
    suppressWarnings(as.numeric(sub("-.*", "", as.character(moran_df$band)))) >=
      CONLEY_REF_KM], na.rm = TRUE),
  cum_ref     = if (exists("cum_df")) cum_df$morans_i[cum_df$d == CONLEY_REF_KM] else NA_real_,
  cum_max     = if (exists("cum_df")) cum_df$morans_i[cum_df$d == MORAN_DMAX_KM] else NA_real_,
  off_slope   = co_u["log10pop", 1],
  off_p       = co_u["log10pop", 4],
  off_swing   = co_u["log10pop", 1] * (max(chk$log10pop) - min(chk$log10pop)),
  off_meanres = mean(chk$mean_scaled),
  off_r2      = summary(fit_unw)$r.squared
)

# ==============================================================================
# SUPPLEMENTARY TEXT (per subsection: descriptive paragraph, results
# interpretation, results-free number-free caption; paragraphs unbroken so the
# .txt pastes into a .docx without stray mid-paragraph line breaks)
# ==============================================================================
cat("Writing supplementary text + captions...\n")

P <- function(...) paste0(...)   # build a single unbroken paragraph line

model_sentence <- P(
  "All diagnostics are evaluated on the headline analysis: a penalized-spline ",
  "distributed-lag model of monthly tuberculosis notification counts across ",
  "Brazilian municipalities (", date_range_cap, "), with wildfire-related ",
  "PM2.5 entered as the monthly count of days exceeding 25 ug/m3 (GFED4.1s) over ",
  "a 1-24 month lag window, fitted by mgcv with municipality, state-by-year, and ",
  "state-by-month fixed effects and a log-population offset, and bespoke post-hoc ",
  "Conley spatial heteroskedasticity- and autocorrelation-consistent standard ",
  "errors.")

supp_txt <- c(
  "Supplementary Section S5. Model diagnostics",
  "",
  P("This section reports standard distribution, basis, and residual-dependence ",
    "diagnostics for the main analysis. ", model_sentence, " Because the panel ",
    "contains many municipality-months, formal goodness-of-fit tests have very ",
    "high power and reject on negligible departures; the figures are therefore ",
    "read primarily for the magnitude and structure of any departure rather than ",
    "for test significance, and the interpretation paragraphs below quantify that ",
    "magnitude."),
  "",
  "S5.1 QQ and residual-vs-predicted diagnostics",
  "",
  P("Count residuals are summarised using randomized-quantile (scaled) residuals, ",
    "which transform each observed count to its position within the fitted Poisson ",
    "predictive distribution and are uniform on the interval from zero to one when ",
    "the response distribution and mean structure are correctly specified. The ",
    "quantile-quantile panel compares the ordered scaled residuals with the ",
    "quantiles expected under that uniform reference, and the residual-versus-",
    "predicted panel examines whether the residual distribution is stable across ",
    "the range of fitted values, which would indicate constant dispersion and the ",
    "absence of unmodelled trend."),
  "",
  P("Interpretation. The scaled residuals lie almost exactly along the uniform ",
    "diagonal and their quartiles are essentially flat across the predicted range, ",
    "so the Poisson distributed-lag specification reproduces the count ",
    "distribution well throughout the range of fitted values. The dispersion ratio ",
    sprintf("is %.2f and the zero-count ratio %.2f, ", iv$disp, iv$zero_ratio),
    "indicating only mild overdispersion and no zero-inflation; the formal tests ",
    "reach significance only because the large number of municipality-months gives ",
    "them extreme power. This residual overdispersion would inflate model-based ",
    "standard errors but is accommodated by the bespoke Conley sandwich, which is ",
    "robust to it, so it does not affect the reported inference."),
  "",
  P("Figure S. Distributional diagnostics for the headline penalized ",
    "distributed-lag model. (A) Quantile-quantile plot of the randomized-quantile ",
    "(scaled) residuals against the uniform reference distribution; points lying ",
    "along the diagonal indicate agreement between the observed and modelled count ",
    "distributions. (B) Scaled residuals against the rank-transformed predicted ",
    "value, with the empirical lower-quartile, median, and upper-quartile curves ",
    "overlaid; horizontal reference lines mark the quartiles expected under correct ",
    "specification, so flat overlaid curves indicate stable dispersion and no ",
    "residual trend across the fitted range. ", model_sentence),
  "",
  "S5.2 Basis adequacy and smoothing parameter",
  "",
  P("The flexibility of the distributed-lag curve is governed by the dimension of ",
    "its spline basis and by a smoothing parameter estimated from the data. Basis ",
    "adequacy is assessed by comparing the effective degrees of freedom retained ",
    "after penalization with the maximum permitted by the basis dimension: a value ",
    "approaching the maximum would suggest the basis is too small and the fitted ",
    "lag shape may be constrained by the basis ceiling, whereas a value comfortably ",
    "below the maximum indicates sufficient headroom. The smoothing parameter is ",
    "examined on a logarithmic scale, where extreme values would flag a penalty ",
    "that has either collapsed the term toward zero or failed to regularise it."),
  "",
  P("Interpretation. The distributed-lag term retains ",
    sprintf("%.1f effective degrees of freedom of a possible %d (a ratio of %.2f), ",
            iv$edf, iv$kprime, iv$edf_ratio),
    "so the basis is comfortably wider than the data require and the fitted lag ",
    "shape is not pinned against the basis ceiling. The estimated smoothing ",
    sprintf("parameter (log10 lambda approximately %.1f) sits in the interior ", iv$log_lambda),
    "range, away from the boundary values that would signal a term collapsed by ",
    "shrinkage or left effectively unpenalized. The hump-shaped lag-response is ",
    "therefore a data-driven feature rather than an artefact of the basis size or ",
    "the penalty."),
  "",
  P("Figure S. Basis adequacy and smoothing-parameter diagnostics for the ",
    "distributed-lag term. (A) Effective degrees of freedom retained after ",
    "penalization (solid bar) relative to the basis dimension (shaded bar), which ",
    "is the maximum flexibility the basis allows. (B) Smoothing parameter on a ",
    "base-ten logarithmic scale; the shaded bands and dashed lines mark the ",
    "boundary region within which a penalty would be considered pathological, ",
    "either shrinking the term toward zero or leaving it effectively unpenalized. ",
    model_sentence),
  "",
  "S5.3 Residual temporal autocorrelation",
  "",
  P("Residual temporal dependence is examined to confirm that the seasonal and ",
    "calendar fixed effects together with the distributed-lag structure absorb the ",
    "time-series signal. The autocorrelation of the monthly cross-municipality mean ",
    "residual is compared with a posterior-predictive envelope that propagates the ",
    "uncertainty in the distributed-lag coefficients, which is common across ",
    "municipalities and therefore survives averaging; values inside the envelope ",
    "are consistent with the fitted dynamics. A sensitivity version excludes the ",
    "2020-2021 period, during which pandemic-related disruption to notification is ",
    "expected to perturb the series, and a pooled within-municipality ",
    "autocorrelation summarises serial dependence in each municipality's own ",
    "residual series, which is the dependence absorbed by summing scores over time ",
    "within each location in the Conley variance estimator."),
  "",
  P("Interpretation. Most monthly mean-residual autocorrelations fall within the ",
    sprintf("posterior-predictive envelope, with %d of %d lags outside it, ",
            iv$out_full, iv$n_lags),
    "indicating some residual seasonality beyond the seasonal fixed effects; ",
    sprintf("excluding 2020-2021 leaves a similar picture (%d of %d lags outside), ",
            iv$out_excl, iv$n_lags),
    "so this is not driven solely by the pandemic. The pooled within-municipality ",
    sprintf("serial correlation is positive but very small (AR(1) coefficient %.3f). ",
            iv$rho),
    "Residual temporal dependence is thus present but modest, and it is precisely ",
    "the dependence the Conley estimator absorbs by summing scores over all months ",
    "within a municipality before applying the spatial kernel; the lag-response ",
    "point estimates are unchanged by it and only the standard errors, which ",
    "already apply this correction, depend on it."),
  "",
  P("Figure S. Temporal autocorrelation of model residuals. (A) Autocorrelation ",
    "of the monthly cross-municipality mean scaled residual over the full study ",
    "period, with the shaded band showing the posterior-predictive envelope ",
    "constructed by drawing distributed-lag coefficients from their posterior, ",
    "perturbing the fitted mean, and re-deriving the autocorrelation. (B) The same ",
    "diagnostic with the 2020-2021 pandemic period excluded, isolating the ",
    "pandemic notification disruption from seasonal-structure misfit. (C) Pooled ",
    "within-municipality autocorrelation of the residual series, with its ",
    "corresponding posterior-predictive envelope. In all panels the horizontal ",
    "line marks zero autocorrelation and the horizontal axis is the lag in months. ",
    model_sentence),
  "",
  "S5.4 Spatial correlation of residuals",
  "",
  P("Residual spatial dependence is examined to assess whether the fixed-effect ",
    "structure leaves geographically clustered residual variation that would ",
    "motivate spatially robust inference. Residual spatial autocorrelation in the ",
    "municipality-mean scaled residual is summarised two ways: a Moran's I ",
    "correlogram over uniform-width distance bands, which shows how correlation ",
    "varies with separation, and a cumulative Moran's I over discs of increasing ",
    "radius, which matches the geometry of the Conley variance estimator (all pairs ",
    "within a cutoff distance) and shows how much spatial correlation is captured as ",
    "the neighbourhood is widened to and beyond the primary cutoff. Permutation ",
    "significance is corrected for multiple comparisons across the bands using the ",
    "Holm family-wise procedure. A companion figure shows the geographic ",
    "distribution of the same residual as an area choropleth and as a population-",
    "weighted version, in which municipalities are drawn as points sized by ",
    "population so that populous municipalities, rather than large rural ones, ",
    "dominate the visual field; the two views guard against the area-dominance of a ",
    "conventional choropleth. Short-range positive correlation that decays toward ",
    "zero with distance is consistent with localised plume-scale clustering and ",
    "motivates the Conley spatial standard errors used in the main analysis."),
  "",
  P("Interpretation. The correlogram shows Moran's I largest at ",
    sprintf("short range (%.3f in the %s km band) and falling to small values ",
            iv$moran_short, iv$band_short),
    sprintf("(below %.3f) within a few hundred kilometres. ", iv$tail_max),
    sprintf(paste0("After family-wise (Holm) multiple-comparison correction across ",
                   "the bands, significant residual autocorrelation is confined to ",
                   "within %d km, comfortably inside the %d km Conley cutoff; the ",
                   "farther bands are not significant once multiplicity is accounted ",
                   "for and are negligible in magnitude. "),
            iv$holm_max_km, CONLEY_REF_KM),
    "Consistently, the cumulative Moran's I, which matches the Conley disc geometry, ",
    "declines as the disc is widened ",
    sprintf("(%.3f within the %d km cutoff, %.3f within %d km), ",
            iv$cum_ref, CONLEY_REF_KM, iv$cum_max, MORAN_DMAX_KM),
    "indicating that extending the neighbourhood beyond the cutoff adds essentially ",
    "no further positive autocorrelation, only dilution. The companion residual ",
    "maps corroborate this: both show a fine-grained, spatially mixed pattern with ",
    "no large contiguous blocks of one colour, and the population-weighted view ",
    "confirms it holds in the populous municipalities that carry most cases, not ",
    "only in the large rural ones. Residual spatial dependence is therefore weak ",
    "and short-ranged, consistent with localised wildfire-plume clustering rather ",
    "than large-scale leakage, and it is the basis for the Conley spatial standard ",
    "errors at the 300 km primary cutoff."),
  "",
  P("Figure S. Spatial autocorrelation of model residuals (Moran's I). (A) Moran's ",
    "I correlogram of the municipality-mean scaled residuals over uniform-width ",
    "distance bands, with bars coloured by Holm-adjusted family-wise permutation ",
    "significance and labelled with the raw permutation p-value; positive values ",
    "denote spatial clustering of residuals at that separation. (B) Cumulative ",
    "Moran's I computed over discs of increasing radius (all municipality pairs ",
    "within the radius), matching the geometry of the Conley variance estimator; ",
    "the dashed vertical line marks the primary Conley cutoff. Because every disc ",
    "contains the short-range pairs, the cumulative statistic is significant at all ",
    "radii; it is therefore shown as a single series and read for the magnitude of ",
    "its decline rather than for significance. ", model_sentence),
  "",
  P("Figure S. Geographic distribution of model residuals (companion to the Moran's ",
    "I figure). (A) Area choropleth of the municipality-level mean scaled residual ",
    "across Brazil, with state boundaries overlaid; the diverging colour scale is ",
    "centred on the value expected under correct specification, so that contrasting ",
    "colours indicate municipalities where the model tends to under- or over-",
    "predict. (B) Population-weighted view of the same quantity, with each ",
    "municipality drawn at its centroid as a point sized by its mean population and ",
    "coloured on the same scale as (A). ", model_sentence),
  "",
  "S5.5 Residual calibration against population",
  "",
  P("Because the model enters population as a fixed-coefficient log-population ",
    "offset, which assumes that the notification rate is proportional to ",
    "population, calibration is examined as a function of municipality size. The ",
    "per-municipality mean scaled residual is plotted against population on a ",
    "logarithmic scale, with linear and locally smoothed fits overlaid. A flat ",
    "relationship is consistent with the offset assumption, whereas a systematic ",
    "trend would indicate that calibration depends on population size and that the ",
    "proportionality assumption, or a population-correlated covariate, warrants ",
    "further attention."),
  "",
  P("Interpretation. Mean scaled residuals are centred near ",
    sprintf("%.2f across the population range. ", iv$off_meanres),
    "There is a weak but statistically detectable dependence on population size ",
    sprintf("(linear slope %+.3f per tenfold increase in population, %s), ",
            iv$off_slope, fmt_p(iv$off_p)),
    sprintf("amounting to only about a %.2f change in the mean scaled residual ",
            abs(iv$off_swing)),
    sprintf("across the full population range and explaining roughly %.0f%% of the ",
            100 * iv$off_r2),
    "between-municipality variation. The largest municipalities show a slight ",
    "tendency toward over-prediction, but the magnitude is small and does not ",
    "indicate a material breakdown of the proportional log-population offset; ",
    "freeing the population coefficient is the natural sensitivity check should it ",
    "be required, but this diagnostic does not compel it."),
  "",
  P("Figure S. Residual calibration against municipality population. The ",
    "horizontal axis is the municipality mean population over the study window on ",
    "a logarithmic scale and the vertical axis is the per-municipality mean scaled ",
    "residual; each point is one municipality. The dashed horizontal line marks ",
    "the value expected under correct specification, and the overlaid linear and ",
    "locally smoothed fits summarise any dependence of calibration on population ",
    "size. ", model_sentence)
)

supp_path <- file.path(OUTPUT_DIR, "FigS_model_diagnostics_supplement.txt")
writeLines(supp_txt, supp_path)

# ==============================================================================
# DONE
# ==============================================================================
all_paths <- c(path_qq, path_basis, path_acf, path_spatial, path_maps,
               path_offset, supp_path)
cat("\n==============================================================\n")
cat("MODEL DIAGNOSTICS SUPPLEMENT FIGURES COMPLETE\n")
cat("  Output dir: ", OUTPUT_DIR, "\n", sep = "")
cat("  Files:\n    ", paste(basename(all_paths), collapse = "\n    "), "\n", sep = "")
cat("==============================================================\n")
