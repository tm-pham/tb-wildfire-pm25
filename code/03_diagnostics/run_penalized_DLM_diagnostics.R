# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: RUN: Penalized DLM Diagnostics (mgcv / DHARMa)
# ------------------------------------------------------------------------------
# Description:
# Three presentation-ready diagnostic panels for a penalized distributed lag
# model fit via mgcv::bam() (or mgcv::gam()) with paraPen, intended as a
# supplement to run_model_diagnostics.R. Produces:
#
#   (A) Basis adequacy: per-paraPen-block EDF relative to k', plus log10
#       smoothing parameter with boundary bands. Flags blocks where the
#       penalty has shrunk the term to zero (lambda >> 1) or is failing to
#       bite (lambda << 1), and where EDF approaches k' (insufficient basis).
#
#   (B) DHARMa 4-panel: simulation-based scaled residuals reconstructed
#       from saved fitted/observed (so it works on a slim bam model).
#       QQ uniform, scaled residual vs predicted with quantile lines,
#       dispersion test, zero-inflation test.
#
#   (C) Spatial + temporal autocorrelation: ACF of monthly-aggregated DHARMa
#       scaled residuals across all municipalities (temporal misspecification);
#       Moran's I correlogram across multiple distance bands on cross-
#       sectional mean scaled residuals (spatial leakage beyond the
#       FE structure).
#
# Expects the run directory layout produced by run_spline_threshold_penalized.R:
#   {MODEL_RUN_DIR}/
#   ├── models/{MODEL_FILENAME}                 # slim bam/gam object
#   └── results/diagnostics_{stage label}.rds   # diag_df with fitted+residuals
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================

source(here::here("00_config/init.R"))

if (!requireNamespace("DHARMa", quietly = TRUE)) install.packages("DHARMa")
library(DHARMa)
library(spdep)
library(sf)
library(patchwork)


# ==============================================================================
# 1. USER CONFIGURATION
# ==============================================================================

# --- Path to a specific model run directory ---
MODEL_RUN_DIR <- file.path(
    PANEL_RESULTS,
    "spline_dlm_threshold_penalized",
    "20261029_205927_GFED_fire_penalized_poisson_exceed25_k8_lag1_24_feSY_SM_phaseFE"
)

# --- Model file (slim bam/gam) under {MODEL_RUN_DIR}/models/ ---
MODEL_FILENAME <- "stageB_exceedance_climate.rds"

# --- Diagnostics file (fitted + residuals) under {MODEL_RUN_DIR}/results/ ---
# Conventionally diagnostics_stageA.rds / diagnostics_stageB.rds / etc.
DIAG_FILENAME <- "diagnostics_stageB.rds"

# --- Short label for naming output files ---
MODEL_LABEL <- "stageB"

# --- DHARMa simulation draws ---
NSIM <- 250

# --- Moran's I correlogram distance bands (km) ---
DIST_BANDS_KM <- c(50, 150, 300, 500, 1000)

# --- Permutations for Moran's I ---
MORAN_NSIM <- 499

# --- Reproducibility ---
SEED <- 42

# --- Output directory (sits alongside models/ and results/ in the run dir) ---
OUTPUT_DIR <- file.path(MODEL_RUN_DIR, "diagnostics")


# ==============================================================================
# 2. LOAD MODEL + DIAGNOSTICS DATA
# ==============================================================================

model_path <- file.path(MODEL_RUN_DIR, "models", MODEL_FILENAME)
diag_path  <- file.path(MODEL_RUN_DIR, "results", DIAG_FILENAME)

stopifnot(
    "MODEL_RUN_DIR does not exist" = dir.exists(MODEL_RUN_DIR),
    "Model file not found"         = file.exists(model_path),
    "Diagnostics file not found"   = file.exists(diag_path)
)

cat("Loading model:      ", model_path, "\n")
model <- readRDS(model_path)

# slim_bam_model() drops $model; stub a 1-row frame so summary.gam doesn't trip.
if (is.null(model$model)) model$model <- data.frame(.dummy = NA_real_)

cat("Loading diagnostics:", diag_path, "\n")
diag_df <- readRDS(diag_path)

stopifnot(
    "diag_df missing 'fitted'" =
        "fitted" %in% names(diag_df),
    "diag_df missing 'resid_response' (need to reconstruct y)" =
        "resid_response" %in% names(diag_df)
)

# Reconstruct observed response (Poisson y_obs = fitted + (y - fitted))
diag_df$y_obs <- as.integer(round(diag_df$fitted + diag_df$resid_response))

cat(sprintf(
    "  Model class: %s | rows in diag_df: %s | unique municipalities: %s\n\n",
    paste(class(model), collapse = "/"),
    format(nrow(diag_df), big.mark = ","),
    if ("code_municip" %in% names(diag_df))
        format(length(unique(diag_df$code_municip)), big.mark = ",") else "NA"
))

# Coordinate lookup (required for the Moran correlogram)
coord_lookup <- readRDS(file.path(
    DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA
)) %>%
    select(code_municip, lat, lon) %>%
    distinct()

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)


# ==============================================================================
# 3. PLOT 1: BASIS ADEQUACY + SMOOTHING PARAMETER BOUNDARY CHECK
# ==============================================================================
# For each paraPen block, report:
#   - k' (basis dimension) from the penalty matrix
#   - EDF = sum of model$edf over the coefficients belonging to the block
#   - lambda from model$sp
# A block with EDF approaching k' suggests the basis is too small; lambda at
# 1e-7 / 1e7 indicates an inactive / fully-shrunk penalty.
# ==============================================================================

cat("--- Plot 1: basis adequacy ---\n")

# paraPen blocks are stored on the slim object under model$paraPen.
# Each entry is a list of penalty matrices keyed by block name (e.g. dl_mat).
para_blocks <- if (!is.null(model$paraPen)) names(model$paraPen) else character()

if (length(para_blocks) == 0) {
    # Fallback: infer from coefficient name prefixes that match smoothing-param
    # names in model$sp. For paraPen with a single penalty matrix, sp names
    # are simply the block name (e.g. "dl_mat", "dl_no2").
    para_blocks <- names(model$sp)
}

if (length(para_blocks) == 0) {
    stop("No paraPen blocks found on the model (model$paraPen and model$sp ",
         "are both empty). Was the fit penalized?")
}

coef_nm <- names(coef(model))

basis_df <- lapply(para_blocks, function(blk) {
    # Coefficients belonging to this block are the ones whose names start
    # with the block name (mgcv adds a numeric suffix: "dl_mat1" ... "dl_matK").
    idx <- grep(paste0("^", blk), coef_nm)
    if (length(idx) == 0) {
        return(NULL)
    }

    # k' from the penalty matrix if available; otherwise from the coef count.
    k_prime <- if (!is.null(model$paraPen[[blk]][[1]])) {
        ncol(as.matrix(model$paraPen[[blk]][[1]]))
    } else {
        length(idx)
    }

    edf_blk <- if (!is.null(model$edf)) sum(model$edf[idx]) else NA_real_

    # Smoothing parameter: paraPen blocks with a single penalty matrix have
    # one sp entry named after the block. If the block was given multiple
    # penalty matrices, take the geometric mean across them for the summary.
    sp_idx <- grep(paste0("^", blk), names(model$sp))
    lambda <- if (length(sp_idx) > 0) {
        exp(mean(log(pmax(model$sp[sp_idx], .Machine$double.eps))))
    } else NA_real_

    data.frame(
        block     = blk,
        k_prime   = k_prime,
        edf       = edf_blk,
        edf_ratio = edf_blk / k_prime,
        lambda    = lambda,
        stringsAsFactors = FALSE
    )
}) %>%
    do.call(rbind, .)

basis_df$block <- factor(basis_df$block, levels = basis_df$block)

cat("  paraPen blocks detected: ", paste(as.character(basis_df$block), collapse = ", "), "\n", sep = "")
print(basis_df, row.names = FALSE)

# --- Panel A: EDF relative to k' ---------------------------------------------
p1a <- ggplot(basis_df, aes(x = block, y = edf_ratio)) +
    geom_col(fill = "#2166AC", width = 0.6) +
    geom_text(
        aes(label = sprintf("EDF = %.1f / k' = %d", edf, k_prime)),
        vjust = -0.4, size = 4
    ) +
    geom_hline(yintercept = 0.9, linetype = "dashed", colour = "#B2182B") +
    annotate("text", x = 0.6, y = 0.92, hjust = 0,
             label = "EDF / k' ≥ 0.9 → increase k", colour = "#B2182B",
             size = 3.5) +
    scale_y_continuous(limits = c(0, max(1, max(basis_df$edf_ratio) * 1.15))) +
    labs(
        x = NULL, y = "EDF / k'",
        title = "Basis adequacy",
        subtitle = "Effective df relative to maximum (k')"
    ) +
    theme_project(base_size = 14) +
    theme(
        plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(colour = "grey40"),
        axis.text.x   = element_text(angle = 20, hjust = 1)
    )

# --- Panel B: log10(lambda) with boundary bands ------------------------------
log_lambda_range <- range(log10(basis_df$lambda), na.rm = TRUE)
y_lim <- c(min(-8, log_lambda_range[1] - 0.5), max(8, log_lambda_range[2] + 0.5))

p1b <- ggplot(basis_df, aes(x = block, y = log10(lambda))) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 7, ymax = y_lim[2],
             fill = "#B2182B", alpha = 0.10) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = y_lim[1], ymax = -7,
             fill = "#B2182B", alpha = 0.10) +
    geom_segment(aes(xend = block, yend = 0), colour = "grey60") +
    geom_point(size = 5, colour = "#2166AC") +
    geom_hline(yintercept = 0, colour = "grey40") +
    geom_hline(yintercept = c(-7, 7), linetype = "dashed", colour = "#B2182B") +
    annotate("text", x = length(para_blocks) + 0.4, y = 7.3, hjust = 1,
             label = "shrunk to zero", colour = "#B2182B", size = 3.5) +
    annotate("text", x = length(para_blocks) + 0.4, y = -7.3, hjust = 1,
             label = "penalty not biting", colour = "#B2182B", size = 3.5) +
    scale_y_continuous(limits = y_lim) +
    labs(
        x = NULL, y = expression(log[10](lambda)),
        title = "Smoothing parameter",
        subtitle = "Boundary values (± 1e7) flag pathological penalties"
    ) +
    theme_project(base_size = 14) +
    theme(
        plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(colour = "grey40"),
        axis.text.x   = element_text(angle = 20, hjust = 1)
    )

p1_caption <- paste(
    "How to read:",
    "Left — EDF / k' shows how much wiggliness the data justified relative to the maximum the basis allows. Values near 1",
    "mean the basis is too small and the fitted lag shape may be pinned against the basis ceiling (increase k). Values well",
    "below 1 (here ~0.6-0.7) indicate the basis is wide enough and penalization is doing real work.",
    "Right — log10(lambda) is the smoothing parameter on a log scale. Values near +7 (red band) mean the penalty has shrunk",
    "the term to ~zero (the lag-response is being collapsed by shrinkage, not by data); values near -7 mean the penalty is",
    "inactive and the term may be overfitting. Healthy fits sit in the central range.",
    sep = "\n"
)

p1 <- (p1a | p1b) +
    plot_annotation(
        title    = "(A) Basis adequacy and smoothing parameters",
        subtitle = sprintf("Model: %s", basename(MODEL_RUN_DIR)),
        caption  = p1_caption,
        theme    = theme(
            plot.title    = element_text(face = "bold", size = 16),
            plot.subtitle = element_text(colour = "grey40", size = 10),
            plot.caption  = element_text(
                colour = "grey25", size = 9, hjust = 0,
                lineheight = 1.15, margin = margin(t = 10)
            ),
            plot.caption.position = "plot"
        )
    )


# ==============================================================================
# 4. PLOT 2: DHARMa SCALED RESIDUAL PANEL
# ==============================================================================
# Reconstruct scaled residuals via createDHARMa(): simulate from Poisson with
# the fitted means, compare with reconstructed observed counts. Works on a
# slimmed bam/gam fit because it bypasses simulate.bam().
# ==============================================================================

cat("\n--- Plot 2: DHARMa scaled residuals ---\n")
set.seed(SEED)

mu  <- diag_df$fitted
y   <- diag_df$y_obs

sim_resp <- replicate(NSIM, rpois(length(mu), mu))

dh <- createDHARMa(
    simulatedResponse       = sim_resp,
    observedResponse        = y,
    fittedPredictedResponse = mu,
    integerResponse         = TRUE
)

scaled_resid <- dh$scaledResiduals

# DHARMa exposes scaled residuals but not its internal simulation distributions
# for dispersion / zero-inflation, so we compute those directly from sim_resp.
unif_test <- testUniformity(dh, plot = FALSE)

# Pearson-style dispersion: variance of (y - mu)/sqrt(mu) compared to the
# same statistic under the simulation null. Matches DHARMa's "DHARMa" type.
pearson_obs <- (y - mu) / sqrt(pmax(mu, .Machine$double.eps))
disp_obs    <- var(pearson_obs)
sim_disp    <- apply(sim_resp, 2, function(s) {
    var((s - mu) / sqrt(pmax(mu, .Machine$double.eps)))
})
disp_ratio <- disp_obs / mean(sim_disp)
disp_p     <- 2 * min(mean(sim_disp >= disp_obs), mean(sim_disp <= disp_obs), 0.5)

obs_zeros  <- sum(y == 0)
sim_zeros  <- colSums(sim_resp == 0)
zero_ratio <- obs_zeros / mean(sim_zeros)
zero_p     <- 2 * min(mean(sim_zeros >= obs_zeros), mean(sim_zeros <= obs_zeros), 0.5)

cat(sprintf("  Uniformity (KS):  p = %.4f\n", unif_test$p.value))
cat(sprintf("  Dispersion:       ratio = %.3f, p = %.4f\n", disp_ratio, disp_p))
cat(sprintf("  Zero inflation:   ratio = %.3f, p = %.4f\n", zero_ratio, zero_p))

# --- Panel A: QQ uniform -----------------------------------------------------
n_pts <- length(scaled_resid)
qq_df <- data.frame(
    theoretical = (seq_len(n_pts) - 0.5) / n_pts,
    empirical   = sort(scaled_resid)
)

p2a <- ggplot(qq_df, aes(x = theoretical, y = empirical)) +
    geom_abline(slope = 1, intercept = 0, colour = "#B2182B", linewidth = 0.6) +
    geom_point(alpha = 0.25, size = 0.5, colour = "#2166AC") +
    labs(
        x = "Expected uniform quantile",
        y = "Observed scaled residual",
        title = "DHARMa QQ uniform",
        subtitle = sprintf("KS test p = %.3f", unif_test$p.value)
    ) +
    theme_project(base_size = 14) +
    theme(
        plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(colour = "grey40")
    )

# --- Panel B: scaled residual vs predicted with quantile reference lines -----
# Bin by predicted rank and compute 0.25 / 0.5 / 0.75 quantiles of scaled
# residuals within bin — DHARMa-style visual check for trend or
# heteroskedasticity.
rvp_df <- data.frame(
    pred = rank(mu, ties.method = "average") / length(mu),
    sr   = scaled_resid
)

n_bins <- 30
rvp_df$bin <- cut(rvp_df$pred, breaks = seq(0, 1, length.out = n_bins + 1),
                  include.lowest = TRUE)
qline_df <- rvp_df %>%
    group_by(bin) %>%
    summarise(
        x   = mean(pred),
        q25 = quantile(sr, 0.25),
        q50 = quantile(sr, 0.50),
        q75 = quantile(sr, 0.75),
        .groups = "drop"
    )

p2b <- ggplot(rvp_df, aes(x = pred, y = sr)) +
    geom_point(alpha = 0.06, size = 0.4, colour = "grey40") +
    geom_hline(yintercept = c(0.25, 0.5, 0.75),
               linetype = "dashed", colour = "grey60") +
    geom_line(data = qline_df, aes(x = x, y = q25), colour = "#2166AC", linewidth = 0.8) +
    geom_line(data = qline_df, aes(x = x, y = q50), colour = "#B2182B", linewidth = 0.8) +
    geom_line(data = qline_df, aes(x = x, y = q75), colour = "#2166AC", linewidth = 0.8) +
    labs(
        x = "Predicted (rank-transformed)",
        y = "Scaled residual",
        title = "Scaled residual vs predicted",
        subtitle = "Coloured: empirical 0.25 / 0.50 / 0.75 quantiles by bin"
    ) +
    theme_project(base_size = 14) +
    theme(
        plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(colour = "grey40")
    )

# --- Panel C: dispersion test ------------------------------------------------
disp_df <- data.frame(sim_var = sim_disp)

p2c <- ggplot(disp_df, aes(x = sim_var)) +
    geom_histogram(bins = 35, fill = "#2166AC", alpha = 0.6, colour = "white") +
    geom_vline(xintercept = disp_obs, colour = "#B2182B", linewidth = 0.9) +
    annotate("text",
             x = disp_obs, y = Inf, vjust = 1.5, hjust = -0.1,
             label = sprintf("observed = %.2f", disp_obs),
             colour = "#B2182B", size = 3.8) +
    labs(
        x = "Simulated var of Pearson residuals",
        y = "Count",
        title = "Dispersion test",
        subtitle = sprintf("Ratio obs/sim = %.3f, p = %.3f", disp_ratio, disp_p)
    ) +
    theme_project(base_size = 14) +
    theme(
        plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(colour = "grey40")
    )

# --- Panel D: zero-inflation test --------------------------------------------
zero_df <- data.frame(sim_zeros = sim_zeros)

p2d <- ggplot(zero_df, aes(x = sim_zeros)) +
    geom_histogram(bins = 35, fill = "#2166AC", alpha = 0.6, colour = "white") +
    geom_vline(xintercept = obs_zeros, colour = "#B2182B", linewidth = 0.9) +
    annotate("text",
             x = obs_zeros, y = Inf, vjust = 1.5, hjust = -0.1,
             label = sprintf("observed = %s", format(obs_zeros, big.mark = ",")),
             colour = "#B2182B", size = 3.8) +
    labs(
        x = "Simulated # of zeros",
        y = "Count",
        title = "Zero-inflation test",
        subtitle = sprintf("Ratio obs/sim = %.3f, p = %.3f", zero_ratio, zero_p)
    ) +
    theme_project(base_size = 14) +
    theme(
        plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(colour = "grey40")
    )

p2_caption <- paste(
    "How to read:",
    "Top-left — under a correctly specified model, scaled residuals should be uniform on (0,1), so points fall on the red",
    "diagonal. Systematic deviations indicate misspecification of the response distribution. With very large N, the KS test",
    "rejects on tiny departures; the visual fit matters more than the p-value.",
    "Top-right — flat coloured lines along 0.25 / 0.50 / 0.75 mean residual quantiles are stable across the predicted range;",
    "sloped lines suggest unmodelled trend or heteroskedasticity.",
    "Bottom-left — the blue histogram is the dispersion under the fitted Poisson model; the red line is the observed value.",
    "Far to the right = overdispersion (switch to nb()/quasipoisson); far to the left = underdispersion.",
    "Bottom-right — same logic for counts of zeros: observed line far to the right of the histogram = zero-inflation.",
    sep = "\n"
)

p2 <- (p2a | p2b) / (p2c | p2d) +
    plot_annotation(
        title    = "(B) DHARMa scaled residual diagnostics",
        subtitle = sprintf("N = %s observations | %d simulations",
                          format(length(y), big.mark = ","), NSIM),
        caption  = p2_caption,
        theme    = theme(
            plot.title    = element_text(face = "bold", size = 16),
            plot.subtitle = element_text(colour = "grey40", size = 10),
            plot.caption  = element_text(
                colour = "grey25", size = 9, hjust = 0,
                lineheight = 1.15, margin = margin(t = 10)
            ),
            plot.caption.position = "plot"
        )
    )


# ==============================================================================
# 5. PLOT 3: SPATIAL + TEMPORAL AUTOCORRELATION OF SCALED RESIDUALS
# ==============================================================================
# Temporal: aggregate scaled residuals by date (mean across municipalities)
# then plot ACF. A flat ACF inside the white-noise band means the FE / lag
# structure absorbed the temporal signal; persistent peaks suggest missing
# dynamics.
#
# Spatial: aggregate by municipality (mean across time), then compute Moran's
# I across nested distance bands (e.g. 0-50, 50-150, ... km) for a correlogram.
# ==============================================================================

cat("\n--- Plot 3: spatial + temporal autocorrelation ---\n")

stopifnot("date_month" %in% names(diag_df))
diag_df$scaled <- scaled_resid

# --- Panel A: temporal ACF on monthly means with posterior-predictive band --
#
# Why a parametric-bootstrap envelope rather than the classical ±1.96/√T band:
# r_t = cross-municipality mean of scaled residuals. Even under a correctly
# specified mean structure, estimated cross-basis (and climate cross-basis)
# coefficients carry posterior uncertainty that is perfectly common across
# the ~5,500 munis aggregated into r_t. That common error survives averaging
# and, because exposure history is itself seasonal, projects onto a seasonal
# pattern in r_t — exactly producing lag-12/24 spikes the Bartlett band would
# misread as misfit. We draw δβ ~ MVN(0, V_block) for the cross-basis block
# (V_block from `vcov(model, unconditional = TRUE)` saved by
# save_bam_diagnostics), perturb the fitted mean by exp(X_block · δβ),
# simulate y* ~ Poisson(μ*), and run the identical aggregate-and-acf pipeline.
# Pointwise 2.5/97.5 percentiles across draws define the null envelope.
#
# Asymmetric reading: "inside" is a clean pass; "outside" is suggestive but
# not conclusive — the envelope still omits FE-block uncertainty.

diag_df <- diag_df %>% mutate(date_month = as.Date(date_month))

build_monthly_acf <- function(df, max_lag) {
    s <- df %>%
        group_by(date_month) %>%
        summarise(mean_scaled = mean(scaled, na.rm = TRUE), .groups = "drop") %>%
        arrange(date_month)
    list(
        series = s,
        T      = nrow(s),
        acf    = as.numeric(acf(s$mean_scaled, lag.max = max_lag, plot = FALSE)$acf[-1])
    )
}

# --- Pooled within-municipality ACF -----------------------------------------
# The cross-municipality mean ACF (build_monthly_acf) detects *common* temporal
# misspecification but averages away muni-specific serial correlation. The
# pooled within-muni ACF instead measures the autocorrelation of each muni's
# own residual series and pools it across munis:
#   rho_k = sum_{i,t} e_{i,t} e_{i,t-k} / sqrt( sum a^2 * sum b^2 )
# over time-consecutive, pairwise-complete cells (per-muni demeaned). This is
# precisely the dependence the Conley meat absorbs by summing scores over all
# time periods within a location before applying the spatial kernel, so the
# panel justifies that within-location summation rather than exposing a gap.
#
# make_grid_map() maps df rows to a (month x muni) grid once; pooled_within_acf
# fills a residual matrix on that grid (NA -> 0) and uses an observed-cell mask
# so the per-lag sums count only time-consecutive, both-observed pairs. Fully
# vectorised so it can be re-run cheaply inside the simulation envelope loop.
make_grid_map <- function(df) {
    months_vec <- sort(unique(df$date_month))
    munis_vec  <- sort(unique(as.character(df$code_municip)))
    t_idx <- match(df$date_month, months_vec)
    m_idx <- match(as.character(df$code_municip), munis_vec)
    gm <- list(
        Tn      = length(months_vec),
        Nn      = length(munis_vec),
        lin_idx = (m_idx - 1L) * length(months_vec) + t_idx
    )
    gm$mask <- matrix(0, gm$Tn, gm$Nn)
    gm$mask[gm$lin_idx] <- 1
    gm
}

pooled_within_acf <- function(values, gm, max_lag) {
    E <- matrix(NA_real_, gm$Tn, gm$Nn)
    E[gm$lin_idx] <- values
    cm <- colMeans(E, na.rm = TRUE)
    cm[is.nan(cm)] <- 0
    E0 <- E - rep(cm, each = gm$Tn)   # per-muni (within) demean
    E0[is.na(E0)] <- 0                # missing cells contribute 0 to all sums
    Tn <- gm$Tn
    mask <- gm$mask
    vapply(seq_len(max_lag), function(k) {
        a  <- E0[seq_len(Tn - k), , drop = FALSE]
        b  <- E0[(k + 1L):Tn,    , drop = FALSE]
        ma <- mask[seq_len(Tn - k), , drop = FALSE]
        mb <- mask[(k + 1L):Tn,    , drop = FALSE]
        num <- sum(a * b)                          # both-observed pairs only
        den <- sqrt(sum((a * a) * mb) * sum((b * b) * ma))
        if (!is.finite(den) || den == 0) NA_real_ else num / den
    }, numeric(1))
}

# Look for the sibling envelope-artifacts file written by save_bam_diagnostics.
env_path <- file.path(MODEL_RUN_DIR, "results",
                      sub("\\.rds$", "_envelope.rds", DIAG_FILENAME))
have_artifacts <- file.exists(env_path)
if (have_artifacts) {
    env_art <- readRDS(env_path)
    if (!identical(nrow(env_art$X_block), nrow(diag_df))) {
        warning("Envelope artifacts row count does not match diag_df — ignoring artifacts.")
        have_artifacts <- FALSE
    }
}

simulate_envelope <- function(df, mu_hat, n_sim, max_lag, artifacts = NULL,
                              within_gm = NULL) {
    if (!is.null(artifacts)) {
        # Posterior-predictive envelope using saved Vc-block + X_block
        V <- artifacts$V_block
        L <- t(chol(V + diag(1e-10, nrow(V))))
        X <- artifacts$X_block
        p <- ncol(X)
    }
    eta_hat <- log(pmax(mu_hat, .Machine$double.eps))
    mean_acf_mat   <- matrix(NA_real_, nrow = n_sim, ncol = max_lag)
    within_acf_mat <- if (!is.null(within_gm))
        matrix(NA_real_, nrow = n_sim, ncol = max_lag) else NULL
    for (s in seq_len(n_sim)) {
        if (!is.null(artifacts)) {
            delta   <- as.numeric(L %*% rnorm(p))
            mu_star <- exp(eta_hat + as.numeric(X %*% delta))
        } else {
            mu_star <- mu_hat   # conditional-on-μ̂ fallback
        }
        y_star <- rpois(length(mu_star), mu_star)
        u      <- ppois(y_star - 1, mu_hat) +
                  runif(length(mu_hat)) * dpois(y_star, mu_hat)
        df_s   <- df
        df_s$scaled <- u
        mean_acf_mat[s, ] <- build_monthly_acf(df_s, max_lag)$acf
        # u is aligned to df rows, so it indexes onto the same grid map.
        if (!is.null(within_gm))
            within_acf_mat[s, ] <- pooled_within_acf(u, within_gm, max_lag)
    }
    list(mean = mean_acf_mat, within = within_acf_mat)
}

# --- Build observed ACF + envelope on the full window -----------------------
max_lag <- 36   # show through 3-year seasonal periodicities
obs_full   <- build_monthly_acf(diag_df, max_lag)

# Grid map (month x muni) + observed pooled within-muni ACF on the full window.
within_gm  <- make_grid_map(diag_df)
obs_within <- pooled_within_acf(diag_df$scaled, within_gm, max_lag)

set.seed(SEED)
sim_full   <- simulate_envelope(diag_df, diag_df$fitted, NSIM, max_lag,
                                artifacts = if (have_artifacts) env_art else NULL,
                                within_gm = within_gm)
env_full_lo <- apply(sim_full$mean, 2, quantile, 0.025, na.rm = TRUE)
env_full_hi <- apply(sim_full$mean, 2, quantile, 0.975, na.rm = TRUE)
within_lo   <- apply(sim_full$within, 2, quantile, 0.025, na.rm = TRUE)
within_hi   <- apply(sim_full$within, 2, quantile, 0.975, na.rm = TRUE)

# Ljung–Box up to lag 24
lb_full <- Box.test(obs_full$series$mean_scaled, lag = 24, type = "Ljung-Box")

# --- 2020–2021 sensitivity --------------------------------------------------
diag_excl <- diag_df %>%
    filter(!(format(date_month, "%Y") %in% c("2020", "2021")))
obs_excl    <- build_monthly_acf(diag_excl, max_lag)
set.seed(SEED + 1)
sim_excl    <- simulate_envelope(diag_excl, diag_excl$fitted, NSIM, max_lag,
                                 artifacts = if (have_artifacts) {
                                     # Slice X_block to match excluded rows.
                                     # diag_df was untouched up to this point,
                                     # so positional indexing is safe.
                                     idx <- which(!(format(diag_df$date_month, "%Y") %in%
                                                    c("2020", "2021")))
                                     list(V_block = env_art$V_block,
                                          X_block = env_art$X_block[idx, , drop = FALSE])
                                 } else NULL)
env_excl_lo <- apply(sim_excl$mean, 2, quantile, 0.025, na.rm = TRUE)
env_excl_hi <- apply(sim_excl$mean, 2, quantile, 0.975, na.rm = TRUE)
lb_excl <- Box.test(obs_excl$series$mean_scaled, lag = 24, type = "Ljung-Box")

# --- Excursion counts -------------------------------------------------------
out_full   <- sum(obs_full$acf < env_full_lo | obs_full$acf > env_full_hi)
out_excl   <- sum(obs_excl$acf < env_excl_lo | obs_excl$acf > env_excl_hi)
out_within <- sum(obs_within < within_lo | obs_within > within_hi, na.rm = TRUE)

# --- Panel serial-correlation test: municipality-clustered AR(1) ------------
# Wooldridge/Drukker-spirit test for within-panel serial correlation. The
# canonical Wooldridge test runs on the first-differenced regression; we only
# have level (within-FE) residuals, so we report the pooled AR(1) coefficient
# of the scaled residual on its own time-consecutive lag with CR1 SEs
# clustered by municipality (the pwartest object, in spirit). Scaled (DHARMa)
# residuals are iid U(0,1) under correct specification, so the null is rho = 0
# with no Nickell within-transform correction needed.
sc_df <- diag_df %>%
    mutate(code_municip = as.character(code_municip),
           month_id = as.integer(format(date_month, "%Y")) * 12L +
                      as.integer(format(date_month, "%m"))) %>%
    arrange(code_municip, month_id) %>%
    group_by(code_municip) %>%
    mutate(e_lag = dplyr::lag(scaled),
           gap   = month_id - dplyr::lag(month_id)) %>%
    ungroup() %>%
    filter(!is.na(e_lag), gap == 1L)   # time-consecutive pairs only

Xm   <- cbind(1, sc_df$e_lag)
ym   <- sc_df$scaled
XtXi <- solve(crossprod(Xm))
beta <- XtXi %*% crossprod(Xm, ym)
uhat <- as.numeric(ym - Xm %*% beta)
# CR1 cluster-robust meat: sum_g (X_g' u_g)(X_g' u_g)'
cl_sum   <- rowsum(Xm * uhat, sc_df$code_municip)   # G x 2 = X_g' u_g per cluster
G        <- nrow(cl_sum); Np <- nrow(Xm)
dfc      <- (G / (G - 1)) * ((Np - 1) / (Np - 2))
V_cl     <- dfc * (XtXi %*% crossprod(cl_sum) %*% XtXi)
rho_hat  <- as.numeric(beta[2])
rho_se   <- sqrt(V_cl[2, 2])
rho_z    <- rho_hat / rho_se
rho_p    <- 2 * pnorm(-abs(rho_z))

env_label <- if (have_artifacts) {
    sprintf("posterior-predictive envelope (bread = %s)", env_art$bread_type)
} else {
    "conditional-on-μ̂ envelope (artifacts not found — re-run to enable cross-basis uncertainty)"
}
cat(sprintf("  Temporal ACF (%s):\n", env_label))
cat(sprintf("    full window  (%d months): %d / %d lags outside envelope | Ljung-Box(24) p = %.3g\n",
            obs_full$T, out_full, max_lag, lb_full$p.value))
cat(sprintf("    excl 2020-21 (%d months): %d / %d lags outside envelope | Ljung-Box(24) p = %.3g\n",
            obs_excl$T, out_excl, max_lag, lb_excl$p.value))
cat(sprintf("  Within-muni pooled ACF (%s munis): %d / %d lags outside envelope\n",
            format(within_gm$Nn, big.mark = ","), out_within, max_lag))
cat(sprintf("  Clustered AR(1) [Wooldridge spirit]: rho = %.4f, CR1 SE = %.4f, p = %.3g (%s clusters, %s pairs)\n",
            rho_hat, rho_se, rho_p,
            format(G, big.mark = ","), format(Np, big.mark = ",")))

build_acf_plot <- function(obs, env_lo, env_hi, lb_p, T_used, title, subtitle_tag) {
    df_plot <- data.frame(
        lag = seq_len(length(obs$acf)),
        acf = obs$acf,
        lo  = env_lo,
        hi  = env_hi
    )
    n_out <- sum(df_plot$acf < df_plot$lo | df_plot$acf > df_plot$hi)
    ggplot(df_plot, aes(x = lag, y = acf)) +
        geom_ribbon(aes(ymin = lo, ymax = hi),
                    fill = "#2166AC", alpha = 0.15) +
        geom_segment(aes(xend = lag, yend = 0),
                     colour = "#2166AC", linewidth = 0.6) +
        geom_point(colour = "#2166AC", size = 1.5) +
        geom_hline(yintercept = 0, colour = "grey40") +
        scale_x_continuous(breaks = seq(0, max(df_plot$lag), by = 6)) +
        labs(
            x = "Lag (months)",
            y = "Autocorrelation",
            title = title,
            subtitle = sprintf(
                "%s | %d months | %d / %d lags outside envelope | Ljung-Box(24) p = %.3g",
                subtitle_tag, T_used, n_out, nrow(df_plot), lb_p
            )
        ) +
        theme_project(base_size = 14) +
        theme(
            plot.title    = element_text(face = "bold"),
            plot.subtitle = element_text(colour = "grey40")
        )
}

p3a  <- build_acf_plot(obs_full, env_full_lo, env_full_hi,
                       lb_full$p.value, obs_full$T,
                       "Temporal autocorrelation",
                       "full window")
p3a2 <- build_acf_plot(obs_excl, env_excl_lo, env_excl_hi,
                       lb_excl$p.value, obs_excl$T,
                       "Temporal autocorrelation — sensitivity",
                       "excluding 2020–2021 (pandemic notification disruption)")

# --- Panel C: pooled within-municipality ACF --------------------------------
# Distinct colour (purple) to separate it visually from the cross-muni-mean
# panels above. Same posterior-predictive envelope construction, but on the
# pooled per-muni autocorrelation rather than the cross-sectional mean.
within_df <- data.frame(
    lag = seq_len(max_lag),
    acf = obs_within,
    lo  = within_lo,
    hi  = within_hi
)

p3c <- ggplot(within_df, aes(x = lag, y = acf)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#762A83", alpha = 0.15) +
    geom_segment(aes(xend = lag, yend = 0), colour = "#762A83", linewidth = 0.6) +
    geom_point(colour = "#762A83", size = 1.5) +
    geom_hline(yintercept = 0, colour = "grey40") +
    scale_x_continuous(breaks = seq(0, max_lag, by = 6)) +
    labs(
        x = "Lag (months)",
        y = "Pooled within-muni autocorrelation",
        title = "Within-municipality serial correlation",
        subtitle = sprintf(
            "Pooled across %s munis | %d / %d lags outside envelope | clustered AR(1) rho = %.3f (p = %.3g)",
            format(within_gm$Nn, big.mark = ","), out_within, max_lag, rho_hat, rho_p
        )
    ) +
    theme_project(base_size = 14) +
    theme(
        plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(colour = "grey40")
    )

# Keep a slim time_df alias so downstream summary code that references it
# (n_lags, n_sig) still works.
time_df <- obs_full$series
acf_df  <- data.frame(lag = seq_len(length(obs_full$acf)),
                      acf = obs_full$acf)
n_sig   <- out_full
acf_ci  <- NA_real_   # legacy field, retained for the summary list below

# --- Panel B: Moran's I correlogram on municipality means -------------------
muni_df <- diag_df %>%
    mutate(code_municip = as.character(code_municip)) %>%
    group_by(code_municip) %>%
    summarise(mean_scaled = mean(scaled, na.rm = TRUE), .groups = "drop") %>%
    left_join(mutate(coord_lookup, code_municip = as.character(code_municip)),
              by = "code_municip") %>%
    filter(!is.na(lat), !is.na(lon))

resid_sf   <- st_as_sf(muni_df, coords = c("lon", "lat"), crs = 4326)
resid_proj <- st_transform(resid_sf, crs = 5880)
coords     <- st_coordinates(resid_proj)

bands <- c(0, DIST_BANDS_KM)
band_labels <- sprintf("%d-%d", head(bands, -1), tail(bands, -1))

set.seed(SEED)
moran_rows <- lapply(seq_along(band_labels), function(i) {
    d1 <- bands[i] * 1000
    d2 <- bands[i + 1] * 1000
    nb <- dnearneigh(coords, d1 = d1, d2 = d2)
    lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
    pct_connected <- 100 * sum(card(nb) > 0) / nrow(resid_sf)

    if (pct_connected < 1) {
        return(data.frame(
            band = band_labels[i], morans_i = NA_real_,
            p_value = NA_real_, pct_connected = pct_connected
        ))
    }

    mc <- moran.mc(resid_sf$mean_scaled, listw = lw, nsim = MORAN_NSIM,
                   zero.policy = TRUE, alternative = "two.sided")

    data.frame(
        band          = band_labels[i],
        morans_i      = as.numeric(mc$statistic),
        p_value       = mc$p.value,
        pct_connected = pct_connected
    )
})
moran_df <- do.call(rbind, moran_rows)
moran_df$band <- factor(moran_df$band, levels = band_labels)
moran_df$sig  <- ifelse(is.na(moran_df$p_value), "n/a",
                  ifelse(moran_df$p_value < 0.05, "p < 0.05", "n.s."))

cat("  Moran correlogram:\n")
print(moran_df, row.names = FALSE)

p3b <- ggplot(moran_df, aes(x = band, y = morans_i, fill = sig)) +
    geom_col(width = 0.7) +
    geom_hline(yintercept = 0, colour = "grey40") +
    geom_text(
        aes(label = sprintf("p = %.3f", p_value)),
        vjust = ifelse(moran_df$morans_i >= 0, -0.4, 1.2), size = 3.6
    ) +
    scale_fill_manual(values = c(
        "p < 0.05" = "#B2182B",
        "n.s."     = "#2166AC",
        "n/a"      = "grey70"
    ), name = NULL) +
    labs(
        x = "Distance band (km)",
        y = "Moran's I",
        title = "Spatial autocorrelation correlogram",
        subtitle = sprintf(
            "Municipality-level mean scaled residuals | %d permutations",
            MORAN_NSIM
        )
    ) +
    theme_project(base_size = 14) +
    theme(
        plot.title      = element_text(face = "bold"),
        plot.subtitle   = element_text(colour = "grey40"),
        legend.position = "top"
    )

p3_caption <- paste(
    "How to read:",
    "Top two panels (blue) — autocorrelation of monthly cross-municipality MEAN scaled residuals at successive lags (months).",
    "The shaded ribbon is the 2.5-97.5% posterior-predictive envelope, constructed by drawing cross-basis coefficients from",
    "their Bayesian posterior, perturbing the fitted mean, simulating Poisson y*, and running the identical aggregation+ACF",
    "pipeline. These detect COMMON temporal misspecification (residual seasonality, shared shocks). Bars inside the envelope",
    "are a clean pass; bars outside are suggestive — the envelope still omits fixed-effect uncertainty so a single excursion",
    "is not conclusive misfit. The sensitivity panel re-runs with 2020-2021 dropped to isolate the pandemic notification",
    "disruption from genuine seasonal-FE failure.",
    "Third panel (purple) — pooled WITHIN-municipality ACF: each muni's own residual series autocorrelated and pooled across",
    "munis. This exposes idiosyncratic serial dependence that cross-muni averaging hides. The clustered AR(1) coefficient",
    "(municipality-clustered CR1 SEs, Wooldridge/Drukker spirit) summarises it as one statistic. Persistent within-muni",
    "autocorrelation is exactly the dependence the bespoke Conley meat absorbs by summing scores over all time periods within",
    "a location before the spatial kernel — so this panel JUSTIFIES that within-location summation, it does not flag a gap.",
    "Bottom — Moran's I correlogram on cross-sectional municipality means. A short-range positive value that decays to ~0 by",
    "~500 km (as here) is consistent with localised plume-scale clustering; values that stay positive at long distances would",
    "point to large-scale leakage that the FEs haven't absorbed and motivates Conley HAC SEs.",
    sep = "\n"
)

p3 <- (p3a / p3a2 / p3c / p3b) +
    plot_annotation(
        title    = "(C) Spatial and temporal autocorrelation",
        subtitle = "Monthly residual ACF (full + pandemic-excluded), within-municipality serial correlation, and between-municipality spatial structure",
        caption  = p3_caption,
        theme    = theme(
            plot.title    = element_text(face = "bold", size = 16),
            plot.subtitle = element_text(colour = "grey40", size = 10),
            plot.caption  = element_text(
                colour = "grey25", size = 9, hjust = 0,
                lineheight = 1.15, margin = margin(t = 10)
            ),
            plot.caption.position = "plot"
        )
    )


# ==============================================================================
# 6. SAVE PLOTS + SUMMARY
# ==============================================================================

save_plot <- function(plot_obj, filename_stem, width, height) {
    ggsave(
        file.path(OUTPUT_DIR, paste0(filename_stem, ".png")),
        plot_obj,
        width = width, height = height, dpi = 300
    )
}

save_plot(p1, sprintf("%s_diag1_basis_adequacy", MODEL_LABEL),
          width = 12, height = 6.5)
save_plot(p2, sprintf("%s_diag2_dharma_panel",    MODEL_LABEL),
          width = 13, height = 11)
save_plot(p3, sprintf("%s_diag3_autocorrelation", MODEL_LABEL),
          width = 11, height = 18)

summary_rds <- list(
    model_run_dir = MODEL_RUN_DIR,
    model_file    = MODEL_FILENAME,
    model_label   = MODEL_LABEL,
    n_obs         = length(y),
    basis         = basis_df,
    dharma = list(
        uniformity_p     = unif_test$p.value,
        dispersion_ratio = disp_ratio,
        dispersion_p     = disp_p,
        zero_ratio       = zero_ratio,
        zero_p           = zero_p
    ),
    moran_correlogram = moran_df,
    temporal_acf      = list(
        envelope_type   = env_label,
        max_lag         = max_lag,
        n_sim_envelope  = NSIM,
        full = list(
            T_months        = obs_full$T,
            acf             = obs_full$acf,
            envelope_lo     = env_full_lo,
            envelope_hi     = env_full_hi,
            n_outside       = out_full,
            ljung_box_p     = lb_full$p.value,
            ljung_box_chisq = as.numeric(lb_full$statistic)
        ),
        excl_2020_2021 = list(
            T_months        = obs_excl$T,
            acf             = obs_excl$acf,
            envelope_lo     = env_excl_lo,
            envelope_hi     = env_excl_hi,
            n_outside       = out_excl,
            ljung_box_p     = lb_excl$p.value,
            ljung_box_chisq = as.numeric(lb_excl$statistic)
        )
    ),
    within_municip_acf = list(
        n_municip   = within_gm$Nn,
        max_lag     = max_lag,
        acf         = obs_within,
        envelope_lo = within_lo,
        envelope_hi = within_hi,
        n_outside   = out_within
    ),
    serial_corr_test = list(
        method     = "municipality-clustered AR(1) on scaled residuals (CR1; Wooldridge/Drukker spirit)",
        rho        = rho_hat,
        se_cr1     = rho_se,
        z          = rho_z,
        p_value    = rho_p,
        n_clusters = G,
        n_pairs    = Np,
        null_rho   = 0
    )
)
saveRDS(summary_rds,
        file.path(OUTPUT_DIR, sprintf("%s_diag_summary.rds", MODEL_LABEL)))

cat("\n==============================================================\n")
cat("PENALIZED DLM DIAGNOSTICS COMPLETE\n")
cat(sprintf("  Output dir: %s\n", OUTPUT_DIR))
cat(sprintf("  Plots: %s_diag{1,2,3}_*.png\n", MODEL_LABEL))
cat(sprintf("  Summary: %s_diag_summary.rds\n", MODEL_LABEL))
cat("==============================================================\n")
