# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-06-15
# Title: Supplementary - wildfire vs GFED4.1s PM2.5 inventory comparison
#        (lag-response curve, average effect, peak-lag distribution)
# ---------------------------------------------------------------------------- #
# Description:
#   Three-panel supplementary figure comparing the penalized-spline DLM results
#   for the two wildfire-related PM2.5 inventories at the primary
#   specification (>25 ug/m3 high-exposure days, k=6, lag 1-24 months,
#   muni + state x year + state x month FEs, log-population offset). The two
#   runs are identical in every modelling choice and differ ONLY in the PM2.5
#   input product, so they isolate exposure-measurement sensitivity:
#     - "wildfire" run -> QFED2.5 wildfire-related PM2.5 (sensitivity).
#     - "GFED"     run -> GFED4.1s wildfire-related PM2.5 (Hu et al. 2025,
#                   ESSD, https://doi.org/10.5194/essd-17-3741-2025); primary.
#
#   Panel A: lag-response curves overlaid, one per inventory, with pointwise 95%
#            credible ribbons (the curves themselves, directly comparable).
#   Panel B: the average per-lag-month effect (or cumulative, see EFFECT_METRIC)
#            as a point estimate + 95% CI per inventory.
#   Panel C: posterior distribution of the peak lag (argmax of the lag-response)
#            per inventory, as a half-boxplot + jittered posterior draws.
#
# Inputs (per run folder, under results/):
#   lag_response_stageB.rds  - lag / pct_change(+CI) cols; lag_basis / gamma /
#                              V_gamma / scale_per attributes (for the peak sim).
#   cumulative_effects.rds   - 1-row summary with pct_change & avg_pct_change(+CI).
#
# Outputs (FIGURES/manuscript/Supplementary/<base_name>/):
#   <base_name>.{png,pdf}
#   <base_name>_lag_curves.csv
#   <base_name>_effect_summary.csv
#   <base_name>_peak_lag_quantiles.csv
#   <base_name>_caption.txt
# ============================================================================ #

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

suppressPackageStartupMessages({
    library(patchwork)
})

# ==============================================================================
# USER CONFIGURATION
# ==============================================================================
FOLDER <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized")

if (!exists("RUN_DIRS")) {
    RUN_DIRS <- c(
        wildfire = file.path(FOLDER,
            "20261123_215615_wildfire_penalized_poisson_exceed25_k8_lag1_24_feSY_SM_phaseFE"),
        GFED     = file.path(FOLDER,
            "20261122_210802_GFED_fire_penalized_poisson_exceed25_k8_lag1_24_feSY_SM_phaseFE")
    )
}
if (!exists("RESPONSE_FILE"))   RESPONSE_FILE   <- "lag_response_stageB.rds"
if (!exists("CUMULATIVE_FILE")) CUMULATIVE_FILE <- "cumulative_effects.rds"

# Effect summarised in panel B: "avg" = mean per-lag-month % change (the average
# height of the curve); "cumulative" = summed % change across lags 1-24.
if (!exists("EFFECT_METRIC")) EFFECT_METRIC <- "avg"
stopifnot(EFFECT_METRIC %in% c("avg", "cumulative"))

# Inventory display labels and colours. GFED is the manuscript primary and keeps
# the project-wide primary dark pink (COLOR_PRIMARY, defined in config.R and used
# across the Fig5 PAF / DLNM figures); QFED2.5 in teal-blue. The "wildfire" run
# is QFED2.5.
INVENTORY_LEVELS <- names(RUN_DIRS)                  # c("wildfire", "GFED")
INVENTORY_LABELS <- c(wildfire = "QFED2.5",
                      GFED     = "GFED4.1s (primary)")
INVENTORY_COLORS <- c(wildfire = "#1F6F8B",
                      GFED     = COLOR_PRIMARY)

# Posterior peak-lag settings (match FigS_threshold_peak_lag_distribution.R).
if (!exists("N_SIM"))                 N_SIM                 <- 10000
if (!exists("PEAK_TYPE"))             PEAK_TYPE             <- "max"
if (!exists("SEED"))                  SEED                  <- 42
if (!exists("PEAK_SEARCH_LAGS"))      PEAK_SEARCH_LAGS      <- c(3, 22)
if (!exists("PEAK_PROMINENCE_RATIO")) PEAK_PROMINENCE_RATIO <- 1.0
if (!exists("FILTER_POSITIVE_PEAKS")) FILTER_POSITIVE_PEAKS <- FALSE

# Output canvas (inches).
OUT_WIDTH  <- 10
OUT_HEIGHT <- 8.5

# --- validation ---------------------------------------------------------------
stopifnot(length(RUN_DIRS) == 2, !is.null(names(RUN_DIRS)),
          all(INVENTORY_LEVELS %in% names(INVENTORY_LABELS)),
          all(INVENTORY_LEVELS %in% names(INVENTORY_COLORS)))
missing_dirs <- RUN_DIRS[!dir.exists(RUN_DIRS)]
if (length(missing_dirs) > 0) {
    stop("RUN_DIRS contain paths that do not exist:\n  ",
         paste(sprintf("[%s] %s", names(missing_dirs), missing_dirs),
               collapse = "\n  "))
}

# ==============================================================================
# Helpers
# ==============================================================================
# ==============================================================================
# 1. LOAD lag-response curves + cumulative/average effects
# ==============================================================================
lag_curves <- setNames(lapply(INVENTORY_LEVELS, function(inv) {
    lp <- locate_in_run(RUN_DIRS[[inv]], RESPONSE_FILE, required = FALSE)
    if (is.na(lp)) stop(RESPONSE_FILE, " not found in ", RUN_DIRS[[inv]])
    readRDS(lp)
}), INVENTORY_LEVELS)

cum_effects <- setNames(lapply(INVENTORY_LEVELS, function(inv) {
    cp <- locate_in_run(RUN_DIRS[[inv]], CUMULATIVE_FILE, required = FALSE)
    if (is.na(cp)) stop(CUMULATIVE_FILE, " not found in ", RUN_DIRS[[inv]])
    readRDS(cp)
}), INVENTORY_LEVELS)

# Per-month exposure contrast (scale_per): identical across runs (P25->P95 high-
# exposure-day contrast). Warn and use the first run's value if they ever differ.
scale_pers    <- vapply(lag_curves, function(lc) attr(lc, "scale_per"), numeric(1))
scale_per_val <- attr(lag_curves[[1]], "scale_per")
if (length(unique(scale_pers)) > 1) {
    warning("scale_per differs across inventories (",
            paste(scale_pers, collapse = ", "),
            "); y-axis label uses the first run's value (", scale_per_val, ").")
}

inv_factor <- function(x) factor(x, levels = INVENTORY_LEVELS,
                                 labels = INVENTORY_LABELS[INVENTORY_LEVELS])
plot_colors <- setNames(INVENTORY_COLORS[INVENTORY_LEVELS],
                        INVENTORY_LABELS[INVENTORY_LEVELS])

# ==============================================================================
# 2. SHARED THEME (matches FigS_threshold_* manuscript figures)
# ==============================================================================
theme_comparison <- theme_template() +
    theme(
        panel.background  = element_rect(fill = "white", color = NA),
        plot.background   = element_rect(fill = "white", color = NA),
        legend.background = element_rect(fill = "white", color = NA),
        panel.grid.minor  = element_blank(),
        panel.grid.major  = element_blank(),
        panel.border      = element_rect(fill = NA, color = "black",
                                         linewidth = 0.5),
        axis.line         = element_blank(),
        axis.title        = element_text(size = 13, face = "plain"),
        axis.text         = element_text(size = 12, face = "plain"),
        legend.position   = "none"
    )

y_lab_curve <- sprintf(
    "%% change in TB notification rate\nper +%d high-exposure days",
    as.integer(round(scale_per_val))
)

# ==============================================================================
# 3. PANEL A - lag-response curves overlaid
# ==============================================================================
curve_df <- do.call(rbind, lapply(INVENTORY_LEVELS, function(inv) {
    lc <- lag_curves[[inv]]
    data.frame(inventory = inv, lag = lc$lag,
               pct = lc$pct_change,
               lo  = lc$pct_change_lower,
               hi  = lc$pct_change_upper)
}))
curve_df$inventory <- inv_factor(curve_df$inventory)

lag_rng    <- range(curve_df$lag)
lag_breaks <- sort(unique(c(lag_rng[1], seq(4, lag_rng[2] - 1, by = 4), lag_rng[2])))

p_curves <- ggplot(curve_df, aes(x = lag, y = pct, group = inventory)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = inventory), alpha = 0.18) +
    geom_line(aes(color = inventory), linewidth = 1.1) +
    geom_point(aes(color = inventory), size = 1.3) +
    scale_color_manual(values = plot_colors, name = NULL) +
    scale_fill_manual(values = plot_colors, guide = "none") +
    scale_x_continuous(breaks = lag_breaks) +
    labs(x = "Lag (months)", y = y_lab_curve) +
    theme_comparison +
    theme(legend.position   = "top",
          legend.text       = element_text(size = 12),
          legend.key        = element_rect(fill = "white", color = NA),
          # theme_template() draws a (clipped) black frame around the legend;
          # drop it and give the top margin room so the keys are not cut off.
          legend.background     = element_blank(),
          legend.box.background = element_blank(),
          legend.box.spacing    = unit(2, "pt"),
          legend.margin         = margin(2, 6, 2, 6),
          plot.margin           = margin(t = 14, r = 12, b = 6, l = 8))

# ==============================================================================
# 4. PANEL B - average (or cumulative) effect, point + 95% CI per inventory
# ==============================================================================
# 80% and 95% credible bands. The stored 95% bounds are exactly log-symmetric
# about the point estimate (built with qnorm(0.975) on the log-RR scale), so we
# recover the posterior SE from them and form the 80% band the same way. Works
# for both the average per-lag-month effect (avg_rr*) and the cumulative (rr*).
effect_band <- function(ce, metric) {
    if (metric == "avg") {
        rr <- ce$avg_rr; lo95 <- ce$avg_rr_lower; hi95 <- ce$avg_rr_upper
    } else {
        rr <- ce$rr;     lo95 <- ce$rr_lower;     hi95 <- ce$rr_upper
    }
    se_log <- (log(hi95) - log(lo95)) / (2 * qnorm(0.975))
    z80    <- qnorm(0.90)
    data.frame(
        est  = (rr - 1) * 100,
        lo95 = (lo95 - 1) * 100,
        hi95 = (hi95 - 1) * 100,
        lo80 = (exp(log(rr) - z80 * se_log) - 1) * 100,
        hi80 = (exp(log(rr) + z80 * se_log) - 1) * 100
    )
}
effect_df <- do.call(rbind, lapply(INVENTORY_LEVELS, function(inv) {
    cbind(inventory = inv, effect_band(cum_effects[[inv]], EFFECT_METRIC))
}))
# Reverse the factor so the first inventory (QFED2.5) plots on TOP of the
# horizontal forest (ggplot draws the first level at the bottom).
effect_df$inventory <- factor(effect_df$inventory,
                              levels = rev(INVENTORY_LEVELS),
                              labels = INVENTORY_LABELS[rev(INVENTORY_LEVELS)])

x_lab_effect <- if (EFFECT_METRIC == "avg") {
    "Average % change per lag-month"
} else {
    sprintf("Cumulative %% change (lags %d-%d)", lag_rng[1], lag_rng[2])
}

# Tiered interval: thin bar = 95% CI (with caps), thick bar = 80% CI, point =
# estimate. Both bars share the inventory colour so each reads as one interval.
p_effect <- ggplot(effect_df, aes(y = inventory, color = inventory)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    geom_errorbar(aes(xmin = lo95, xmax = hi95), orientation = "y",
                  width = 0.16, linewidth = 0.8) +
    geom_linerange(aes(xmin = lo80, xmax = hi80), orientation = "y",
                   linewidth = 2.6) +
    geom_point(aes(x = est), shape = 21, fill = "white", size = 3.4,
               stroke = 1.1) +
    scale_color_manual(values = plot_colors, guide = "none") +
    labs(x = x_lab_effect, y = NULL) +
    theme_comparison +
    theme(plot.margin = margin(t = 6, r = 12, b = 6, l = 8),
          axis.text.y = element_text(size = 12))

# ==============================================================================
# 5. PANEL C - peak-lag posterior distribution per inventory
# ==============================================================================
draws_list <- vector("list", length(INVENTORY_LEVELS))
names(draws_list) <- INVENTORY_LEVELS
lag_range  <- range(lag_curves[[1]]$lag)

for (inv in INVENTORY_LEVELS) {
    peak_draws <- simulate_peaks(lag_curves[[inv]], N_SIM, SEED,
                                 search_range         = PEAK_SEARCH_LAGS,
                                 prominence_threshold = PEAK_PROMINENCE_RATIO,
                                 peak_type            = PEAK_TYPE)
    n_total    <- nrow(peak_draws)
    peak_draws <- peak_draws[!peak_draws$low_prominence, , drop = FALSE]
    if (FILTER_POSITIVE_PEAKS) {
        peak_draws <- peak_draws[peak_draws$peak_pct > 0, , drop = FALSE]
    }
    cat(sprintf("[%s] kept %d / %d peak-lag draws (median peak lag = %.1f mo)\n",
                inv, nrow(peak_draws), n_total, median(peak_draws$peak_lag)))
    draws_list[[inv]] <- transform(peak_draws, inventory = inv)
}
draws_df <- do.call(rbind, draws_list)
draws_df$inventory <- factor(draws_df$inventory, levels = INVENTORY_LEVELS,
                             labels = INVENTORY_LABELS[INVENTORY_LEVELS])
draws_df$x_num <- as.numeric(draws_df$inventory)

full_lag_min <- lag_range[1]
full_lag_max <- lag_range[2]

# Half-boxplot stats (2.5 / 25 / 50 / 75 / 97.5 quantiles) per inventory.
BOX_MIN_HEIGHT <- 0.4
box_stats <- do.call(rbind, lapply(
    split(draws_df, draws_df$inventory),
    function(d) {
        qs  <- quantile(d$peak_lag, probs = c(0.025, 0.25, 0.5, 0.75, 0.975),
                        names = FALSE)
        ylo <- qs[2]; ymid <- qs[3]; yhi <- qs[4]
        if (yhi - ylo < BOX_MIN_HEIGHT) {
            ylo <- ymid - BOX_MIN_HEIGHT / 2
            yhi <- ymid + BOX_MIN_HEIGHT / 2
        }
        data.frame(inventory = d$inventory[1], x_num = d$x_num[1],
                   ymin = qs[1], ylo = ylo, ymid = ymid, yhi = yhi, ymax = qs[5])
    }
))
box_stats$inventory <- factor(box_stats$inventory,
                              levels = INVENTORY_LABELS[INVENTORY_LEVELS])

# Jittered subsample of posterior draws (cap per inventory for legibility).
JITTER_N <- min(1000, nrow(draws_df) / length(INVENTORY_LEVELS))
draws_jitter <- do.call(rbind, lapply(
    split(draws_df, draws_df$inventory),
    function(d) if (nrow(d) > JITTER_N) d[sample.int(nrow(d), JITTER_N), ] else d
))
draws_jitter$x_num <- as.numeric(draws_jitter$inventory)

y_breaks <- pretty(c(full_lag_min, full_lag_max), n = 10)
y_breaks <- y_breaks[y_breaks >= full_lag_min & y_breaks <= full_lag_max]
x_breaks <- seq_along(INVENTORY_LEVELS)

BOX_HALF_WIDTH <- 0.10
BOX_GAP        <- 0.02
BOX_CENTER     <- -(BOX_HALF_WIDTH + BOX_GAP)
JIT_CENTER     <-  BOX_HALF_WIDTH + BOX_GAP
JIT_HALF_WIDTH <- 0.05
CAP_HALF       <- BOX_HALF_WIDTH * 0.45

p_peak <- ggplot() +
    geom_segment(data = box_stats,
        aes(x = x_num + BOX_CENTER, xend = x_num + BOX_CENTER,
            y = ymin, yend = ymax, color = inventory), linewidth = 0.5) +
    geom_segment(data = box_stats,
        aes(x = x_num + BOX_CENTER - CAP_HALF, xend = x_num + BOX_CENTER + CAP_HALF,
            y = ymin, yend = ymin, color = inventory), linewidth = 0.5) +
    geom_segment(data = box_stats,
        aes(x = x_num + BOX_CENTER - CAP_HALF, xend = x_num + BOX_CENTER + CAP_HALF,
            y = ymax, yend = ymax, color = inventory), linewidth = 0.5) +
    geom_rect(data = box_stats,
        aes(xmin = x_num + BOX_CENTER - BOX_HALF_WIDTH,
            xmax = x_num + BOX_CENTER + BOX_HALF_WIDTH,
            ymin = ylo, ymax = yhi, fill = inventory),
        color = "gray25", linewidth = 0.4, alpha = 0.9) +
    geom_segment(data = box_stats,
        aes(x = x_num + BOX_CENTER - BOX_HALF_WIDTH,
            xend = x_num + BOX_CENTER + BOX_HALF_WIDTH,
            y = ymid, yend = ymid), color = "gray15", linewidth = 0.7) +
    geom_jitter(data = draws_jitter,
        aes(x = x_num + JIT_CENTER, y = peak_lag, color = inventory),
        width = JIT_HALF_WIDTH, height = 0.25, alpha = 0.30, size = 0.55) +
    scale_fill_manual(values = plot_colors, guide = "none") +
    scale_color_manual(values = plot_colors, guide = "none") +
    scale_x_continuous(breaks = x_breaks,
                       labels = INVENTORY_LABELS[INVENTORY_LEVELS],
                       limits = c(0.5, length(INVENTORY_LEVELS) + 0.5),
                       expand = expansion(mult = 0)) +
    scale_y_continuous(breaks = y_breaks) +
    coord_cartesian(ylim = c(full_lag_min - 0.5, full_lag_max + 0.5)) +
    labs(x = NULL, y = "Peak lag (months)") +
    theme_comparison +
    theme(plot.margin = margin(t = 6, r = 8, b = 6, l = 8),
          axis.text.x = element_text(size = 12))

# ==============================================================================
# 6. COMPOSITE  (A on top, B | C below)
# ==============================================================================
# free(type = "label") lets panel A's y-axis title hug its own axis text instead
# of being pushed far left to align with panel B's long inventory labels (which
# otherwise opens a large gap between the A title and its numeric axis labels).
composite <- free(p_curves, type = "label", side = "l") /
    (p_effect | p_peak) +
    plot_layout(heights = c(1.05, 1)) +
    plot_annotation(
        tag_levels = "A",
        theme = theme(plot.tag = element_text(face = "plain", size = 16))
    )

# ==============================================================================
# 7. SAVE FIGURE + DATA + CAPTION
# ==============================================================================
base_name  <- "FigS_wildfire_GFED_inventory_comparison"
output_dir <- file.path(FIGURES, "manuscript", "Supplementary", base_name)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(file.path(output_dir, paste0(base_name, ".png")), composite,
       width = OUT_WIDTH, height = OUT_HEIGHT, dpi = FIGURE_DPI, bg = "white")
ggsave(file.path(output_dir, paste0(base_name, ".pdf")), composite,
       width = OUT_WIDTH, height = OUT_HEIGHT, device = cairo_pdf, bg = "white")

# Underlying data ---------------------------------------------------------------
write.csv(curve_df, file.path(output_dir, paste0(base_name, "_lag_curves.csv")),
          row.names = FALSE)

# Effect summary: both metrics, both inventories, with 80% and 95% bands (panel
# B uses EFFECT_METRIC).
effect_summary <- do.call(rbind, lapply(INVENTORY_LEVELS, function(inv) {
    ce  <- cum_effects[[inv]]
    avg <- effect_band(ce, "avg")
    cum <- effect_band(ce, "cumulative")
    data.frame(
        inventory           = inv,
        scale_per           = scale_per_val,
        avg_pct_change      = avg$est,
        avg_pct_change_lo80 = avg$lo80, avg_pct_change_hi80 = avg$hi80,
        avg_pct_change_lo95 = avg$lo95, avg_pct_change_hi95 = avg$hi95,
        cum_pct_change      = cum$est,
        cum_pct_change_lo80 = cum$lo80, cum_pct_change_hi80 = cum$hi80,
        cum_pct_change_lo95 = cum$lo95, cum_pct_change_hi95 = cum$hi95
    )
}))
num_cols <- setdiff(names(effect_summary), "inventory")
effect_summary[num_cols] <- round(effect_summary[num_cols], 3)
write.csv(effect_summary,
          file.path(output_dir, paste0(base_name, "_effect_summary.csv")),
          row.names = FALSE)

# Peak-lag quantiles.
peak_q <- do.call(rbind, lapply(INVENTORY_LEVELS, function(inv) {
    d  <- draws_df[as.numeric(draws_df$inventory) ==
                       match(inv, INVENTORY_LEVELS), ]
    qs <- quantile(d$peak_lag, probs = c(0.025, 0.25, 0.5, 0.75, 0.975),
                   names = FALSE)
    data.frame(inventory = inv, n_draws = nrow(d),
               median_peak_lag = qs[3], q25 = qs[2], q75 = qs[4],
               q025 = qs[1], q975 = qs[5], IQR_peak_lag = qs[4] - qs[2])
}))
pq_num <- setdiff(names(peak_q), c("inventory", "n_draws"))
peak_q[pq_num] <- round(peak_q[pq_num], 2)
write.csv(peak_q,
          file.path(output_dir, paste0(base_name, "_peak_lag_quantiles.csv")),
          row.names = FALSE)

cat("\n✓ Inventory-comparison figure saved to:", output_dir, "\n")

# ==============================================================================
# 8. CAPTION
# ==============================================================================
eff_word  <- if (EFFECT_METRIC == "avg") "average per-lag-month" else "cumulative"
caption_lines <- c(
    paste0(
        "Figure SX. Sensitivity of the wildfire-PM2.5 -> TB lag-response to the ",
        "choice of PM2.5 inventory, Brazil, Jan 1, 2003 - Dec 31, 2023."
    ),
    "",
    paste0(
        "All three panels compare two penalized-spline distributed-lag models ",
        "that are identical in every modelling choice (>25 ug/m3 high-exposure ",
        "days, penalized lag basis k=8, lags 1-24 months, municipality + ",
        "state x year + state x month fixed effects, log-population offset, ",
        "Conley HAC standard errors at 300 km) and differ ONLY in the ",
        "wildfire-related PM2.5 input product: QFED2.5 versus GFED4.1s ",
        "(the manuscript primary). They therefore isolate sensitivity to ",
        "exposure measurement."
    ),
    "",
    paste0(
        "(A) Lag-response curves: estimated percent change in the TB ",
        "notification rate per +", as.integer(round(scale_per_val)),
        " high-exposure days per month (the P25-to-P95 exposure contrast) as a ",
        "function of lag (in months), overlaid for the two inventories. Lines ",
        "are posterior point estimates with points at each integer lag; shaded ",
        "bands are pointwise 95% credible intervals."
    ),
    paste0(
        "(B) ", tools::toTitleCase(eff_word), " effect: the ", eff_word,
        " percent change in the TB notification rate across the 1-24 month lag ",
        "window for each inventory, shown as the point estimate with its 80% ",
        "(thick bar) and 95% (thin bar) credible intervals (dashed line at no ",
        "effect)."
    ),
    paste0(
        "(C) Peak-lag distribution: posterior distribution of the peak lag ",
        "(argmax of the lag-response curve) for each inventory. ",
        format(N_SIM, big.mark = ","), " coefficient vectors were drawn from ",
        "the Bayesian posterior of each fit and mapped to a lag-response curve ",
        "via the lag basis; the peak lag of each draw is the lag (in months) at ",
        "which its lag-response is maximal, searched over lags ",
        PEAK_SEARCH_LAGS[1], "-", PEAK_SEARCH_LAGS[2], " months. Each ",
        "half-boxplot shows the 25th, 50th (thick line), and 75th percentiles ",
        "(box) with whiskers at the 2.5th and 97.5th percentiles; jittered ",
        "points to the right show a subsample of individual posterior draws."
    ),
    "",
    paste0(
        "Data sources: both wildfire-related PM2.5 inventories are from Hu ",
        "et al. 2025 (ESSD, https://doi.org/10.5194/essd-17-3741-2025): GFED4.1s ",
        "(Zenodo https://doi.org/10.5281/zenodo.15493914, manuscript primary) ",
        "and QFED2.5 (Zenodo https://doi.org/10.5281/zenodo.15496596, ",
        "sensitivity). TB notifications from SINAN."
    )
)
writeLines(caption_lines,
           con = file.path(output_dir, paste0(base_name, "_caption.txt")),
           useBytes = TRUE)
cat("✓ Caption written to:",
    file.path(output_dir, paste0(base_name, "_caption.txt")), "\n")
