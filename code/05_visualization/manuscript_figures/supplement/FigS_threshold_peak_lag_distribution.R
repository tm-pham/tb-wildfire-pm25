# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-06-10
# Title: Supplementary - peak-lag (argmax) posterior distribution across PM2.5
#        high-exposure thresholds
# ---------------------------------------------------------------------------- #
# Description:
#   Standalone supplementary version of the OLD Figure 3 panel B: the posterior
#   distribution of the PEAK LAG (argmax of the lag-response curve) for each of
#   the three PM2.5 high-exposure thresholds (15 / 25 / 35 µg/m³), drawn as a
#   half-boxplot (2.5 / 25 / 50 / 75 / 97.5 quantiles) alongside jittered
#   posterior draws.
#
#   For each threshold's penalized-spline DLM fit, N_SIM gamma vectors are drawn
#   from the Bayesian posterior (MASS::mvrnorm on gamma_hat / V_gamma), each
#   mapped to a lag-response curve via the lag basis; the argmax lag of every
#   draw (searched within PEAK_SEARCH_LAGS) is that draw's peak lag. The primary
#   threshold (25 µg/m³) is highlighted in dark pink; the sensitivity thresholds
#   (15 / 35) recede in dark grey, matching the original Figure 3 / poster.
#
# Inputs:
#   Three penalized-spline DLM threshold run folders (RUN_DIRS), each carrying
#   lag_response_stageB.rds with lag_basis / gamma / V_gamma attributes.
#
# Outputs (FIGURES/manuscript/Supplementary/<base_name>/):
#   <base_name>.{png,pdf}
#   <base_name>_peak_lag_quantiles.csv
#   <base_name>_caption.txt
# ============================================================================ #

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

# ==============================================================================
# USER CONFIGURATION
# ==============================================================================
FOLDER <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized")

if (!exists("RUN_DIRS")) {
    RUN_DIRS <- c(
        "15" = file.path(FOLDER, "20261123_182144_GFED_fire_penalized_poisson_exceed15_k8_lag1_24_feSY_SM_phaseFE"),
        "25" = file.path(FOLDER, "20261122_210802_GFED_fire_penalized_poisson_exceed25_k8_lag1_24_feSY_SM_phaseFE"),
        "35" = file.path(FOLDER, "20261123_183256_GFED_fire_penalized_poisson_exceed35_k8_lag1_24_feSY_SM_phaseFE")
    )
}
if (!exists("RESPONSE_FILE")) RESPONSE_FILE <- "lag_response_stageB.rds"

# Posterior + peak settings (match the original Figure 3).
if (!exists("N_SIM"))                 N_SIM                 <- 10000
if (!exists("PEAK_TYPE"))             PEAK_TYPE             <- "max"
if (!exists("SEED"))                  SEED                  <- 42
if (!exists("PEAK_SEARCH_LAGS"))      PEAK_SEARCH_LAGS      <- c(3, 22)
if (!exists("PEAK_PROMINENCE_RATIO")) PEAK_PROMINENCE_RATIO <- 1.0
if (!exists("FILTER_POSITIVE_PEAKS")) FILTER_POSITIVE_PEAKS <- FALSE

# Threshold colour scheme: primary (25) dark pink; sensitivities recede in grey.
if (!exists("MAIN_THRESHOLD")) MAIN_THRESHOLD <- "25"
if (!exists("MAIN_COLOR"))     MAIN_COLOR     <- "#B5002B"
if (!exists("OTHER_COLOR"))    OTHER_COLOR    <- "#404040"

# Output canvas (inches).
OUT_WIDTH  <- 6
OUT_HEIGHT <- 6

stopifnot(length(RUN_DIRS) == 3, !is.null(names(RUN_DIRS)))
missing_dirs <- RUN_DIRS[!dir.exists(RUN_DIRS)]
if (length(missing_dirs) > 0) {
    stop("RUN_DIRS contain paths that do not exist:\n  ",
         paste(sprintf("[%s] %s", names(missing_dirs), missing_dirs),
               collapse = "\n  "))
}

threshold_levels <- names(RUN_DIRS)
threshold_colors <- setNames(
    ifelse(threshold_levels == MAIN_THRESHOLD, MAIN_COLOR, OTHER_COLOR),
    threshold_levels
)
threshold_labels <- setNames(paste0(">", threshold_levels, " µg/m³"),
                             threshold_levels)

# OUTPUT_TAG: <pm source>_<response tag>, e.g. GFED_fire_stageB.
base_tag   <- gsub("^lag_response_|\\.rds$", "", basename(RESPONSE_FILE))
src_tag    <- extract_pm_source(RUN_DIRS[[1]])
OUTPUT_TAG <- if (!is.na(src_tag) && nzchar(src_tag)) {
    paste0(src_tag, "_", base_tag)
} else {
    base_tag
}

# ==============================================================================
# Helpers
# ==============================================================================
# ==============================================================================
# Per-threshold posterior peak-lag draws
# ==============================================================================
draws_list <- vector("list", length(threshold_levels))
names(draws_list) <- threshold_levels
lag_range  <- NULL

for (thresh in threshold_levels) {
    run_dir  <- RUN_DIRS[[thresh]]
    lag_path <- locate_in_run(run_dir, RESPONSE_FILE, required = FALSE)
    if (is.na(lag_path)) stop(RESPONSE_FILE, " not found in ", run_dir)
    lag_curve <- readRDS(lag_path)
    lag_range <- range(lag_curve$lag)

    peak_draws <- simulate_peaks(lag_curve, N_SIM, SEED,
                                 search_range         = PEAK_SEARCH_LAGS,
                                 prominence_threshold = PEAK_PROMINENCE_RATIO,
                                 peak_type            = PEAK_TYPE)
    n_total    <- nrow(peak_draws)
    peak_draws <- peak_draws[!peak_draws$low_prominence, , drop = FALSE]
    if (FILTER_POSITIVE_PEAKS) {
        peak_draws <- peak_draws[peak_draws$peak_pct > 0, , drop = FALSE]
    }
    cat(sprintf("[threshold %s] kept %d / %d draws (median peak lag = %.1f mo)\n",
                thresh, nrow(peak_draws), n_total, median(peak_draws$peak_lag)))
    draws_list[[thresh]] <- transform(peak_draws, threshold = thresh)
}

draws_df <- do.call(rbind, draws_list)
draws_df$threshold <- factor(draws_df$threshold, levels = threshold_levels)

full_lag_min <- lag_range[1]
full_lag_max <- lag_range[2]

# ==============================================================================
# Shared theme (matches the original Figure 3 panels)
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
        axis.text         = element_text(size = 12, face = "plain")
    )

# ==============================================================================
# Peak-lag distribution: half-boxplot + jittered posterior draws
# ==============================================================================
JITTER_N <- min(1000, nrow(draws_df) / length(threshold_levels))
draws_jitter <- do.call(rbind, lapply(
    split(draws_df, draws_df$threshold),
    function(d) if (nrow(d) > JITTER_N) d[sample.int(nrow(d), JITTER_N), ] else d
))
draws_df$x_num     <- as.numeric(draws_df$threshold)
draws_jitter$x_num <- as.numeric(draws_jitter$threshold)

# Y-axis spans the full lag range of the fit so the panel reads consistently
# regardless of PEAK_SEARCH_LAGS.
y_breaks <- pretty(c(full_lag_min, full_lag_max), n = 10)
y_breaks <- y_breaks[y_breaks >= full_lag_min & y_breaks <= full_lag_max]
x_breaks <- seq_along(threshold_levels)

BOX_MIN_HEIGHT <- 0.4
box_stats <- do.call(rbind, lapply(
    split(draws_df, draws_df$threshold),
    function(d) {
        qs  <- quantile(d$peak_lag, probs = c(0.025, 0.25, 0.5, 0.75, 0.975),
                        names = FALSE)
        ylo <- qs[2]; ymid <- qs[3]; yhi <- qs[4]
        if (yhi - ylo < BOX_MIN_HEIGHT) {
            ylo <- ymid - BOX_MIN_HEIGHT / 2
            yhi <- ymid + BOX_MIN_HEIGHT / 2
        }
        data.frame(threshold = d$threshold[1], x_num = d$x_num[1],
                   ymin = qs[1], ylo = ylo, ymid = ymid, yhi = yhi, ymax = qs[5])
    }
))
box_stats$threshold <- factor(box_stats$threshold, levels = threshold_levels)

BOX_HALF_WIDTH <- 0.10
BOX_GAP        <- 0.02
BOX_CENTER     <- -(BOX_HALF_WIDTH + BOX_GAP)
JIT_CENTER     <-  BOX_HALF_WIDTH + BOX_GAP
JIT_HALF_WIDTH <- 0.05
CAP_HALF       <- BOX_HALF_WIDTH * 0.45

p_peak <- ggplot() +
    geom_segment(
        data = box_stats,
        aes(x = x_num + BOX_CENTER, xend = x_num + BOX_CENTER,
            y = ymin, yend = ymax, color = threshold),
        linewidth = 0.5
    ) +
    geom_segment(
        data = box_stats,
        aes(x = x_num + BOX_CENTER - CAP_HALF, xend = x_num + BOX_CENTER + CAP_HALF,
            y = ymin, yend = ymin, color = threshold),
        linewidth = 0.5
    ) +
    geom_segment(
        data = box_stats,
        aes(x = x_num + BOX_CENTER - CAP_HALF, xend = x_num + BOX_CENTER + CAP_HALF,
            y = ymax, yend = ymax, color = threshold),
        linewidth = 0.5
    ) +
    geom_rect(
        data = box_stats,
        aes(xmin = x_num + BOX_CENTER - BOX_HALF_WIDTH,
            xmax = x_num + BOX_CENTER + BOX_HALF_WIDTH,
            ymin = ylo, ymax = yhi, fill = threshold),
        color = "gray25", linewidth = 0.4, alpha = 0.9
    ) +
    geom_segment(
        data = box_stats,
        aes(x = x_num + BOX_CENTER - BOX_HALF_WIDTH,
            xend = x_num + BOX_CENTER + BOX_HALF_WIDTH,
            y = ymid, yend = ymid),
        color = "gray15", linewidth = 0.7
    ) +
    geom_jitter(
        data = draws_jitter,
        aes(x = x_num + JIT_CENTER, y = peak_lag, color = threshold),
        width = JIT_HALF_WIDTH, height = 0.25, alpha = 0.30, size = 0.55
    ) +
    scale_fill_manual(values = threshold_colors, guide = "none") +
    scale_color_manual(values = threshold_colors, guide = "none") +
    scale_x_continuous(
        breaks = x_breaks, labels = threshold_labels[threshold_levels],
        limits = c(0.5, length(threshold_levels) + 0.5), expand = expansion(mult = 0)
    ) +
    scale_y_continuous(breaks = y_breaks) +
    coord_cartesian(ylim = c(full_lag_min - 0.5, full_lag_max + 0.5)) +
    labs(x = expression("PM"[2.5] * " threshold"), y = "Peak lag (months)") +
    theme_comparison +
    theme(
        aspect.ratio = 1,   # square (quadratisch) plotting panel
        plot.margin  = margin(t = 6, r = 8, b = 6, l = 8),
        axis.title   = element_text(size = 13, face = "plain"),
        axis.text    = element_text(size = 12, face = "plain")
    )

# ==============================================================================
# Save
# ==============================================================================
base_name  <- paste0("FigS_threshold_peak_lag_distribution_", OUTPUT_TAG)
output_dir <- file.path(FIGURES, "manuscript", "Supplementary", base_name)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(file.path(output_dir, paste0(base_name, ".png")), p_peak,
       width = OUT_WIDTH, height = OUT_HEIGHT, dpi = FIGURE_DPI, bg = "white")
ggsave(file.path(output_dir, paste0(base_name, ".pdf")), p_peak,
       width = OUT_WIDTH, height = OUT_HEIGHT, device = cairo_pdf, bg = "white")

# Peak-lag quantiles CSV (the quantitative backbone of the figure).
peak_q <- do.call(rbind, lapply(threshold_levels, function(th) {
    d  <- draws_df[draws_df$threshold == th, ]
    qs <- quantile(d$peak_lag, probs = c(0.025, 0.25, 0.5, 0.75, 0.975),
                   names = FALSE)
    data.frame(threshold = th, n_draws = nrow(d),
               median_peak_lag = qs[3], q25 = qs[2], q75 = qs[4],
               q025 = qs[1], q975 = qs[5], IQR_peak_lag = qs[4] - qs[2])
}))
num_cols <- setdiff(names(peak_q), c("threshold", "n_draws"))
peak_q[num_cols] <- round(peak_q[num_cols], 2)
write.csv(peak_q,
          file.path(output_dir, paste0(base_name, "_peak_lag_quantiles.csv")),
          row.names = FALSE)

cat("\n✓ Peak-lag distribution figure saved to:", output_dir, "\n")

# ==============================================================================
# Figure caption (saved alongside as .txt)
# ==============================================================================
caption_lines <- c(
    paste0(
        "Figure SX. Posterior distribution of the peak lag (argmax of the ",
        "lag-response curve) for wildfire-related PM2.5 high-exposure ",
        "thresholds, Brazil, Jan 1, 2003 – Dec 31, 2023."
    ),
    "",
    paste0(
        "For each of the three PM2.5 high-exposure thresholds (>15, >25, and ",
        ">35 µg/m³), ", format(N_SIM, big.mark = ","), " coefficient ",
        "vectors were drawn from the Bayesian posterior of the penalized-spline ",
        "distributed-lag model (gamma ~ N(gamma_hat, V_gamma)) and mapped to a ",
        "lag-response curve via the lag basis. The peak lag of each draw is the ",
        "lag (in months) at which its lag-response is maximal, searched over ",
        "lags ", PEAK_SEARCH_LAGS[1], "-", PEAK_SEARCH_LAGS[2], " months. Each ",
        "half-boxplot shows the 25th, 50th (thick line), and 75th percentiles ",
        "(box) with whiskers at the 2.5th and 97.5th percentiles of the peak-lag ",
        "posterior; jittered points to the right show a subsample of the ",
        "individual posterior draws. The primary threshold (25 µg/m³) ",
        "is drawn in dark pink; the sensitivity thresholds (15 / 35 µg/m³) ",
        "in dark grey."
    ),
    "",
    paste0(
        "Data source: wildfire-related PM2.5 from the Global Fire Emissions ",
        "Database (GFED4.1s; Hu et al. 2025, ",
        "https://doi.org/10.5194/essd-17-3741-2025)."
    )
)
writeLines(caption_lines,
           con = file.path(output_dir, paste0(base_name, "_caption.txt")))
cat("✓ Caption written to:",
    file.path(output_dir, paste0(base_name, "_caption.txt")), "\n")
