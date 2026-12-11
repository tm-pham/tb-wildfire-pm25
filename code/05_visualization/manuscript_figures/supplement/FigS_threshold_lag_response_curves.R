# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-06-10
# Title: Supplementary - lag-response curves across PM2.5 high-exposure
#        thresholds (stacked, one row per threshold)
# ---------------------------------------------------------------------------- #
# Description:
#   Full lag-response curves (% change in TB notification rate vs lag, in
#   months) for the three PM2.5 high-exposure thresholds (15 / 25 / 35 µg/m³),
#   stacked as one facet row per threshold and sharing a common x- and y-axis so
#   the curves are directly comparable. Each row is the point-estimate curve
#   (line + points) with its pointwise 95% credible ribbon, drawn in the
#   threshold colour scheme of the original Figure 3 / poster (primary 25 µg/m³
#   in dark pink, sensitivities 15 / 35 µg/m³ in dark grey). This is the same
#   lag-response object as the new Figure 3 panel B, shown here for all three
#   thresholds rather than the primary only.
#
# Inputs:
#   Three penalized-spline DLM threshold run folders (RUN_DIRS), each carrying
#   lag_response_stageB.rds with columns lag / pct_change / pct_change_lower /
#   pct_change_upper and a scale_per attribute (per-month exposure contrast).
#
# Outputs (FIGURES/manuscript/Supplementary/<base_name>/):
#   <base_name>.{png,pdf}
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

# Threshold colour scheme: primary (25) dark pink; sensitivities recede in grey.
if (!exists("MAIN_THRESHOLD")) MAIN_THRESHOLD <- "25"
if (!exists("MAIN_COLOR"))     MAIN_COLOR     <- "#B5002B"
if (!exists("OTHER_COLOR"))    OTHER_COLOR    <- "#404040"

# Output canvas (inches). Three stacked rows over a 1-24 month lag axis.
OUT_WIDTH  <- 7
OUT_HEIGHT <- 9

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
facet_labels <- setNames(paste0(">", threshold_levels, " µg/m³"),
                         threshold_levels)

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
# Load lag-response curves and assemble a long data frame
# ==============================================================================
lag_curves <- setNames(lapply(threshold_levels, function(th) {
    lp <- locate_in_run(RUN_DIRS[[th]], RESPONSE_FILE, required = FALSE)
    if (is.na(lp)) stop(RESPONSE_FILE, " not found in ", RUN_DIRS[[th]])
    readRDS(lp)
}), threshold_levels)

# Per-month exposure contrast (`scale_per`) used for the y-axis label. It is the
# same across thresholds (the P25->P95 high-exposure-day contrast); warn and use
# the primary threshold's value if a run ever disagrees.
scale_pers    <- vapply(lag_curves, function(lc) attr(lc, "scale_per"), numeric(1))
scale_per_val <- attr(lag_curves[[MAIN_THRESHOLD]], "scale_per")
if (length(unique(scale_pers)) > 1) {
    warning("scale_per differs across thresholds (",
            paste(scale_pers, collapse = ", "),
            "); y-axis label uses the primary threshold's value (",
            scale_per_val, ").")
}

curve_df <- do.call(rbind, lapply(threshold_levels, function(th) {
    lc <- lag_curves[[th]]
    data.frame(threshold = th, lag = lc$lag,
               pct = lc$pct_change,
               lo  = lc$pct_change_lower,
               hi  = lc$pct_change_upper)
}))
curve_df$threshold <- factor(curve_df$threshold, levels = threshold_levels)

# X-axis breaks span the full lag window with the endpoints (1 and 24 months)
# as the first and last labels, plus regular 4-month interior ticks.
lag_rng    <- range(curve_df$lag)
lag_breaks <- sort(unique(c(lag_rng[1],
                            seq(4, lag_rng[2] - 1, by = 4),
                            lag_rng[2])))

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
# Stacked lag-response curves (one row per threshold, shared axes)
# ==============================================================================
p_curves <- ggplot(curve_df, aes(x = lag, y = pct)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = threshold), alpha = 0.25) +
    geom_line(aes(color = threshold), linewidth = 1.1) +
    geom_point(aes(color = threshold), size = 1.6) +
    facet_wrap(~ threshold, ncol = 1,
               labeller = labeller(threshold = facet_labels)) +
    scale_color_manual(values = threshold_colors, guide = "none") +
    scale_fill_manual(values  = threshold_colors, guide = "none") +
    scale_x_continuous(breaks = lag_breaks) +
    labs(
        x = "Lag (months)",
        y = sprintf(
            "%% change in TB notification rate per +%d high-exposure days",
            as.integer(round(scale_per_val))
        )
    ) +
    theme_comparison +
    theme(
        strip.text       = element_text(face = "bold", size = 12),
        strip.background = element_rect(fill = "white", color = NA),
        plot.margin      = margin(t = 6, r = 10, b = 6, l = 8)
    )

# ==============================================================================
# Save
# ==============================================================================
base_name  <- paste0("FigS_threshold_lag_response_curves_", OUTPUT_TAG)
output_dir <- file.path(FIGURES, "manuscript", "Supplementary", base_name)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(file.path(output_dir, paste0(base_name, ".png")), p_curves,
       width = OUT_WIDTH, height = OUT_HEIGHT, dpi = FIGURE_DPI, bg = "white")
ggsave(file.path(output_dir, paste0(base_name, ".pdf")), p_curves,
       width = OUT_WIDTH, height = OUT_HEIGHT, device = cairo_pdf, bg = "white")

cat("\n✓ Stacked lag-response figure saved to:", output_dir, "\n")

# ==============================================================================
# Figure caption (saved alongside as .txt)
# ==============================================================================
caption_lines <- c(
    paste0(
        "Figure SX. Lag-response curves for wildfire-related PM2.5 ",
        "high-exposure thresholds, Brazil, Jan 1, 2003 – Dec 31, 2023."
    ),
    "",
    paste0(
        "Each panel shows the estimated percent change in the TB notification ",
        "rate per +", as.integer(round(scale_per_val)), " high-exposure days ",
        "per month (the P25-to-P95 exposure contrast) as a function of lag (in ",
        "months), from the penalized-spline distributed-lag model for one PM2.5 ",
        "high-exposure threshold: (A) >15, (B) >25 (primary), and (C) >35 ",
        "µg/m³. Lines are posterior point estimates with points at each ",
        "integer lag; shaded bands are pointwise 95% credible intervals. All ",
        "three panels share a common x- and y-axis so the curves are directly ",
        "comparable. The primary threshold (25 µg/m³) is drawn in dark pink; ",
        "the sensitivity thresholds (15 / 35 µg/m³) in dark grey."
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
