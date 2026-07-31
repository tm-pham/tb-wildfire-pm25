# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Figure 3 — threshold and biome lag-response composite
# ---------------------------------------------------------------------------- #
# Description:
#   2x2 composite combining the threshold comparison with the biome-stratified
#   lag-response:
#
#     A — Average monthly effect across PM2.5 high-exposure thresholds
#         (15 / 25 / 35 µg/m³). Point estimate with 80% (thick) + 95% (thin)
#         CIs per threshold; geometric mean of per-month rate ratios.
#     B — Full lag-response curve for the PRIMARY threshold (25 µg/m³) only.
#     C — Forest plot of the cumulative monthly PM2.5 effect by biome group
#         (geometric mean across lags).
#     D — Faceted lag-response curves, one panel per (merged) biome group.
#
#   Colour scheme (panels A & B, threshold side): the PRIMARY threshold
#   (25 µg/m³) is drawn in dark pink (#B5002B); the sensitivity thresholds
#   (15 / 35) recede in dark grey (#404040). Panels C & D use the biome
#   palette defined in code/config/biome_palette.R.
#
# Inputs:
#   * Panels A & B: three penalized-spline DLM threshold run folders (RUN_DIRS),
#     each carrying lag_response_stageB.rds with lag_basis / gamma / V_gamma
#     attributes (for the geometric-mean average effect).
#   * Panels C & D: one biome-stratified run folder (BIOME_RUN_DIR) with
#     cumulative_effects.rds, per-group lag_response_pm25_*.rds,
#     fit_metadata.rds, biome_distribution.rds.
#
# Outputs (written to OUTPUT_DIR; default FIGURES/manuscript/Figure3):
#   Fig3_threshold_biome_composite_<tag>.{pdf,png}
#   Fig3_panelA_threshold_avg_<tag>.csv
#   Fig3_panelB_lag_response_main_<tag>.csv
#   Fig3_panelC_biome_forest_<tag>.csv
#   Fig3_panelD_biome_lag_response_<tag>.csv
#   Fig3_threshold_biome_composite_<tag>_caption.txt
# ============================================================================ #

source(here::here("code", "config", "init.R"))

library(patchwork)

# ==============================================================================
# USER CONFIGURATION
# ==============================================================================

# --- Panels A & B: threshold runs --------------------------------------------
FOLDER <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized")

if (!exists("RUN_DIRS")) {
    RUN_DIRS <- c(
        "15" = file.path(FOLDER, "20260525_172106_GFED_fire_penalized_poisson_exceed15_k6_lag1_24_phaseFE"),
        "25" = file.path(FOLDER, "20260524_110158_GFED_fire_penalized_poisson_exceed25_k6_lag1_24_phaseFE"),
        "35" = file.path(FOLDER, "20260525_103804_GFED_fire_penalized_poisson_exceed35_k6_lag1_24_phaseFE")
    )
}
if (!exists("RESPONSE_FILE")) RESPONSE_FILE <- "lag_response_stageB.rds"

# --- Panels C & D: biome-stratified run --------------------------------------
if (!exists("BIOME_RUN_DIR")) {
    BIOME_RUN_DIR <- file.path(
        PANEL_RESULTS, "biome_stratified",
        "20260524_222832_GFED_fire_biome_biome_exceed25_penalized_k6_lag1_24_merged3_nono2_phaseFE"
    )
}
biome_results_dir <- file.path(BIOME_RUN_DIR, "results")

if (!exists("OUTPUT_DIR")) OUTPUT_DIR <- file.path(FIGURES, "manuscript",
                                                   "Figure3")

if (!exists("CI_LEVEL"))       CI_LEVEL       <- 0.95
if (!exists("CI_LEVEL_INNER")) CI_LEVEL_INNER <- 0.80
if (!exists("AVG_WINDOW_LAGS")) AVG_WINDOW_LAGS <- c(6, 18)

# Optional per-month contrast override for panel A (see Fig 3 for examples).
if (!exists("AVG_CONTRAST_PER_MONTH")) AVG_CONTRAST_PER_MONTH <- NULL
if (!exists("AVG_CONTRAST_LABEL"))     AVG_CONTRAST_LABEL     <- NULL

# --- Threshold colour scheme (panels A & B) ----------------------------------
# PRIMARY threshold = dark pink (#B5002B); sensitivity thresholds recede in
# dark grey (#404040).
if (!exists("MAIN_THRESHOLD")) MAIN_THRESHOLD <- "25"
if (!exists("MAIN_COLOR"))     MAIN_COLOR     <- "#B5002B"  # dark pink (primary)
if (!exists("OTHER_COLOR"))    OTHER_COLOR    <- "#404040"  # dark grey

extract_pm_source <- function(run_dir_path) {
    bn <- basename(run_dir_path)
    for (src in c("GFED_fire", "QFED_fire", "wildfire", "total")) {
        if (grepl(paste0("_", src, "_"), bn, fixed = TRUE)) return(src)
    }
    NA_character_
}

if (!exists("OUTPUT_TAG")) {
    base_tag <- gsub("^lag_response_|\\.rds$", "", basename(RESPONSE_FILE))
    srcs <- vapply(RUN_DIRS, extract_pm_source, character(1))
    src_tag <- srcs[1]
    OUTPUT_TAG <- if (!is.na(src_tag) && nzchar(src_tag)) {
        paste0(src_tag, "_", base_tag)
    } else {
        base_tag
    }
}

stopifnot(length(RUN_DIRS) == 3, !is.null(names(RUN_DIRS)))
missing_dirs <- RUN_DIRS[!dir.exists(RUN_DIRS)]
if (length(missing_dirs) > 0) {
    stop("RUN_DIRS contain paths that do not exist:\n  ",
         paste(sprintf("[%s] %s", names(missing_dirs), missing_dirs),
               collapse = "\n  "))
}
if (!dir.exists(biome_results_dir)) {
    stop("BIOME_RUN_DIR results folder not found:\n  ", biome_results_dir)
}

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

threshold_levels <- names(RUN_DIRS)
threshold_colors <- setNames(
    ifelse(threshold_levels == MAIN_THRESHOLD, MAIN_COLOR, OTHER_COLOR),
    threshold_levels
)
threshold_labels <- setNames(paste0(">", threshold_levels, " µg/m³"),
                             threshold_levels)
x_breaks <- seq_along(threshold_levels)


# ------------------------------------------------------------------------------
# Helpers (mirrors Fig 3)
# ------------------------------------------------------------------------------
locate_in_run <- function(run_dir, filename) {
    if (file.exists(filename)) return(filename)
    candidates <- c(
        file.path(run_dir, filename),
        file.path(run_dir, "results", filename)
    )
    hit <- candidates[file.exists(candidates)]
    if (length(hit) == 0) return(NA_character_)
    hit[1]
}

# Geometric-mean per-month effect over [lag_min, lag_max] with one or more CI
# levels. Returns a single-row data.frame with avg_pct_change, ci{level}_lo/hi.
compute_avg_in_window <- function(lag_curve, lag_min = NULL, lag_max = NULL,
                                  ci_levels = c(0.80, 0.95),
                                  scale_per_override = NULL) {
    lag_basis <- attr(lag_curve, "lag_basis")
    gamma_hat <- attr(lag_curve, "gamma")
    V_gamma   <- attr(lag_curve, "V_gamma")
    scale_per <- if (!is.null(scale_per_override)) scale_per_override
                 else attr(lag_curve, "scale_per")
    lag_pos   <- lag_curve$lag

    if (is.null(lag_min)) lag_min <- min(lag_pos)
    if (is.null(lag_max)) lag_max <- max(lag_pos)

    out_na <- function() {
        out <- data.frame(avg_pct_change = NA_real_, n_lags_in_window = 0L)
        for (cil in ci_levels) {
            tag <- as.character(round(cil * 100))
            out[[paste0("ci", tag, "_lo")]] <- NA_real_
            out[[paste0("ci", tag, "_hi")]] <- NA_real_
        }
        out
    }
    if (is.null(lag_basis) || is.null(gamma_hat) || is.null(V_gamma)) {
        return(out_na())
    }

    sel   <- lag_pos >= lag_min & lag_pos <= lag_max
    n_sub <- sum(sel)
    if (n_sub == 0) {
        warning("compute_avg_in_window: window does not overlap lag range.")
        return(out_na())
    }

    B_sub    <- lag_basis[sel, , drop = FALSE]
    w_sub    <- as.numeric(colSums(B_sub)) * scale_per
    beta_sub <- sum(w_sub * gamma_hat)
    se_sub   <- sqrt(as.numeric(t(w_sub) %*% V_gamma %*% w_sub))

    rr_cum <- exp(beta_sub)
    avg_rr <- rr_cum^(1 / n_sub)

    out <- data.frame(avg_pct_change = (avg_rr - 1) * 100,
                      n_lags_in_window = n_sub)
    for (cil in ci_levels) {
        z      <- qnorm(1 - (1 - cil) / 2)
        rr_lo  <- exp(beta_sub - z * se_sub)
        rr_hi  <- exp(beta_sub + z * se_sub)
        avg_lo <- rr_lo^(1 / n_sub)
        avg_hi <- rr_hi^(1 / n_sub)
        tag    <- as.character(round(cil * 100))
        out[[paste0("ci", tag, "_lo")]] <- (avg_lo - 1) * 100
        out[[paste0("ci", tag, "_hi")]] <- (avg_hi - 1) * 100
    }
    out
}

round_numeric_cols <- function(df, digits = 2) {
    for (col in names(df)) {
        x <- df[[col]]
        if (is.numeric(x) && !is.integer(x)) df[[col]] <- round(x, digits)
    }
    df
}


# ------------------------------------------------------------------------------
# Shared theme — boxed white panels at manuscript font sizes (Fig 3 style)
# ------------------------------------------------------------------------------
theme_fig <- theme_template() +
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
# PANELS A & B — threshold side
# ==============================================================================
lag_curves_by_thresh <- setNames(
    lapply(RUN_DIRS, function(rd) {
        lp <- locate_in_run(rd, RESPONSE_FILE)
        if (is.na(lp)) stop("RESPONSE_FILE not found in ", rd)
        readRDS(lp)
    }),
    threshold_levels
)

summary_list <- vector("list", length(threshold_levels))
names(summary_list) <- threshold_levels
for (thresh in threshold_levels) {
    lag_curve <- lag_curves_by_thresh[[thresh]]
    full_avg  <- compute_avg_in_window(
        lag_curve, ci_levels = c(CI_LEVEL_INNER, CI_LEVEL),
        scale_per_override = AVG_CONTRAST_PER_MONTH
    )
    summ <- data.frame(
        threshold              = thresh,
        scale_per              = attr(lag_curve, "scale_per"),
        avg_pct_change         = full_avg$avg_pct_change,
        avg_pct_change_ci80_lo = full_avg$ci80_lo,
        avg_pct_change_ci80_hi = full_avg$ci80_hi,
        avg_pct_change_ci95_lo = full_avg$ci95_lo,
        avg_pct_change_ci95_hi = full_avg$ci95_hi,
        lag_min_full           = min(lag_curve$lag),
        lag_max_full           = max(lag_curve$lag),
        avg_contrast_per_month = if (!is.null(AVG_CONTRAST_PER_MONTH)) {
            AVG_CONTRAST_PER_MONTH
        } else {
            attr(lag_curve, "scale_per")
        }
    )
    if (!is.null(AVG_WINDOW_LAGS)) {
        win_avg <- compute_avg_in_window(
            lag_curve, lag_min = AVG_WINDOW_LAGS[1], lag_max = AVG_WINDOW_LAGS[2],
            ci_levels = c(CI_LEVEL_INNER, CI_LEVEL),
            scale_per_override = AVG_CONTRAST_PER_MONTH
        )
        summ$avg_pct_change_window         <- win_avg$avg_pct_change
        summ$avg_pct_change_window_ci80_lo <- win_avg$ci80_lo
        summ$avg_pct_change_window_ci80_hi <- win_avg$ci80_hi
        summ$avg_pct_change_window_ci95_lo <- win_avg$ci95_lo
        summ$avg_pct_change_window_ci95_hi <- win_avg$ci95_hi
        summ$n_lags_in_window              <- win_avg$n_lags_in_window
    }
    summary_list[[thresh]] <- summ
}
summary_df <- do.call(rbind, summary_list)
rownames(summary_df) <- NULL
summary_df$threshold <- factor(summary_df$threshold, levels = threshold_levels)
summary_df$x_num     <- as.numeric(summary_df$threshold)

scale_per_val     <- unique(summary_df$scale_per)[1]
avg_contrast_val  <- unique(summary_df$avg_contrast_per_month)[1]
avg_contrast_text <- if (!is.null(AVG_CONTRAST_LABEL)) {
    AVG_CONTRAST_LABEL
} else {
    sprintf("+%g high-exposure days", avg_contrast_val)
}

# --- Panel A — average monthly effect: 80% (thick) + 95% (thin) CI overlay ----
full_window_label <- sprintf("All lags (%d-%d)",
    summary_df$lag_min_full[1], summary_df$lag_max_full[1])
window_label_str  <- if (!is.null(AVG_WINDOW_LAGS)) {
    sprintf("Lags %d-%d", AVG_WINDOW_LAGS[1], AVG_WINDOW_LAGS[2])
} else NULL

avg_long <- data.frame(
    threshold = summary_df$threshold,
    x_num     = summary_df$x_num,
    window    = factor(full_window_label,
                       levels = c(full_window_label, window_label_str)),
    avg       = summary_df$avg_pct_change,
    avg_lo80  = summary_df$avg_pct_change_ci80_lo,
    avg_hi80  = summary_df$avg_pct_change_ci80_hi,
    avg_lo95  = summary_df$avg_pct_change_ci95_lo,
    avg_hi95  = summary_df$avg_pct_change_ci95_hi
)
if (!is.null(AVG_WINDOW_LAGS)) {
    avg_long <- rbind(avg_long, data.frame(
        threshold = summary_df$threshold,
        x_num     = summary_df$x_num,
        window    = factor(window_label_str, levels = levels(avg_long$window)),
        avg       = summary_df$avg_pct_change_window,
        avg_lo80  = summary_df$avg_pct_change_window_ci80_lo,
        avg_hi80  = summary_df$avg_pct_change_window_ci80_hi,
        avg_lo95  = summary_df$avg_pct_change_window_ci95_lo,
        avg_hi95  = summary_df$avg_pct_change_window_ci95_hi
    ))
}

DODGE_W <- 0.35
p_avg <- ggplot(avg_long,
        aes(x = x_num, y = avg, color = threshold,
            shape = window, group = interaction(threshold, window))) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_errorbar(aes(ymin = avg_lo95, ymax = avg_hi95),
        position = position_dodge(width = DODGE_W),
        width = 0.12, linewidth = 0.5) +
    geom_linerange(aes(ymin = avg_lo80, ymax = avg_hi80),
        position = position_dodge(width = DODGE_W), linewidth = 1.8) +
    geom_point(position = position_dodge(width = DODGE_W),
        size = 4, fill = "white", stroke = 1.0) +
    scale_color_manual(values = threshold_colors, guide = "none") +
    scale_shape_manual(
        values = setNames(c(16, 21)[seq_along(levels(avg_long$window))],
                          levels(avg_long$window)),
        name = NULL) +
    scale_x_continuous(breaks = x_breaks,
        labels = threshold_labels[threshold_levels],
        limits = c(0.5, length(threshold_levels) + 0.5),
        expand = expansion(mult = 0)) +
    labs(
        x = expression("PM"[2.5] * " threshold"),
        y = sprintf("Avg change in TB notification rate\n(%%, per %s)",
                    avg_contrast_text)
    ) +
    theme_fig +
    theme(
        plot.margin          = margin(t = 6, r = 8, b = 6, l = 8),
        legend.position      = c(0.02, 0.98),
        legend.text          = element_text(size = 11),
        legend.justification = c(0, 1),
        legend.background    = element_rect(fill = "white", color = NA),
        legend.key.height    = unit(0.4, "cm")
    )

# --- Panel B — lag-response curve, PRIMARY threshold only ---------------------
main_lag_curve <- lag_curves_by_thresh[[MAIN_THRESHOLD]]
main_thresh_num <- suppressWarnings(as.numeric(MAIN_THRESHOLD))
main_thresh_title <- if (!is.na(main_thresh_num)) {
    bquote("PM"[2.5] ~ "threshold: >" ~ .(main_thresh_num) ~ "µg/m"^3)
} else {
    bquote("PM"[2.5] ~ "threshold: >" ~ .(MAIN_THRESHOLD) ~ "µg/m"^3)
}
lag_breaks_B <- seq(min(main_lag_curve$lag), max(main_lag_curve$lag), by = 2)

p_lag <- ggplot(main_lag_curve, aes(x = lag, y = pct_change)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
        fill = MAIN_COLOR, alpha = 0.25) +
    geom_line(color = MAIN_COLOR, linewidth = 1.2) +
    geom_point(color = MAIN_COLOR, size = 2.6) +
    scale_x_continuous(breaks = lag_breaks_B) +
    labs(
        x = "Lag (months)",
        y = sprintf("%% change in TB notification rate\nper +%d high-exposure days",
                    scale_per_val),
        title = main_thresh_title
    ) +
    theme_fig +
    theme(
        plot.title  = element_text(face = "bold", size = 12),
        plot.margin = margin(t = 6, r = 8, b = 6, l = 8)
    )


# ==============================================================================
# PANELS C & D — biome side (from Fig 4 results)
# ==============================================================================
biome_fit_meta <- readRDS(file.path(biome_results_dir, "fit_metadata.rds"))
GROUP_LEVELS_M <- biome_fit_meta$GROUP_LEVELS
region_clean_M <- biome_fit_meta$region_clean
SCALE_PER_M    <- biome_fit_meta$SCALE_PER
THRESHOLD_M    <- biome_fit_meta$THRESHOLD
MIN_LAG_M      <- biome_fit_meta$MIN_LAG
MAX_LAG_M      <- biome_fit_meta$MAX_LAG
n_lags_M       <- length(biome_fit_meta$lags)

GROUP_COLORS_M <- biome_fit_meta$GROUP_COLORS
if (is.null(GROUP_COLORS_M)) {
    GROUP_COLORS_M <- vapply(GROUP_LEVELS_M, function(gl) {
        if (gl %in% names(BIOME_COLORS)) return(BIOME_COLORS[[gl]])
        first <- trimws(strsplit(gl, "\\+")[[1]][1])
        if (first %in% names(BIOME_COLORS)) return(BIOME_COLORS[[first]])
        "grey50"
    }, character(1))
    names(GROUP_COLORS_M) <- GROUP_LEVELS_M
}

cum_eff_M <- readRDS(file.path(biome_results_dir, "cumulative_effects.rds"))
HAS_INNER_CI_M <- all(c("beta", "se") %in% names(cum_eff_M))
if (HAS_INNER_CI_M) {
    z80 <- qnorm(0.90)
    cum_eff_M$rr_lo80 <- exp(cum_eff_M$beta - z80 * cum_eff_M$se)
    cum_eff_M$rr_hi80 <- exp(cum_eff_M$beta + z80 * cum_eff_M$se)
}

lag_curves_M <- lapply(seq_along(GROUP_LEVELS_M), function(i) {
    readRDS(file.path(biome_results_dir,
        paste0("lag_response_pm25_", region_clean_M[i], ".rds"))) %>%
        mutate(group = GROUP_LEVELS_M[i])
})
overlay_pm_M <- bind_rows(lag_curves_M)
overlay_pm_M$group <- factor(overlay_pm_M$group, levels = GROUP_LEVELS_M)

biome_dist_M <- readRDS(file.path(biome_results_dir, "biome_distribution.rds"))

# Panel C y-axis labels are biome names only; the per-stratum municipality /
# case counts are reported in the caption instead (keeps the y-axis text narrow
# so panel A's y-title is not pushed out by column alignment).
forest_labels_C <- setNames(GROUP_LEVELS_M, GROUP_LEVELS_M)
forest_colors_C <- setNames(GROUP_COLORS_M[GROUP_LEVELS_M], forest_labels_C)

# Per-stratum counts string for the caption.
group_counts_txt <- paste(
    vapply(GROUP_LEVELS_M, function(reg) {
        brow <- biome_dist_M[biome_dist_M$biome == reg, ]
        if (nrow(brow) > 0 && "total_cases" %in% names(brow)) {
            sprintf("%s (%s municipalities, %s notified cases)", reg,
                format(brow$n_municip[1], big.mark = ","),
                format(brow$total_cases[1], big.mark = ","))
        } else if (nrow(brow) > 0) {
            sprintf("%s (%s municipalities)", reg,
                format(brow$n_municip[1], big.mark = ","))
        } else reg
    }, character(1)),
    collapse = "; "
)

# --- Panel C — forest plot of cumulative PM2.5 effect (geometric mean) --------
pm_summary_C <- cum_eff_M %>%
    filter(pollutant == "PM2.5") %>%
    mutate(
        avg_pct      = (rr^(1 / n_lags_M) - 1) * 100,
        avg_pct_lo   = (rr_lower^(1 / n_lags_M) - 1) * 100,
        avg_pct_hi   = (rr_upper^(1 / n_lags_M) - 1) * 100,
        avg_pct_lo80 = if (HAS_INNER_CI_M) (rr_lo80^(1 / n_lags_M) - 1) * 100 else NA_real_,
        avg_pct_hi80 = if (HAS_INNER_CI_M) (rr_hi80^(1 / n_lags_M) - 1) * 100 else NA_real_,
        group        = factor(forest_labels_C[group],
                              levels = rev(forest_labels_C))
    )

p_forest_C <- ggplot(pm_summary_C,
        aes(x = avg_pct, y = group, color = group, fill = group)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    geom_errorbar(aes(xmin = avg_pct_lo, xmax = avg_pct_hi),
        width = 0.18, linewidth = 0.8, orientation = "y")
if (HAS_INNER_CI_M) {
    p_forest_C <- p_forest_C +
        geom_linerange(aes(xmin = avg_pct_lo80, xmax = avg_pct_hi80),
            linewidth = 2.2)
}
p_forest_C <- p_forest_C +
    geom_point(shape = 21, fill = "white", size = 3.0, stroke = 0.6) +
    scale_color_manual(values = forest_colors_C, guide = "none") +
    scale_fill_manual(values = forest_colors_C, guide = "none") +
    labs(
        x = bquote(atop("Avg monthly % change in TB notification rate",
                        "per " * .(SCALE_PER_M) ~ "additional high-exposure days," ~
                            PM[2.5] ~ ">" ~ .(THRESHOLD_M) ~ mu * "g/m"^3)),
        y = NULL
    ) +
    theme_fig +
    theme(
        axis.text.y = element_text(size = 11),
        plot.margin = margin(t = 6, r = 8, b = 6, l = 8)
    )

# --- Panel D — faceted lag-response curves ------------------------------------
n_groups_M   <- length(GROUP_LEVELS_M)
ncol_facet_D <- if (n_groups_M >= 4) ceiling(n_groups_M / 2) else 1

p_facets_D <- ggplot(overlay_pm_M, aes(x = lag)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper,
            fill = group), alpha = 0.15) +
    geom_line(aes(y = pct_change, color = group), linewidth = 1.0) +
    geom_point(aes(y = pct_change, color = group), size = 1.4) +
    scale_color_manual(values = GROUP_COLORS_M, guide = "none") +
    scale_fill_manual(values = GROUP_COLORS_M, guide = "none") +
    scale_x_continuous(breaks = seq(MIN_LAG_M, MAX_LAG_M, by = 2)) +
    facet_wrap(~ group, ncol = ncol_facet_D, scales = "free_y") +
    labs(
        x = "Lag (months)",
        y = bquote(atop("% change in TB notification rate",
                        "per " * .(SCALE_PER_M) ~ "additional high-exposure days"))
    ) +
    theme_fig +
    theme(
        strip.background = element_rect(fill = "gray95", color = "black",
                                        linewidth = 0.4),
        strip.text       = element_text(face = "bold", size = 11),
        panel.spacing    = unit(0.5, "lines"),
        plot.margin      = margin(t = 6, r = 8, b = 6, l = 8)
    )


# ==============================================================================
# COMPOSE + SAVE
# ==============================================================================
# free(p_avg, ...): panel A shares its column with the wider y-axis tick labels
# of panel C (biome names). Without this, patchwork stretches panel A's
# tick-label column to panel C's width and right-justifies A's short numeric
# ticks, leaving a large gap between A's y-axis title and its tick labels.
# free()-ing A's left labels lets them hug A's panel while A/C panel edges stay
# aligned.
composite <- free(p_avg, type = "label", side = "l") +
    p_lag + p_forest_C + p_facets_D +
    plot_layout(
        design  = "AB\nCD",
        widths  = c(1, 1.7),
        heights = c(1, 1)
    ) +
    plot_annotation(
        tag_levels = "A",
        theme = theme(
            plot.tag        = element_text(face = "bold", size = 14),
            plot.background = element_rect(fill = "white", color = NA)
        )
    )

pdf_path <- file.path(OUTPUT_DIR,
    sprintf("Fig3_threshold_biome_composite_%s.pdf", OUTPUT_TAG))
png_path <- file.path(OUTPUT_DIR,
    sprintf("Fig3_threshold_biome_composite_%s.png", OUTPUT_TAG))

ggsave(pdf_path, composite, width = 16, height = 11,
       device = cairo_pdf, bg = "white")
ggsave(png_path, composite, width = 16, height = 11,
       dpi = FIGURE_DPI, bg = "white")


# ==============================================================================
# CSV outputs (underlying panel data)
# ==============================================================================
# Panel A — per-threshold avg effect (full + window) with 80/95% CIs.
panelA_rows <- list()
for (i in seq_len(nrow(summary_df))) {
    row <- summary_df[i, ]
    panelA_rows[[length(panelA_rows) + 1]] <- data.frame(
        threshold      = as.character(row$threshold),
        window         = full_window_label,
        lag_min        = row$lag_min_full,
        lag_max        = row$lag_max_full,
        n_lags         = row$lag_max_full - row$lag_min_full + 1,
        scale_per      = row$scale_per,
        avg_pct_change = row$avg_pct_change,
        ci80_lo        = row$avg_pct_change_ci80_lo,
        ci80_hi        = row$avg_pct_change_ci80_hi,
        ci95_lo        = row$avg_pct_change_ci95_lo,
        ci95_hi        = row$avg_pct_change_ci95_hi
    )
    if (!is.null(AVG_WINDOW_LAGS)) {
        panelA_rows[[length(panelA_rows) + 1]] <- data.frame(
            threshold      = as.character(row$threshold),
            window         = window_label_str,
            lag_min        = AVG_WINDOW_LAGS[1],
            lag_max        = AVG_WINDOW_LAGS[2],
            n_lags         = row$n_lags_in_window,
            scale_per      = row$scale_per,
            avg_pct_change = row$avg_pct_change_window,
            ci80_lo        = row$avg_pct_change_window_ci80_lo,
            ci80_hi        = row$avg_pct_change_window_ci80_hi,
            ci95_lo        = row$avg_pct_change_window_ci95_lo,
            ci95_hi        = row$avg_pct_change_window_ci95_hi
        )
    }
}
panelA_df   <- round_numeric_cols(do.call(rbind, panelA_rows))
panelA_path <- file.path(OUTPUT_DIR,
    sprintf("Fig3_panelA_threshold_avg_%s.csv", OUTPUT_TAG))
write.csv(panelA_df, panelA_path, row.names = FALSE)

# Panel B — primary-threshold lag-response curve.
panelB_df <- round_numeric_cols(data.frame(
    threshold        = MAIN_THRESHOLD,
    lag              = main_lag_curve$lag,
    pct_change       = main_lag_curve$pct_change,
    pct_change_lower = main_lag_curve$pct_change_lower,
    pct_change_upper = main_lag_curve$pct_change_upper
))
panelB_path <- file.path(OUTPUT_DIR,
    sprintf("Fig3_panelB_lag_response_main_%s.csv", OUTPUT_TAG))
write.csv(panelB_df, panelB_path, row.names = FALSE)

# Panel C — biome forest estimates.
panelC_df <- cum_eff_M %>%
    filter(pollutant == "PM2.5") %>%
    mutate(
        avg_pct      = (rr^(1 / n_lags_M) - 1) * 100,
        avg_pct_lo   = (rr_lower^(1 / n_lags_M) - 1) * 100,
        avg_pct_hi   = (rr_upper^(1 / n_lags_M) - 1) * 100,
        avg_pct_lo80 = if (HAS_INNER_CI_M) (rr_lo80^(1 / n_lags_M) - 1) * 100 else NA_real_,
        avg_pct_hi80 = if (HAS_INNER_CI_M) (rr_hi80^(1 / n_lags_M) - 1) * 100 else NA_real_
    ) %>%
    left_join(
        biome_dist_M %>% select(biome, any_of("total_cases")) %>%
            rename(group = biome),
        by = "group") %>%
    select(group, pollutant,
           any_of(c("n_municip", "n_obs", "total_cases")),
           rr, rr_lower, rr_upper,
           any_of(c("beta", "se", "rr_lo80", "rr_hi80")),
           avg_pct, avg_pct_lo, avg_pct_hi, avg_pct_lo80, avg_pct_hi80) %>%
    mutate(across(any_of(c("rr", "rr_lower", "rr_upper", "beta", "se",
                           "rr_lo80", "rr_hi80", "avg_pct", "avg_pct_lo",
                           "avg_pct_hi", "avg_pct_lo80", "avg_pct_hi80")),
                  ~ round(.x, 2)))
panelC_path <- file.path(OUTPUT_DIR,
    sprintf("Fig3_panelC_biome_forest_%s.csv", OUTPUT_TAG))
write.csv(panelC_df, panelC_path, row.names = FALSE)

# Panel D — biome lag-response curves.
panelD_df <- overlay_pm_M %>%
    mutate(group = as.character(group)) %>%
    select(group, lag, pct_change, pct_change_lower, pct_change_upper,
           any_of(c("rr", "rr_lower", "rr_upper", "beta", "se")))
panelD_path <- file.path(OUTPUT_DIR,
    sprintf("Fig3_panelD_biome_lag_response_%s.csv", OUTPUT_TAG))
write.csv(panelD_df, panelD_path, row.names = FALSE)


# ==============================================================================
# CAPTION
# ==============================================================================
caption_lines <- c(
    paste0(
        "Figure 3. Lag-response relationship between wildfire-related ",
        "PM2.5 exposure and TB notification rates, across high-exposure ",
        "thresholds (A, B) and Brazilian biome groups (C, D), Jan 1, 2003 - ",
        "Dec 1, 2023."
    ),
    "",
    paste0(
        "(A) Average monthly percent change in TB notification rates per ",
        avg_contrast_text, ", by PM2.5 high-exposure threshold (>15, >25, >35 ",
        "µg/m³). Points are the geometric mean of per-month rate ratios across ",
        "the lag window, expressed as percent change; thick bars show the 80% ",
        "confidence interval and thin bars the 95% confidence interval, both ",
        "from Conley spatial HAC standard errors (300 km cutoff). Filled ",
        "circles use the full lag range (lags ", min(main_lag_curve$lag), "-",
        max(main_lag_curve$lag), "); open circles restrict the geometric mean ",
        "to lags ", AVG_WINDOW_LAGS[1], "-", AVG_WINDOW_LAGS[2], ". The primary ",
        "threshold (>25 µg/m³) is drawn in dark pink; the >15 and >35 µg/m³ ",
        "sensitivity thresholds are drawn in dark grey. The dashed horizontal ",
        "line indicates no effect."
    ),
    "",
    paste0(
        "(B) Lag-response curve for the primary threshold (>25 µg/m³). The ",
        "solid line shows the mean percent change in TB notification rates per ",
        "+", scale_per_val, " additional high-exposure days at each lag, with ",
        "the shaded 95% confidence interval. The dashed line indicates no ",
        "effect."
    ),
    "",
    paste0(
        "(C) Forest plot of biome-stratified average monthly percent change in ",
        "TB notification rate per ", SCALE_PER_M, " additional high-exposure ",
        "days (PM2.5 > ", THRESHOLD_M, " µg/m³), reported as the geometric mean ",
        "of lag-specific effects across lags ", MIN_LAG_M, "-", MAX_LAG_M, ". ",
        "Points are point estimates; thick bars are 80% and thin bars 95% ",
        "confidence intervals. Biomes were grouped a priori into ",
        paste(GROUP_LEVELS_M, collapse = ", "), ". The number of ",
        "municipalities and total notified TB cases per stratum are: ",
        group_counts_txt, "."
    ),
    "",
    paste0(
        "(D) Lag-response curves by biome group, from the same biome-stratified ",
        "penalized Poisson fixed-effect model as (C). Solid lines are mean ",
        "estimates; shaded bands are 95% confidence intervals. Lag is shown in ",
        "months from exposure (", MIN_LAG_M, "-", MAX_LAG_M, ")."
    )
)
caption_path <- file.path(OUTPUT_DIR,
    sprintf("Fig3_threshold_biome_composite_%s_caption.txt", OUTPUT_TAG))
writeLines(caption_lines, con = caption_path)


cat("\n==============================================================\n")
cat("Figure 3 (threshold + biome composite) saved\n")
cat("==============================================================\n")
cat(paste(c(pdf_path, png_path, panelA_path, panelB_path,
            panelC_path, panelD_path, caption_path), collapse = "\n"), "\n")
