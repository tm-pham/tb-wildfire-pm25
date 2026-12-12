# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - PM2.5 -> TB lag-response by HIV status (pooled interaction model)
# ---------------------------------------------------------------------------- #
# Description:
#   HIV-status effect modification of the wildfire-PM2.5 -> tuberculosis
#   lag-response, from the single penalized-spline interaction model fitted by
#   04_analysis/threshold/14_hiv_stratification/run_hiv_interaction.R (stacked
#   panel, one HIV-specific penalized lag block per group, joint Conley HAC
#   vcov over both blocks, omnibus Wald test of equal cumulative effects).
#   Groups: HIV-positive vs HIV-negative or unknown status
#   (cases_hiv_positive + cases_hiv_negative = total_cases by construction).
#
#   Two separate figures (no in-plot titles; described in the captions):
#     Figure 1 (lag-response): (A) HIV-positive and (B) HIV-negative or
#       unknown-status lag-response curves, stacked, y-axes free: % change in
#       the TB notification rate per +SCALE_PER high-exposure days at each
#       monthly lag (points = lag-specific estimates, band = 95% Conley CI).
#     Figure 2 (lag-averaged effect): average monthly effect (geometric mean
#       over lags 1-24) per group, point + 80% (thick) and 95% (thin) Conley
#       intervals, with the omnibus heterogeneity p-value annotated.
#
#   The lag-response .rds files label their vcov "bam default (Bayesian
#   posterior)" only because the run script subsets the joint Conley matrix
#   (dropping its vcov_type attribute) before passing it as vcov_override;
#   the CIs ARE the joint Conley (300 km) ones, as is the heterogeneity test.
#
# Inputs (override before sourcing if needed):
#   HIV_RUN_DIR - run directory of run_hiv_interaction.R (default: latest
#                 *_hiv_interact_exceed25_penalized_k8_lag1_24_phaseFE run under
#                 {PANEL_RESULTS}/hiv_stratified/)
# Outputs (OUTPUT_DIR; default {FIGURES}/manuscript/Supplementary/
#          FigS_hiv_effect_modification/):
#   FigS_hiv_effect_modification_lag_response.{pdf,png}
#   FigS_hiv_effect_modification_average_effect.{pdf,png}
#   FigS_hiv_effect_modification_effects.csv
#   FigS_hiv_effect_modification_lag_response_caption.txt     (results-free)
#   FigS_hiv_effect_modification_average_effect_caption.txt   (results-free)
#   FigS_hiv_effect_modification_accompanying_text.txt        (with numbers)
# ============================================================================ #

source(here::here("00_config/init.R"))
library(patchwork)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

if (!exists("HIV_RUN_DIR")) {
  .hiv_base <- file.path(PANEL_RESULTS, "hiv_stratified")
  .cands <- list.dirs(.hiv_base, recursive = FALSE)
  .cands <- .cands[grepl("_hiv_interaction_hiv_interact_exceed25_penalized_k8_lag1_24_phaseFE$",
                         basename(.cands))]
  # Only completed runs (interaction test written at the end of the run).
  .cands <- .cands[file.exists(file.path(.cands, "results", "interaction_test_pm25.rds"))]
  if (length(.cands) == 0) stop("No completed HIV interaction run under ", .hiv_base)
  # Timestamp-prefixed folder names: lexical sort = chronological.
  HIV_RUN_DIR <- .cands[order(basename(.cands))][length(.cands)]
}
if (!exists("OUTPUT_DIR")) {
  OUTPUT_DIR <- file.path(FIGURES, "manuscript", "Supplementary",
                          "FigS_hiv_effect_modification")
}
BASE_NAME <- "FigS_hiv_effect_modification"

# Group keys (map to lag_response_pm25_<key>.rds), labels and colours
# (colours as in run_hiv_interaction.R).
HIV_KEYS   <- c("hiv_pos", "hiv_neg")
HIV_LABELS <- c(hiv_pos = "HIV-positive", hiv_neg = "HIV-negative or unknown")
HIV_COLORS <- c("HIV-positive" = "#7A0177", "HIV-negative or unknown" = "#377EB8")
label_levels <- unname(HIV_LABELS[HIV_KEYS])

# Peak-lag posterior settings (mirror the sex / threshold figures).
N_SIM                 <- 10000
SEED                  <- 42
PEAK_SEARCH_LAGS      <- c(3, 22)
PEAK_PROMINENCE_RATIO <- 1.0

# Canvas sizes match the frames the current Supplementary Figs 51-52 occupy
# (7 x 5 in and 8 x 4 in), so the images swap in without changing aspect.
LAG_FIG_W <- 7; LAG_FIG_H <- 5
AVG_FIG_W <- 8; AVG_FIG_H <- 4

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
message("Using HIV_RUN_DIR: ", HIV_RUN_DIR)


# ==============================================================================
# LOAD RESULTS
# ==============================================================================

meta     <- readRDS(locate_in_run(HIV_RUN_DIR, "fit_metadata.rds"))
int_test <- readRDS(locate_in_run(HIV_RUN_DIR, "interaction_test_pm25.rds"))
stopifnot(nrow(int_test) == 1)
P_HET     <- int_test$p_value
CHI2_HET  <- int_test$chi2_stat
DF_HET    <- int_test$df
VCOV_HET  <- int_test$vcov
if (!grepl("Conley", VCOV_HET)) warning("Heterogeneity test is not on the Conley vcov: ", VCOV_HET)

THRESHOLD     <- meta$THRESHOLD
MIN_LAG       <- meta$MIN_LAG
MAX_LAG       <- meta$MAX_LAG
LAG_K         <- meta$LAG_K
SCALE_PER     <- meta$SCALE_PER
CONLEY_CUTOFF <- as.numeric(sub(".*cutoff = ([0-9.]+) km.*", "\\1", VCOV_HET))
message(sprintf("Heterogeneity: Wald chi2(%d) = %.3f, p = %.4f [%s]",
                DF_HET, CHI2_HET, P_HET, VCOV_HET))

# Collapse a lag vector into ranges, e.g. c(3,4,5,9) -> "3-5, 9".
lag_ranges <- function(x) {
  if (length(x) == 0) return("")
  runs <- split(x, cumsum(c(1, diff(x) != 1)))
  paste(vapply(runs, function(r) if (length(r) > 1) paste0(min(r), "-", max(r)) else as.character(r), ""),
        collapse = ", ")
}

lag_curves <- list()
avg_rows   <- list()
peak_rows  <- list()
for (k in HIV_KEYS) {
  label <- unname(HIV_LABELS[k])
  lc <- readRDS(locate_in_run(HIV_RUN_DIR, paste0("lag_response_pm25_", k, ".rds")))
  stopifnot(isTRUE(all.equal(attr(lc, "scale_per"), SCALE_PER)))

  a <- compute_avg(lc, ci_levels = c(0.80, 0.95))
  avg_rows[[label]] <- data.frame(group = label, est = a$pct_change,
                                  lo80 = a$lo80, hi80 = a$hi80,
                                  lo95 = a$lo95, hi95 = a$hi95,
                                  stringsAsFactors = FALSE)

  pk <- simulate_peaks(lc, N_SIM, SEED,
                       search_range         = PEAK_SEARCH_LAGS,
                       prominence_threshold = PEAK_PROMINENCE_RATIO)
  pk_keep <- pk[!pk$low_prominence, , drop = FALSE]
  qs <- if (nrow(pk_keep) > 0) quantile(pk_keep$peak_lag, c(0.025, 0.5, 0.975), names = FALSE) else rep(NA, 3)
  i_pk <- which.max(lc$pct_change)
  peak_rows[[label]] <- data.frame(
    group = label,
    point_peak_lag = lc$lag[i_pk], peak_pct = lc$pct_change[i_pk],
    peak_lo95 = lc$pct_change_lower[i_pk], peak_hi95 = lc$pct_change_upper[i_pk],
    peak_draws_kept = nrow(pk_keep), median_peak_lag = qs[2],
    peak_lag_q025 = qs[1], peak_lag_q975 = qs[3],
    sig_lags = lag_ranges(lc$lag[lc$pct_change_lower > 0 | lc$pct_change_upper < 0]),
    stringsAsFactors = FALSE)

  d <- as.data.frame(lc)
  d$group <- label
  lag_curves[[label]] <- d
}
lag_df  <- do.call(rbind, lag_curves)
lag_df$group <- factor(lag_df$group, levels = label_levels)
avg_df  <- do.call(rbind, avg_rows)
avg_df$group <- factor(avg_df$group, levels = rev(label_levels))  # HIV-positive on top
peak_df <- do.call(rbind, peak_rows)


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
    axis.title        = element_text(size = 11, face = "plain"),
    axis.text         = element_text(size = 10, face = "plain"),
    legend.title      = element_blank(),
    legend.text       = element_text(size = 10)
  )


# ==============================================================================
# FIGURE 1: LAG-RESPONSE BY HIV STATUS ((A) HIV-positive above, (B) below)
# ==============================================================================

lag_panel <- function(label, show_x) {
  d <- lag_df[lag_df$group == label, ]
  ggplot(d, aes(x = lag, y = pct_change, color = group, fill = group)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
                alpha = 0.15, color = NA) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.2) +
    scale_color_manual(values = HIV_COLORS, breaks = label_levels, drop = FALSE) +
    scale_fill_manual(values = HIV_COLORS, breaks = label_levels, drop = FALSE) +
    scale_x_continuous(breaks = c(1, seq(6, MAX_LAG, by = 6)),
                       limits = c(MIN_LAG - 0.5, MAX_LAG + 0.5), expand = c(0, 0)) +
    labs(x = if (show_x) "Lag (months)" else NULL, y = NULL) +
    theme_fig +
    theme(axis.text.x = if (show_x) element_text(size = 10) else element_blank())
}
p_pos <- lag_panel(label_levels[1], show_x = FALSE)
p_neg <- lag_panel(label_levels[2], show_x = TRUE)

# Shared y-axis title as a separate text column (two stacked panels, one title).
y_lab <- sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER)
y_title <- wrap_elements(full = grid::textGrob(y_lab, rot = 90,
                                               gp = grid::gpar(fontsize = 11)))

# One shared legend for both groups. Each panel holds one group only, so
# patchwork's guide collection would give two half-legends; take the legend
# from a plot of both groups instead and drop the per-panel legends.
p_both <- ggplot(lag_df, aes(x = lag, y = pct_change, color = group, fill = group)) +
  geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper), alpha = 0.15, color = NA) +
  geom_line(linewidth = 0.9) + geom_point(size = 1.2) +
  scale_color_manual(values = HIV_COLORS, breaks = label_levels) +
  scale_fill_manual(values = HIV_COLORS, breaks = label_levels) +
  theme_fig + theme(legend.position = "bottom",
                    legend.box.background = element_blank(),
                    legend.background = element_blank())
g_both <- ggplotGrob(p_both)
legend_grob <- g_both$grobs[[grep("^guide-box", vapply(g_both$grobs, function(x) x$name, ""))[1]]]
if (inherits(legend_grob, "zeroGrob") || is.null(legend_grob)) {
  legend_grob <- g_both$grobs[[which(vapply(g_both$grobs, function(x) grepl("guide-box", x$name) && !inherits(x, "zeroGrob"), logical(1)))[1]]]
}

# Tag only the two data panels (A, B), plain.
panels  <- ((p_pos + labs(tag = "A")) / (p_neg + labs(tag = "B"))) &
  theme(legend.position = "none", plot.tag = element_text(face = "plain", size = 12))
fig_lag <- wrap_plots(
  (y_title | panels) + plot_layout(widths = c(0.07, 1)),
  wrap_elements(full = legend_grob),
  ncol = 1, heights = c(1, 0.08))

lag_base <- paste0(BASE_NAME, "_lag_response")
ggsave(file.path(OUTPUT_DIR, paste0(lag_base, ".pdf")), fig_lag,
       width = LAG_FIG_W, height = LAG_FIG_H, device = cairo_pdf, bg = "white")
ggsave(file.path(OUTPUT_DIR, paste0(lag_base, ".png")), fig_lag,
       width = LAG_FIG_W, height = LAG_FIG_H, dpi = FIGURE_DPI, bg = "white")
message("Saved: ", lag_base, ".{pdf,png}")


# ==============================================================================
# FIGURE 2: LAG-AVERAGED (AVERAGE MONTHLY) EFFECT BY HIV STATUS
# ==============================================================================

fmt_p <- function(p) if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)
x_rng <- range(c(0, avg_df$lo95, avg_df$hi95))

fig_avg <- ggplot(avg_df, aes(x = est, y = group, color = group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
  geom_errorbar(aes(xmin = lo95, xmax = hi95), width = 0.12, linewidth = 0.5,
                orientation = "y") +
  geom_linerange(aes(xmin = lo80, xmax = hi80), linewidth = 1.8) +
  geom_point(shape = 21, size = 3.4, fill = "white", stroke = 1.0) +
  annotate("text", x = x_rng[1], y = 2.45, hjust = 0, vjust = 0.5, size = 3.6,
           label = paste0("Heterogeneity ", fmt_p(P_HET))) +
  scale_color_manual(values = HIV_COLORS, guide = "none") +
  scale_y_discrete(expand = expansion(add = c(0.5, 0.75))) +
  labs(
    x = sprintf("Average monthly %% change in TB notification rate\nper %d additional high-exposure days",
                SCALE_PER),
    y = NULL
  ) +
  theme_fig +
  theme(axis.title = element_text(size = 12), axis.text = element_text(size = 11),
        plot.margin = margin(t = 6, r = 12, b = 6, l = 6))

avg_base <- paste0(BASE_NAME, "_average_effect")
ggsave(file.path(OUTPUT_DIR, paste0(avg_base, ".pdf")), fig_avg,
       width = AVG_FIG_W, height = AVG_FIG_H, device = cairo_pdf, bg = "white")
ggsave(file.path(OUTPUT_DIR, paste0(avg_base, ".png")), fig_avg,
       width = AVG_FIG_W, height = AVG_FIG_H, dpi = FIGURE_DPI, bg = "white")
message("Saved: ", avg_base, ".{pdf,png}")


# ==============================================================================
# EFFECTS CSV
# ==============================================================================

effects <- merge(
  data.frame(group = as.character(avg_df$group), avg_monthly_pct = avg_df$est,
             avg_lo80 = avg_df$lo80, avg_hi80 = avg_df$hi80,
             avg_lo95 = avg_df$lo95, avg_hi95 = avg_df$hi95,
             stringsAsFactors = FALSE),
  peak_df, by = "group")
effects <- effects[match(label_levels, effects$group), ]
effects$lag_window      <- sprintf("%d-%d", MIN_LAG, MAX_LAG)
effects$het_chi2        <- CHI2_HET
effects$het_df          <- DF_HET
effects$het_p           <- P_HET
effects$het_vcov        <- VCOV_HET
effects$run             <- basename(HIV_RUN_DIR)
num_cols <- names(effects)[vapply(effects, is.numeric, logical(1))]
effects[num_cols] <- lapply(effects[num_cols], function(x) signif(x, 5))
write.csv(effects, file.path(OUTPUT_DIR, paste0(BASE_NAME, "_effects.csv")), row.names = FALSE)
message("Saved effects table.")


# ==============================================================================
# RESULTS-FREE CAPTIONS
# ==============================================================================

FIT_PERIOD <- "Jan 1, 2005 – Dec 31, 2023"
cap_model <- paste0(
  "Estimates are from a single penalized-spline distributed-lag interaction model ",
  "(penalized P-spline lag basis, k = ", LAG_K, "; lags ", MIN_LAG, "-", MAX_LAG,
  " months) fitted to TB notifications stacked by HIV status, with one HIV-specific ",
  "PM2.5 lag block per group. Exposure is the monthly number of days with GFED4.1s ",
  "wildfire-related PM2.5 above ", THRESHOLD, " µg/m³. The model includes ",
  "municipality, state-by-year, state-by-month, state-by-pandemic-phase and HIV-group ",
  "fixed effects, temperature and precipitation lag terms, the proportion of ",
  "GeneXpert diagnoses and a log-population offset; confidence intervals use a joint ",
  "Conley spatial HAC variance (", CONLEY_CUTOFF, " km cutoff) across the two HIV blocks.")

cap_lag <- paste0(
  "Figure S. HIV-status-specific lag-response curves for wildfire-related PM2.5 ",
  "exposure and TB notification rates, from a penalized pooled interaction model, ",
  "Brazil, ", FIT_PERIOD, ". ", cap_model, " ",
  sprintf(paste0("Curves show the percentage change in TB notification rates per %d ",
                 "additional high-exposure days at each lag, for (A) HIV-positive and ",
                 "(B) HIV-negative or unknown-status notifications; y-axes are scaled ",
                 "separately. Points are lag-specific estimates and shaded bands the ",
                 "95%% confidence intervals; the dashed line denotes no change."), SCALE_PER))

cap_avg <- paste0(
  "Figure S. Lag-averaged effect of wildfire-related PM2.5 on TB notification rates ",
  "by HIV status, from the penalized pooled interaction model, Brazil, ", FIT_PERIOD,
  ". ", cap_model, " ",
  sprintf(paste0("Points are the geometric-mean monthly percentage change per %d ",
                 "additional high-exposure days across lags %d-%d months, with 80%% ",
                 "(thick) and 95%% (thin) confidence intervals. Upper row, HIV-positive; ",
                 "lower row, HIV-negative or unknown status. The p-value is from an ",
                 "omnibus Wald test (Conley variance) of equal cumulative effects in the ",
                 "two groups. The dashed line denotes no change."),
          SCALE_PER, MIN_LAG, MAX_LAG))

writeLines(cap_lag, file.path(OUTPUT_DIR, paste0(lag_base, "_caption.txt")))
writeLines(cap_avg, file.path(OUTPUT_DIR, paste0(avg_base, "_caption.txt")))


# ==============================================================================
# ACCOMPANYING TEXT (injected numbers; unbroken lines)
# ==============================================================================

pos <- effects[effects$group == label_levels[1], ]
neg <- effects[effects$group == label_levels[2], ]
pe  <- function(x) { r <- sprintf("%+.1f", x); sub("^-0\\.0$", "0.0", r) }
ci  <- function(est, lo, hi) sprintf("%s%% (95%% CI %.1f to %.1f)", pe(est), lo, hi)

acc <- c(
  paste0(
    "HIV status. In the pooled interaction model, the average monthly effect per ",
    SCALE_PER, " additional high-exposure days over lags ", MIN_LAG, "-", MAX_LAG,
    " was ", ci(neg$avg_monthly_pct, neg$avg_lo95, neg$avg_hi95),
    " for HIV-negative or unknown-status notifications and ",
    ci(pos$avg_monthly_pct, pos$avg_lo95, pos$avg_hi95),
    " for HIV-positive notifications. The effects differed between the groups ",
    sprintf("(omnibus Wald chi-squared = %.2f, %d df, p = %.3f, Conley variance).",
            CHI2_HET, DF_HET, P_HET)),
  "",
  paste0(
    "The HIV-negative or unknown-status curve peaked at lag ", neg$point_peak_lag,
    " months (", sprintf("%s%%, 95%% CI %.1f to %.1f", pe(neg$peak_pct), neg$peak_lo95, neg$peak_hi95),
    "; posterior median peak lag ", neg$median_peak_lag, " months, 95% interval ",
    neg$peak_lag_q025, "-", neg$peak_lag_q975, "), with 95% CIs excluding zero at lags ",
    neg$sig_lags, ". The HIV-positive curve was flat and imprecise, with its largest ",
    "value at the window boundary (lag ", pos$point_peak_lag, ") and no lag whose 95% CI ",
    "excluded zero", if (nzchar(pos$sig_lags)) paste0(" except lags ", pos$sig_lags) else "", ".")
)
writeLines(acc, file.path(OUTPUT_DIR, paste0(BASE_NAME, "_accompanying_text.txt")))
message("Saved accompanying text.")

cat("\n==============================================================\n")
cat("DONE:", BASE_NAME, "\n")
cat("Run used:", basename(HIV_RUN_DIR), "\n")
cat(sprintf("Heterogeneity p = %.4f (%s)\n", P_HET, VCOV_HET))
cat("Outputs :", OUTPUT_DIR, "\n")
cat("==============================================================\n")
