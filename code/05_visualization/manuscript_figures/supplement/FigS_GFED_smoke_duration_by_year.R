# =============================================================================
# Supplementary Figure: Distribution of wildfire smoke-event duration by year
# Data source: GFED4.1s wildfire-related PM2.5 (primary exposure)
#   - Hu et al. 2025, ESSD: https://doi.org/10.5194/essd-17-3741-2025
#   - Zenodo: https://doi.org/10.5281/zenodo.15493914
#
# Counterpart of code/05_visualization/exploratory/brazil_fire_duration.R,
# which plots Global Fire Atlas fire durations. GFED4.1s is a gridded PM2.5
# surface without discrete fires, so duration is defined per municipality as
# a smoke event: a run of consecutive days with daily wildfire-related PM2.5
# above the threshold (identify_smoke_events() in
# code/01_functions/identify_smoke_events.R).
# =============================================================================

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

# No in-plot titles (described in the caption). The supplement figure is
# the _cumulative plot.

# --- 0. Libraries ------------------------------------------------------------
library(arrow)
library(data.table)
library(dplyr)
library(ggplot2)
library(lubridate)

# --- 1. Parameters -----------------------------------------------------------
# THRESHOLD defaults to the project's primary exposure cutoff (25 ug/m3).
# MIN_DURATION / GAP_TOL match identify_smoke_events() conventions used in
# code/04_analysis/03_PM25_wildfire_duration.R.
THRESHOLD    <- 25   # ug/m3; primary exposure cutoff (settled decision)
MIN_DURATION <- 1    # days; single high-exposure days count as episodes
                     # (as in main Fig. 2B; was 2, which with the pre-fix
                     # dilation bug in identify_smoke_events() kept them anyway)
GAP_TOL      <- 1    # days below threshold bridged within an event

output_dir <- file.path(FIGURES, "manuscript", "Supplementary", "smoke_duration")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

file_suffix <- paste0("thr", THRESHOLD, "_mindur", MIN_DURATION,
                      "_gaptol", GAP_TOL)
base_name   <- paste0("FigS_GFED_smoke_duration_by_year_", file_suffix)

# --- 2. Load GFED4.1s daily municipality PM2.5 -------------------------------
# Only the three columns needed are read (the daily file has ~49M rows).
gfed_path <- file.path(DATA_PROCESSED, "GFED_pm25",
                       "pm25_gfed_municip_daily.parquet")

message("Reading GFED daily PM2.5 (selected columns)...")
gfed_daily <- arrow::open_dataset(gfed_path) |>
  dplyr::select(date, code_municip7, mean_pm25) |>
  dplyr::collect() |>
  data.table::as.data.table()

# --- 3. Derive smoke-event durations -----------------------------------------
message("Identifying smoke events (threshold = ", THRESHOLD, " ug/m3)...")
smoke_events <- identify_smoke_events(
  gfed_daily,
  pm_col        = "mean_pm25",
  date_col      = "date",
  municip_col   = "code_municip7",
  threshold     = THRESHOLD,
  min_duration  = MIN_DURATION,
  gap_tolerance = GAP_TOL
)

smoke_events[, start_year := lubridate::year(start_date)]

# Full fire seasons only (as in brazil_fire_duration.R)
years <- 2003:2023
smoke_events <- smoke_events[start_year %in% years]

# --- 4. Summary statistics ---------------------------------------------------
summary_stats <- smoke_events[, .(
  n_events        = .N,
  mean_duration   = mean(duration_days),
  median_duration = median(duration_days),
  max_duration    = max(duration_days),
  p5_duration     = quantile(duration_days, 0.05),
  p10_duration    = quantile(duration_days, 0.10),
  p25_duration    = quantile(duration_days, 0.25),
  p75_duration    = quantile(duration_days, 0.75),
  p90_duration    = quantile(duration_days, 0.90),
  p95_duration    = quantile(duration_days, 0.95),
  p99_duration    = quantile(duration_days, 0.99)
)]
print(summary_stats)

table_dir <- file.path(TABLES, "manuscript", "Supplementary", "smoke_duration")
dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(
  as.data.frame(t(summary_stats)),
  file = file.path(table_dir, paste0(base_name, "_summary.csv")),
  row.names = TRUE
)

# Same statistics broken out per year (one row per year) ----------------------
summary_stats_by_year <- smoke_events[, .(
  n_events        = .N,
  mean_duration   = mean(duration_days),
  median_duration = as.numeric(median(duration_days)),
  max_duration    = max(duration_days),
  p5_duration     = quantile(duration_days, 0.05),
  p10_duration    = quantile(duration_days, 0.10),
  p25_duration    = quantile(duration_days, 0.25),
  p75_duration    = quantile(duration_days, 0.75),
  p90_duration    = quantile(duration_days, 0.90),
  p95_duration    = quantile(duration_days, 0.95),
  p99_duration    = quantile(duration_days, 0.99)
), by = .(year = start_year)][order(year)]
print(summary_stats_by_year)
write.csv(
  summary_stats_by_year,
  file = file.path(table_dir, paste0(base_name, "_summary_by_year.csv")),
  row.names = FALSE
)

# Summary of the per-year statistics, evaluated across years ------------------
# For each per-year metric (mean, median, p95, ...), its distribution over
# the 21 years: typical level, SD and CV, and range with the extreme years.
metric_cols <- setdiff(names(summary_stats_by_year), "year")
summary_across_years <- rbindlist(lapply(metric_cols, function(m) {
  v  <- summary_stats_by_year[[m]]
  yr <- summary_stats_by_year$year
  data.table(
    metric          = m,
    across_mean     = mean(v),
    across_sd       = sd(v),
    across_cv       = sd(v) / mean(v),   # interannual variability, unit-free
    across_min      = min(v),
    year_min        = yr[which.min(v)],
    across_median   = as.numeric(median(v)),
    across_max      = max(v),
    year_max        = yr[which.max(v)]
  )
}))
print(summary_across_years)
write.csv(
  summary_across_years,
  file = file.path(table_dir, paste0(base_name, "_summary_across_years.csv")),
  row.names = FALSE
)

# --- 5. Plot: violin + boxplot of smoke-event duration per year --------------
p <- ggplot(smoke_events, aes(x = factor(start_year), y = duration_days)) +
  geom_violin(
    fill = "#E8573880", colour = "#E85738",
    scale = "width", width = 0.8, trim = TRUE
  ) +
  geom_boxplot(
    width = 0.15, fill = "white", colour = "grey30",
    outlier.size = 0.3, outlier.alpha = 0.2
  ) +
  scale_y_continuous(
    # trans = "log10",  # uncomment for log scale (durations are right-skewed)
    breaks = c(2, 5, 10, 20, 50, 100),
    labels = c("2", "5", "10", "20", "50", "100")
  ) +
  labs(
    x = "Year",
    y = "Smoke-event duration (days above threshold)"
  ) +
  theme_project(base_size = 12) +
  theme(
    axis.text.x   = element_text(angle = 45, hjust = 1),
    panel.grid.minor = element_blank()
  )
print(p)

# --- 6. Save -----------------------------------------------------------------
ggsave(file.path(output_dir, paste0(base_name, ".pdf")), p,
       width = 12, height = 6, device = cairo_pdf)
ggsave(file.path(output_dir, paste0(base_name, ".png")), p,
       width = 12, height = 6, dpi = 300, bg = "white")

# --- 6b. Overall (pooled) duration distribution ------------------------------
# Pooled over years and municipalities, with p10 / p25 / median / p75 marked
qs <- quantile(smoke_events$duration_days,
               probs = c(0.10, 0.25, 0.50, 0.75))
q_lab <- c("p10", "p25", "median", "p75")

p_overall <- ggplot(smoke_events, aes(x = duration_days)) +
  geom_histogram(binwidth = 1, fill = "#E8573880", colour = "#E85738",
                 linewidth = 0.2) +
  geom_vline(xintercept = qs, linetype = "dashed",
             colour = "grey30", linewidth = 0.4) +
  annotate("text", x = qs, y = Inf,
           label = paste0(q_lab, " = ", round(qs, 1)),
           angle = 90, hjust = 1.1, vjust = -0.3,
           size = 3, colour = "grey30") +
  scale_x_continuous(
    # trans = "log10",  # uncomment for log scale (durations are right-skewed)
    breaks = c(2, 5, 10, 20, 50, 100)
  ) +
  labs(
    x = "Smoke-event duration (days above threshold)",
    y = "Number of smoke events"
  ) +
  theme_project(base_size = 12) +
  theme(
    panel.grid.minor = element_blank()
  )
print(p_overall)

ggsave(file.path(output_dir, paste0(base_name, "_overall.pdf")), p_overall,
       width = 10, height = 6, device = cairo_pdf)
ggsave(file.path(output_dir, paste0(base_name, "_overall.png")), p_overall,
       width = 10, height = 6, dpi = 300, bg = "white")

# --- 6c. Survival-type curve of smoke-event duration -------------------------
# S(d) = P(duration > d) = 1 - ECDF(d). Durations are fully observed (no
# censoring). Thick grey line = pooled curve. Thin lines = one curve per
# year, to show changes in the tail over time.
ref_days <- c(3, 7, 14)
ref_lab  <- c("3d", "1wk", "2wk")

p_surv <- ggplot(smoke_events, aes(x = duration_days)) +
  stat_ecdf(aes(y = after_stat(1 - y),
                colour = start_year, group = start_year),
            geom = "step", linewidth = 0.3, alpha = 0.5, pad = FALSE) +
  stat_ecdf(aes(y = after_stat(1 - y)),
            geom = "step", linewidth = 1.1, colour = "grey15", pad = FALSE) +
  geom_vline(xintercept = ref_days, linetype = "dashed",
             colour = "grey60", linewidth = 0.3) +
  annotate("text", x = ref_days, y = 0.97, label = ref_lab,
           hjust = -0.2, size = 3, colour = "grey40") +
  scale_colour_viridis_c(option = "C", name = "Year") +
  scale_x_continuous(
    # trans = "log10",  # uncomment for log scale (durations are right-skewed)
    breaks = c(2, 5, 10, 20, 50, 100)
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = "Smoke-event duration, d (days above threshold)",
    y = "P(duration > d)"
  ) +
  theme_project(base_size = 12) +
  theme(
    panel.grid.minor = element_blank()
  )
print(p_surv)

ggsave(file.path(output_dir, paste0(base_name, "_survival.pdf")), p_surv,
       width = 10, height = 6, device = cairo_pdf)
ggsave(file.path(output_dir, paste0(base_name, "_survival.png")), p_surv,
       width = 10, height = 6, dpi = 300, bg = "white")

# --- 6d. Cumulative distribution (the complement of the survival curve) -------
# F(d) = P(duration <= d) = ECDF(d), i.e. 1 minus the survival curve above.
p_cdf <- ggplot(smoke_events, aes(x = duration_days)) +
  stat_ecdf(aes(colour = start_year, group = start_year),
            geom = "step", linewidth = 0.3, alpha = 0.5, pad = FALSE) +
  stat_ecdf(geom = "step", linewidth = 1.1, colour = "grey15", pad = FALSE) +
  geom_vline(xintercept = ref_days, linetype = "dashed",
             colour = "grey60", linewidth = 0.3) +
  annotate("text", x = ref_days, y = 0.03, label = ref_lab,
           hjust = -0.2, size = 3, colour = "grey40") +
  scale_colour_viridis_c(option = "C", name = "Year") +
  scale_x_continuous(
    # trans = "log10",  # uncomment for log scale (durations are right-skewed)
    breaks = c(1, 7, 14, 21, 28, 50, 100)
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = expression("High-exposure episode duration, " * italic(d) * " (days)"),
    y = expression("Proportion of episodes lasting" <= italic(d) ~ "days")
  ) +
  theme_project(base_size = 12) +
  theme(
    panel.grid.minor = element_blank()
  )
print(p_cdf)

# Supplement figure (empirical CDF), 10 x 6 in
ggsave(file.path(output_dir, paste0(base_name, "_cumulative.pdf")), p_cdf,
       width = 10, height = 6, device = cairo_pdf)
ggsave(file.path(output_dir, paste0(base_name, "_cumulative.png")), p_cdf,
       width = 10, height = 6, dpi = 300, bg = "white")

# --- 7. Caption --------------------------------------------------------------
caption_txt <- paste0(
  "Supplementary Fig. _. Empirical cumulative distribution of the duration of ",
  "high-exposure episodes across Brazil, Jan 1, 2003 - Dec 31, 2023. A ",
  "high-exposure episode is a run of consecutive high-exposure days (days ",
  "with wildfire-related PM2.5 above ", THRESHOLD, " \u00b5g/m\u00b3) in a ",
  "municipality, where runs separated by ", GAP_TOL, " day below the ",
  "threshold were merged. Duration d is the number of high-exposure days in ",
  "the episode. Based on ", format(summary_stats$n_events, big.mark = ","),
  " episodes."
)
writeLines(caption_txt,
           file.path(output_dir, paste0(base_name, "_caption.txt")))

message("Done. Figure, caption, and summary table written to:\n  ",
        output_dir)
