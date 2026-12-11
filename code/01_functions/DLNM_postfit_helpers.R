# ============================================================================ #
# DLNM post-fit helpers shared across DLNM driver and plot scripts.
#
# cp_lag_seq()           : lag values for the columns of cp$matRRfit, derived
#                          from the crosspred object's stored lag range.
# extract_lag_rr()       : tidy lag-response data frame at a given exposure.
# extract_er_slice()     : tidy exposure-response slice at a given lag.
# plot_stage_comparison(): overlay two lag-response curves for stage A vs B/D.
#
# `plot_lag_response_multi()` is intentionally kept inline in driver scripts
# because its plot title differs (DLNM vs Penalized DLNM, etc.).
# ============================================================================ #

cp_lag_seq <- function(cp) seq(cp$lag[1], cp$lag[2])

extract_lag_rr <- function(cp, exposure_val, cenvalue, increment_label) {
  pred_values <- as.numeric(names(cp$allRRfit))
  idx <- which.min(abs(pred_values - exposure_val))
  data.frame(
    lag              = cp_lag_seq(cp),
    rr               = unname(cp$matRRfit[idx, ]),
    rr_lower         = unname(cp$matRRlow[idx, ]),
    rr_upper         = unname(cp$matRRhigh[idx, ]),
    pct_change       = (unname(cp$matRRfit[idx, ]) - 1) * 100,
    pct_change_lower = (unname(cp$matRRlow[idx, ]) - 1) * 100,
    pct_change_upper = (unname(cp$matRRhigh[idx, ]) - 1) * 100,
    increment        = increment_label
  )
}

extract_er_slice <- function(cp, lag_val) {
  pred_values <- as.numeric(names(cp$allRRfit))
  lag_col <- match(lag_val, cp_lag_seq(cp))
  if (is.na(lag_col)) {
    stop(sprintf("Lag %d is outside cp$lag range [%d, %d].",
                 lag_val, cp$lag[1], cp$lag[2]))
  }
  data.frame(
    pm25     = pred_values,
    rr       = unname(cp$matRRfit[, lag_col]),
    rr_lower = unname(cp$matRRlow[, lag_col]),
    rr_upper = unname(cp$matRRhigh[, lag_col])
  )
}

plot_stage_comparison <- function(curve1, curve2, label1, label2,
                                  title_text, subtitle_text) {
  overlay <- dplyr::bind_rows(
    curve1 %>% dplyr::mutate(stage = label1),
    curve2 %>% dplyr::mutate(stage = label2)
  )

  ggplot(overlay, aes(x = lag, color = stage, fill = stage)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
                alpha = 0.12, color = NA) +
    geom_line(aes(y = pct_change), linewidth = 1) +
    geom_point(aes(y = pct_change), size = 2) +
    scale_color_manual(values = setNames(c(COLOR_PRIMARY, "#2BAA92"), c(label1, label2))) +
    scale_fill_manual(values  = setNames(c(COLOR_PRIMARY, "#2BAA92"), c(label1, label2))) +
    scale_x_continuous(breaks = MIN_LAG:MAX_LAG) +
    labs(
      x = "Lag (months)",
      y = sprintf("%% change in TB notification rate\nper %d additional high-exposure days", SCALE_PER),
      title = title_text, subtitle = subtitle_text,
      color = NULL, fill = NULL
    ) +
    theme_project(base_size = 12) +
    theme(
      plot.title        = element_text(face = "bold"),
      legend.position   = c(0.75, 0.88),
      legend.background = element_rect(fill = "white", color = "gray80")
    )
}
