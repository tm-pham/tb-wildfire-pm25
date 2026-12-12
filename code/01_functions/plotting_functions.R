# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Date: Nov 2025
# FUNCTION
# Title: Plotting Functions
# ============================================================================ #

# ------------------------------------------------------------------------------
#' Plot coefficients across lag structures
# ------------------------------------------------------------------------------
#'
#' @param comparison_df Output from compare_models()
#' @param exposure_var,exposure_threshold,exposure_unit Used in the subtitle
#' @param highlight_primary Highlight the primary lag (PRIMARY_LAG_MONTHS)
#' @param show_contrast Add the days contrast to the x-axis labels
plot_lag_sensitivity <- function(comparison_df,
                                 exposure_var = "PM2.5", 
                                 exposure_threshold = PRIMARY_PM25_THRESHOLD,
                                 exposure_unit = "μg/m³",
                                 highlight_primary = TRUE, 
                                 show_contrast = TRUE) {
  
  # x-axis labels with the days contrast
  if (show_contrast && "days_contrast" %in% names(comparison_df)) {
    x_labels <- comparison_df %>%
      arrange(lag_months) %>%
      mutate(label = paste0(lag_months, "\n(", round(days_contrast, 0), " d)")) %>%
      pull(label)
    x_breaks <- sort(comparison_df$lag_months)
  }
  subtitle_text <- paste0("Effect scaled to ", comparison_df$days_contrast, " day(s) with average ", exposure_var, " levels > ", exposure_threshold, " ", exposure_unit)
  
  # Quantile-based contrast
  if ("quantile" %in% names(comparison_df)) {
    contrast_range <- range(comparison_df$days_contrast)
    subtitle_text <- paste0(
      "Effect scaled to ", unique(comparison_df$quantile) * 100, 
      "th percentile of exposure (", 
      round(contrast_range[1], 0), "-", round(contrast_range[2], 0), " days with average PM2.5 levels > 35 μg/m³)"
    )
    
    subtitle_text <- paste0(
      "Effect scaled to ", unique(comparison_df$quantile) * 100, 
      "th percentile of exposure (", 
      round(contrast_range[1], 0), "-", round(contrast_range[2], 0), " days with average ", 
      exposure_var, " levels > ", exposure_threshold, " ", exposure_unit, ")"
    )
  } 
  
  p <- ggplot(comparison_df, aes(x = lag_months, y = pct_change)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_errorbar(
      aes(ymin = pct_change_lower, ymax = pct_change_upper),
      width = 0.3,
      linewidth = 1.1,
      color = COLOR_SECONDARY
    ) +
    geom_point(size = 4, color = COLOR_SECONDARY) + 
    theme_template()
  
  if (highlight_primary) {
    primary_data <- comparison_df %>% 
      filter(lag_months == PRIMARY_LAG_MONTHS)
    
    p <- p +
      geom_errorbar(
        data = primary_data,
        aes(x = lag_months, y = pct_change,
            ymin = pct_change_lower, ymax = pct_change_upper),
        width = 0.4,
        linewidth = 1.3,
        color = COLOR_PRIMARY
      ) +
      geom_point(
        data = primary_data,
        aes(x = lag_months, y = pct_change),
        size = 6,
        color = COLOR_PRIMARY
      ) +
      annotate(
        "text",
        x = PRIMARY_LAG_MONTHS,
        y = max(comparison_df$pct_change_upper) * 1.1,
        label = "Primary analysis",
        color = COLOR_PRIMARY,
        size = 5,
        fontface = "bold"
      )
  }
  
  if (show_contrast && "days_contrast" %in% names(comparison_df)) {
    p <- p + scale_x_continuous(breaks = x_breaks, labels = x_labels)
  } else {
    p <- p + scale_x_continuous(breaks = comparison_df$lag_months)
  }
  
  p <- p +
    labs(
      x = "Lag structure in months\n(increase in exceedance days)",
      y = "% change in TB incidence",
      title = "Sensitivity to lag structure specification",
      subtitle = subtitle_text
    )
  
  return(p)
}

# ------------------------------------------------------------------------------
#' Plot dose-response curve from spline model
# ------------------------------------------------------------------------------
#'
#' @param model Spline model object
#' @param pm25_range Range of PM2.5 values to plot
# plot_dose_response <- function(model, pm25_range = c(0, 100)) {
#   
#   # Create prediction data
#   pred_data <- tibble(
#     pm25 = seq(pm25_range[1], pm25_range[2], length.out = 100),
#     # Set other variables to means
#     temp_lag1 = mean(model$data$temp_lag1, na.rm = TRUE),
#     temp_lag2 = mean(model$data$temp_lag2, na.rm = TRUE),
#     temp_lag3 = mean(model$data$temp_lag3, na.rm = TRUE),
#     population = mean(model$data$population, na.rm = TRUE)
#   )
#   
#   # Get predictions
#   preds <- predict(model, newdata = pred_data, se.fit = TRUE)
#   
#   pred_data <- pred_data %>%
#     mutate(
#       log_incidence = preds$fit,
#       se = preds$se.fit,
#       incidence = exp(log_incidence),
#       ci_lower = exp(log_incidence - 1.96 * se),
#       ci_upper = exp(log_incidence + 1.96 * se)
#     )
#   
#   # Plot
#   ggplot(pred_data, aes(x = pm25, y = incidence)) +
#     geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper),
#                 fill = COLOR_PRIMARY, alpha = 0.3) +
#     geom_line(color = COLOR_PRIMARY, size = 1) +
#     labs(
#       x = expression("PM2.5 (μg/m³)"),
#       y = "Relative TB incidence",
#       title = "Dose-response relationship: PM2.5 and TB incidence",
#       subtitle = "Shaded area shows 95% confidence interval"
#     ) +
#     theme(panel.grid.minor = element_blank())
# }

# ------------------------------------------------------------------------------
#' Save plot with consistent settings
# ------------------------------------------------------------------------------
#' @param plot ggplot object
#' @param filename Filename (without path)
#' @param subfolder Subfolder in figures directory
#' @param width Width in inches
#' @param height Height in inches
save_plot <- function(plot, 
                      filename,
                      subfolder = "main_results",
                      width = FIGURE_WIDTH,
                      height = FIGURE_HEIGHT) {
  
  path <- file.path(FIGURES, subfolder, filename)
  
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  
  ggsave(
    path,
    plot = plot,
    width = width,
    height = height,
    dpi = FIGURE_DPI, 
    device = cairo_pdf
  )
  
  cat("Figure saved:", path, "\n")
}