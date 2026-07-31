# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Panel Regression Model Diagnostics Functions
# ------------------------------------------------------------------------------
# Description:
# Reusable functions for diagnosing Poisson bam() panel models:
#   1. check_overdispersion()          — Pearson chi-sq / df ratio
#   2. plot_residuals_vs_fitted()      — deviance residuals vs fitted
#   3. plot_residuals_over_time()      — time-aggregated residual trends
#   4. test_spatial_autocorrelation()  — Moran's I on cross-sectional means
#   5. test_temporal_autocorrelation() — ACF/PACF for sampled municipalities
#   6. find_influential_units()        — flag extreme-residual municipalities
#   7. run_all_diagnostics()           — wrapper that runs everything
#
# Dependencies: dplyr, ggplot2, sf, spdep (loaded by caller / init.R)
# ==============================================================================


# ==============================================================================
# HELPER: Extract model-level residual data frame
# ==============================================================================

#' Build a tidy data frame of residuals from a bam/gam model
#'
#' Extracts deviance and Pearson residuals plus model-frame variables
#' (code_municip, state_year) so all diagnostics share a single source.
#'
#' @param model A fitted bam/gam model.
#' @return A data frame with columns: code_municip, state_year, fitted,
#'   resid_deviance, resid_pearson, year.
extract_resid_df <- function(model) {
    mf <- model$model
    stopifnot("code_municip" %in% names(mf))

    df <- data.frame(
        code_municip   = mf$code_municip,
        fitted         = fitted(model),
        resid_deviance = residuals(model, type = "deviance"),
        resid_pearson  = residuals(model, type = "pearson")
    )

    # Extract year from state_year (interaction format: "SP.2015")
    if ("state_year" %in% names(mf)) {
        sy <- as.character(mf$state_year)
        df$year <- as.integer(sub(".*[._](\\d{4})$", "\\1", sy))
        df$state_year <- sy
    }

    # Extract month from state_month (interaction format: "SP.3")
    if ("state_month" %in% names(mf)) {
        sm <- as.character(mf$state_month)
        df$month <- as.integer(sub(".*[._](\\d{1,2})$", "\\1", sm))
    }

    # Construct approximate date for time-series plots
    if ("year" %in% names(df) && "month" %in% names(df)) {
        df$date_approx <- as.Date(paste(df$year, df$month, "01", sep = "-"))
    }

    df
}


# ==============================================================================
# 1. OVERDISPERSION CHECK
# ==============================================================================

#' Check Overdispersion in a Poisson Model
#'
#' Computes the ratio of the sum of squared Pearson residuals to the
#' residual degrees of freedom. A ratio near 1 supports Poisson;
#' substantially above 1 suggests quasi-Poisson or negative binomial.
#'
#' @param model A fitted bam/gam model.
#' @return A list with: ratio, pearson_chisq, df_residual, interpretation.
check_overdispersion <- function(model) {
    resid_p <- residuals(model, type = "pearson")
    pearson_chisq <- sum(resid_p^2)
    df_resid <- model$df.residual

    ratio <- pearson_chisq / df_resid

    interpretation <- if (ratio < 1.1) {
        "No evidence of overdispersion — Poisson is appropriate"
    } else if (ratio < 2) {
        "Mild overdispersion — Poisson likely adequate with robust SEs"
    } else if (ratio < 5) {
        "Moderate overdispersion — consider quasi-Poisson or negative binomial"
    } else {
        "Severe overdispersion — negative binomial strongly recommended"
    }

    result <- list(
        ratio = ratio,
        pearson_chisq = pearson_chisq,
        df_residual = df_resid,
        interpretation = interpretation
    )

    cat("=================================================================\n")
    cat("  OVERDISPERSION CHECK\n")
    cat("=================================================================\n")
    cat(sprintf("  Pearson chi-sq:  %.2f\n", pearson_chisq))
    cat(sprintf("  Residual df:     %.1f\n", df_resid))
    cat(sprintf("  Dispersion ratio: %.4f\n", ratio))
    cat(sprintf("  >> %s\n", interpretation))
    cat("=================================================================\n\n")

    invisible(result)
}


# ==============================================================================
# 2. RESIDUALS VS FITTED
# ==============================================================================

#' Plot Deviance Residuals vs Fitted Values
#'
#' Scatter plot with LOESS smoother to reveal systematic patterns
#' (curvature, fan shapes, outlier clusters).
#'
#' @param resid_df Data frame from extract_resid_df().
#' @param sample_frac Fraction of points to plot (for speed). Default 0.1.
#' @param log_x Logical; if TRUE (default), use log10 scale for the x-axis.
#' @return A ggplot object.
plot_residuals_vs_fitted <- function(resid_df, sample_frac = 0.1, log_x = TRUE) {
    plot_df <- resid_df %>%
        sample_frac(min(sample_frac, 1))

    p <- ggplot(plot_df, aes(x = fitted, y = resid_deviance)) +
        geom_point(alpha = 0.05, size = 0.5, color = "steelblue") +
        geom_hline(yintercept = 0, color = "gray50", linetype = "dashed") +
        geom_smooth(
            method = "loess", se = TRUE, color = "firebrick",
            linewidth = 0.8, span = 0.5
        ) +
        labs(
            x = "Fitted values",
            y = "Deviance residuals",
            title = "Deviance Residuals vs Fitted Values",
            subtitle = paste0(
                "LOESS smoother shown in red | ",
                format(nrow(plot_df), big.mark = ","), " points (",
                round(sample_frac * 100), "% sample)"
            )
        )

    if (log_x) {
        p <- p + scale_x_log10()
    }

    p +
        theme_project(base_size = 13) +
        theme(
            plot.title = element_text(face = "bold", size = 14),
            plot.subtitle = element_text(color = "gray40", size = 10)
        )
}


# ==============================================================================
# 3. RESIDUALS OVER TIME
# ==============================================================================

#' Plot Aggregated Residuals Over Time
#'
#' Averages deviance residuals by month across all municipalities.
#' Systematic trends indicate temporal patterns not captured by fixed
#' effects and lag structure.
#'
#' @param resid_df Data frame from extract_resid_df() (must have date_approx).
#' @return A ggplot object.
plot_residuals_over_time <- function(resid_df) {
    if (!"date_approx" %in% names(resid_df)) {
        stop("resid_df must contain 'date_approx'. Was state_year + state_month available?")
    }

    time_df <- resid_df %>%
        group_by(date_approx) %>%
        summarise(
            mean_resid = mean(resid_deviance, na.rm = TRUE),
            sd_resid   = sd(resid_deviance, na.rm = TRUE),
            n          = n(),
            se_resid   = sd_resid / sqrt(n),
            .groups    = "drop"
        )

    ggplot(time_df, aes(x = date_approx, y = mean_resid)) +
        geom_ribbon(
            aes(
                ymin = mean_resid - 1.96 * se_resid,
                ymax = mean_resid + 1.96 * se_resid
            ),
            fill = "steelblue", alpha = 0.2
        ) +
        geom_line(color = "steelblue", linewidth = 0.6) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
        labs(
            x = "Date",
            y = "Mean deviance residual",
            title = "Mean Residuals Over Time (All Municipalities)",
            subtitle = "Shaded band: ±1.96 SE | Systematic trends indicate temporal misspecification"
        ) +
        theme_project(base_size = 13) +
        theme(
            plot.title = element_text(face = "bold", size = 14),
            plot.subtitle = element_text(color = "gray40", size = 10)
        )
}


# ==============================================================================
# 4. SPATIAL AUTOCORRELATION (MORAN'S I)
# ==============================================================================

#' Test Residual Spatial Autocorrelation via Moran's I
#'
#' Computes Moran's I on cross-sectionally averaged deviance residuals
#' using k-nearest-neighbor or distance-based spatial weight matrices.
#'
#' @param resid_df Data frame from extract_resid_df().
#' @param coord_lookup Data frame with code_municip, lat, lon.
#' @param dist_km Distance threshold for spatial weights (km). Default 300.
#' @param nsim Number of permutations. Default 999.
#' @return A list with moran statistic, p-value, and interpretation.
test_spatial_autocorrelation <- function(resid_df, coord_lookup,
                                         dist_km = 300, nsim = 999) {
    cat("--- Spatial Autocorrelation (Moran's I) ---\n")

    # Cross-sectional mean residuals by municipality
    municip_resid <- resid_df %>%
        mutate(code_municip = as.character(code_municip)) %>%
        group_by(code_municip) %>%
        summarise(
            mean_resid = mean(resid_deviance, na.rm = TRUE),
            n_obs = n(),
            .groups = "drop"
        )

    coord_lookup <- coord_lookup %>%
        mutate(code_municip = as.character(code_municip)) %>%
        select(code_municip, lat, lon) %>%
        distinct()

    municip_resid <- municip_resid %>%
        left_join(coord_lookup, by = "code_municip") %>%
        filter(!is.na(lat))

    resid_sf <- st_as_sf(municip_resid, coords = c("lon", "lat"), crs = 4326)
    resid_proj <- st_transform(resid_sf, crs = 5880)
    coords <- st_coordinates(resid_proj)

    # Distance-based neighbors
    nb <- dnearneigh(coords, d1 = 0, d2 = dist_km * 1000)
    lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

    mc <- moran.mc(
        resid_sf$mean_resid,
        listw = lw,
        nsim = nsim,
        zero.policy = TRUE,
        alternative = "two.sided"
    )

    pct_connected <- 100 * sum(card(nb) > 0) / nrow(resid_sf)

    interpretation <- if (mc$p.value < 0.01) {
        "Strong spatial autocorrelation detected — consider spatial spillover terms"
    } else if (mc$p.value < 0.05) {
        "Moderate spatial autocorrelation — may warrant spatial modeling"
    } else {
        "No significant spatial autocorrelation at this distance"
    }

    cat(sprintf("  Distance threshold: %d km\n", dist_km))
    cat(sprintf("  Municipalities: %d (%.0f%% connected)\n", nrow(resid_sf), pct_connected))
    cat(sprintf("  Moran's I: %+.6f\n", mc$statistic))
    cat(sprintf("  p-value: %.4f (%d permutations)\n", mc$p.value, nsim))
    cat(sprintf("  >> %s\n\n", interpretation))

    invisible(list(
        morans_i = mc$statistic,
        p_value = mc$p.value,
        pct_connected = pct_connected,
        interpretation = interpretation
    ))
}


# ==============================================================================
# 5. TEMPORAL AUTOCORRELATION (ACF/PACF)
# ==============================================================================

#' Test Residual Temporal Autocorrelation
#'
#' Computes and plots ACF/PACF for a random sample of municipalities.
#' Persistent autocorrelation may indicate missing dynamics or
#' misspecified lag structure.
#'
#' @param resid_df Data frame from extract_resid_df() (must have date_approx).
#' @param n_sample Number of municipalities to sample. Default 9.
#' @param max_lag Maximum ACF lag. Default 24.
#' @param seed Random seed for reproducibility.
#' @return A ggplot object showing ACF for sampled municipalities.
test_temporal_autocorrelation <- function(resid_df, n_sample = 9,
                                          max_lag = 24, seed = 42) {
    if (!"date_approx" %in% names(resid_df)) {
        stop("resid_df must contain 'date_approx'.")
    }

    set.seed(seed)

    # Sample municipalities with enough observations
    municip_counts <- resid_df %>%
        group_by(code_municip) %>%
        summarise(n = n(), .groups = "drop") %>%
        filter(n >= max_lag * 2) # Need enough data for meaningful ACF

    sampled <- sample(municip_counts$code_municip, min(n_sample, nrow(municip_counts)))
    cat(sprintf("--- Temporal Autocorrelation (ACF) for %d municipalities ---\n", length(sampled)))

    # Compute ACF for each sampled municipality
    acf_list <- list()
    for (m in sampled) {
        series <- resid_df %>%
            filter(code_municip == m) %>%
            arrange(date_approx) %>%
            pull(resid_deviance)

        acf_obj <- acf(series, lag.max = max_lag, plot = FALSE)
        acf_list[[as.character(m)]] <- data.frame(
            code_municip = as.character(m),
            lag = acf_obj$lag[-1], # drop lag-0
            acf = acf_obj$acf[-1],
            ci = qnorm(0.975) / sqrt(length(series))
        )
    }

    acf_df <- bind_rows(acf_list)

    # Create short labels for facets
    acf_df$label <- substr(as.character(acf_df$code_municip), 1, 7)

    p <- ggplot(acf_df, aes(x = lag, y = acf)) +
        geom_hline(yintercept = 0, color = "gray50") +
        geom_ribbon(aes(ymin = -ci, ymax = ci), fill = "steelblue", alpha = 0.15) +
        geom_segment(aes(xend = lag, yend = 0), color = "steelblue", linewidth = 0.5) +
        geom_point(size = 1, color = "steelblue") +
        facet_wrap(~label, ncol = 3) +
        labs(
            x = "Lag (months)",
            y = "Autocorrelation",
            title = "ACF of Within-Municipality Deviance Residuals",
            subtitle = paste0(
                "Random sample of ", length(sampled), " municipalities | ",
                "Shaded band: 95% CI under white noise"
            )
        ) +
        theme_project(base_size = 11) +
        theme(
            plot.title = element_text(face = "bold", size = 14),
            plot.subtitle = element_text(color = "gray40", size = 10),
            strip.text = element_text(face = "bold", size = 8)
        )

    # Print summary of significant autocorrelation
    sig_summary <- acf_df %>%
        group_by(code_municip) %>%
        summarise(
            n_sig = sum(abs(acf) > ci),
            max_sig_lag = ifelse(any(abs(acf) > ci),
                max(lag[abs(acf) > ci]), NA
            ),
            .groups = "drop"
        )

    cat("  Municipalities with significant autocorrelation:\n")
    for (i in seq_len(nrow(sig_summary))) {
        row <- sig_summary[i, ]
        cat(sprintf(
            "    %s: %d significant lags (up to lag %s)\n",
            substr(row$code_municip, 1, 7),
            row$n_sig,
            ifelse(is.na(row$max_sig_lag), "none", as.character(row$max_sig_lag))
        ))
    }
    cat("\n")

    p
}


# ==============================================================================
# 6. INFLUENTIAL UNITS
# ==============================================================================

#' Identify Influential Municipalities
#'
#' Flags municipalities with extreme mean residuals or extreme total
#' residual contributions (sum of squared Pearson residuals).
#'
#' @param resid_df Data frame from extract_resid_df().
#' @param top_n Number of top and bottom municipalities to flag. Default 20.
#' @return A list with: extreme_df (flagged municipalities), plot.
find_influential_units <- function(resid_df, top_n = 20) {
    cat("--- Influential Units Analysis ---\n")

    municip_stats <- resid_df %>%
        mutate(code_municip = as.character(code_municip)) %>%
        group_by(code_municip) %>%
        summarise(
            mean_resid_dev = mean(resid_deviance, na.rm = TRUE),
            mean_resid_prs = mean(resid_pearson, na.rm = TRUE),
            sum_sq_pearson = sum(resid_pearson^2),
            mean_fitted    = mean(fitted, na.rm = TRUE),
            sd_resid       = sd(resid_deviance, na.rm = TRUE),
            n_obs          = n(),
            .groups        = "drop"
        ) %>%
        mutate(
            # Contribution to Pearson chi-sq relative to df
            chi_sq_contrib = sum_sq_pearson / n_obs,
            # Standardized mean residual
            z_resid = (mean_resid_dev - mean(mean_resid_dev)) / sd(mean_resid_dev)
        )

    # Flag extreme cases
    extreme_high <- municip_stats %>%
        slice_max(z_resid, n = top_n) %>%
        mutate(direction = "high")
    extreme_low <- municip_stats %>%
        slice_min(z_resid, n = top_n) %>%
        mutate(direction = "low")
    extreme_chisq <- municip_stats %>%
        slice_max(chi_sq_contrib, n = top_n) %>%
        mutate(direction = "high_leverage")

    extreme_df <- bind_rows(extreme_high, extreme_low, extreme_chisq) %>%
        distinct(code_municip, .keep_all = TRUE)

    cat(sprintf("  Total municipalities: %d\n", nrow(municip_stats)))
    cat(sprintf(
        "  Flagged: %d (top & bottom %d by mean residual + top %d by chi-sq)\n",
        nrow(extreme_df), top_n, top_n
    ))

    cat("\n  Top municipalities by standardized mean residual (positive):\n")
    for (i in seq_len(min(5, nrow(extreme_high)))) {
        row <- extreme_high[i, ]
        cat(sprintf(
            "    %s  z=%.2f  mean_resid=%.4f  n=%d\n",
            row$code_municip, row$z_resid, row$mean_resid_dev, row$n_obs
        ))
    }
    cat("\n  Top municipalities by standardized mean residual (negative):\n")
    for (i in seq_len(min(5, nrow(extreme_low)))) {
        row <- extreme_low[i, ]
        cat(sprintf(
            "    %s  z=%.2f  mean_resid=%.4f  n=%d\n",
            row$code_municip, row$z_resid, row$mean_resid_dev, row$n_obs
        ))
    }

    cat("\n  Top municipalities by Pearson chi-sq contribution:\n")
    for (i in seq_len(min(5, nrow(extreme_chisq)))) {
        row <- extreme_chisq[i, ]
        cat(sprintf(
            "    %s  chi_sq/obs=%.2f  mean_fitted=%.2f  n=%d\n",
            row$code_municip, row$chi_sq_contrib, row$mean_fitted, row$n_obs
        ))
    }
    cat("\n")

    # Plot: distribution of municipality-level mean residuals with flags
    p <- ggplot(municip_stats, aes(x = mean_fitted, y = mean_resid_dev)) +
        geom_point(alpha = 0.15, size = 1, color = "gray60") +
        geom_point(
            data = extreme_df,
            aes(color = direction), size = 2, alpha = 0.8
        ) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "gray30") +
        scale_color_manual(
            values = c(
                "high" = "firebrick", "low" = "steelblue",
                "high_leverage" = "darkorange"
            ),
            labels = c(
                "high" = "High residual", "low" = "Low residual",
                "high_leverage" = "High leverage"
            ),
            name = NULL
        ) +
        labs(
            x = "Mean fitted value",
            y = "Mean deviance residual",
            title = "Municipality-Level Mean Residuals vs Mean Fitted",
            subtitle = paste0(
                "Highlighted: ", nrow(extreme_df),
                " flagged municipalities (extreme residual or leverage)"
            )
        ) +
        theme_project(base_size = 13) +
        theme(
            plot.title = element_text(face = "bold", size = 14),
            plot.subtitle = element_text(color = "gray40", size = 10),
            legend.position = "bottom"
        )

    cat(sprintf("  Flagged municipality codes saved for potential leave-out analysis\n\n"))

    list(
        extreme_df  = extreme_df,
        all_stats   = municip_stats,
        plot        = p
    )
}


# ==============================================================================
# 7. MASTER WRAPPER
# ==============================================================================

#' Run All Panel Model Diagnostics
#'
#' Convenience wrapper that runs all diagnostic checks on a single model,
#' saves plots and results to an output directory.
#'
#' @param model Fitted bam/gam model.
#' @param coord_lookup Data frame with code_municip, lat, lon.
#' @param output_dir Directory to save plots and results.
#' @param model_label Short label for file naming (e.g. "stageC").
#' @param spatial_dist_km Distance for Moran's I test. Default 300.
#' @param sample_frac Fraction of points for residual vs fitted plot.
#' @param log_x_fitted Logical; if TRUE (default), use log10 x-axis for
#'   the residuals vs fitted plot.
#' @return A list of all diagnostic results (invisible).
run_all_diagnostics <- function(model, coord_lookup, output_dir,
                                model_label = "model",
                                spatial_dist_km = 300,
                                sample_frac = 0.1,
                                log_x_fitted = TRUE) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    cat("==============================================================\n")
    cat("PANEL MODEL DIAGNOSTICS\n")
    cat("Run started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
    cat(sprintf("Model class: %s\n", class(model)[1]))
    cat(sprintf("Observations: %s\n", format(length(residuals(model)), big.mark = ",")))
    cat(sprintf("Output: %s\n", output_dir))
    cat("==============================================================\n\n")

    # Extract residuals once
    cat("Extracting residuals...\n")
    resid_df <- extract_resid_df(model)
    cat(sprintf(
        "  Rows: %s | Municipalities: %d\n\n",
        format(nrow(resid_df), big.mark = ","),
        length(unique(resid_df$code_municip))
    ))

    results <- list()

    # 1. Overdispersion
    results$overdispersion <- check_overdispersion(model)

    # 2. Residuals vs fitted
    cat("Creating residuals vs fitted plot...\n")
    p_rvf <- plot_residuals_vs_fitted(resid_df,
        sample_frac = sample_frac,
        log_x = log_x_fitted
    )
    for (ext in c("pdf", "png")) {
        ggsave(file.path(output_dir, paste0(model_label, "_resid_vs_fitted.", ext)),
            p_rvf,
            width = 10, height = 7, dpi = 300,
            device = if (ext == "pdf") cairo_pdf else NULL
        )
    }
    results$plot_resid_fitted <- p_rvf
    cat("  Saved.\n\n")

    # 3. Residuals over time
    if ("date_approx" %in% names(resid_df)) {
        cat("Creating residuals over time plot...\n")
        p_rot <- plot_residuals_over_time(resid_df)
        for (ext in c("pdf", "png")) {
            ggsave(file.path(output_dir, paste0(model_label, "_resid_over_time.", ext)),
                p_rot,
                width = 12, height = 6, dpi = 300,
                device = if (ext == "pdf") cairo_pdf else NULL
            )
        }
        results$plot_resid_time <- p_rot
        cat("  Saved.\n\n")
    } else {
        cat("  Skipping time plot — date_approx not available.\n\n")
    }

    # 4. Spatial autocorrelation
    results$spatial <- test_spatial_autocorrelation(
        resid_df, coord_lookup,
        dist_km = spatial_dist_km
    )

    # 5. Temporal autocorrelation
    if ("date_approx" %in% names(resid_df)) {
        cat("Creating temporal autocorrelation plots...\n")
        p_acf <- test_temporal_autocorrelation(resid_df)
        for (ext in c("pdf", "png")) {
            ggsave(file.path(output_dir, paste0(model_label, "_acf.", ext)),
                p_acf,
                width = 10, height = 10, dpi = 300,
                device = if (ext == "pdf") cairo_pdf else NULL
            )
        }
        results$plot_acf <- p_acf
        cat("  Saved.\n\n")
    } else {
        cat("  Skipping ACF — date_approx not available.\n\n")
    }

    # 6. Influential units
    infl <- find_influential_units(resid_df)
    for (ext in c("pdf", "png")) {
        ggsave(file.path(output_dir, paste0(model_label, "_influential.", ext)),
            infl$plot,
            width = 10, height = 7, dpi = 300,
            device = if (ext == "pdf") cairo_pdf else NULL
        )
    }
    results$influential <- infl

    # Save municipality-level stats
    saveRDS(
        infl$all_stats,
        file.path(output_dir, paste0(model_label, "_municip_stats.rds"))
    )
    saveRDS(
        infl$extreme_df,
        file.path(output_dir, paste0(model_label, "_flagged_units.rds"))
    )

    # Summary
    cat("==============================================================\n")
    cat("DIAGNOSTICS COMPLETE\n")
    cat(sprintf("  Overdispersion ratio: %.4f\n", results$overdispersion$ratio))
    cat(sprintf(
        "  Spatial: Moran's I = %+.4f (p = %.4f)\n",
        results$spatial$morans_i, results$spatial$p_value
    ))
    cat(sprintf(
        "  Influential: %d municipalities flagged\n",
        nrow(infl$extreme_df)
    ))
    cat(sprintf("  Output dir: %s\n", output_dir))
    cat("==============================================================\n")

    invisible(results)
}
