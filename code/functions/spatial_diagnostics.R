# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Spatial Diagnostics Functions — Moran's I by Distance Band
# ------------------------------------------------------------------------------
# Description:
# Reusable functions for computing and visualizing spatial autocorrelation
# in model residuals. Used to empirically determine the Conley SE cutoff.
#
# Functions:
#   - extract_municipality_residuals(): Extract and collapse residuals
#   - compute_morans_i_by_distance():   Moran's I at distance bands
#   - plot_morans_i_by_distance():      Diagnostic plot
#   - print_moran_summary():            Console summary table
#   - compute_morans_i_by_year():       Time-stratified Moran's I
#
# Dependencies: spdep, sf, dplyr, ggplot2
# ==============================================================================


# ==============================================================================
# 1. EXTRACT AND COLLAPSE RESIDUALS
# ==============================================================================

#' Extract Municipality-Level Mean Residuals from a fitted Model
#'
#' For bam/gam models: extracts deviance residuals and the code_municip factor
#' directly from the model's stored data frame (model$model), avoiding
#' row-count mismatches with re-prepared data.
#'
#' @param model A fitted bam/gam or fixest model object.
#' @param coord_lookup A data frame with columns code_municip, lat, lon
#'   (one row per municipality). Used to attach spatial coordinates.
#'
#' @return An sf object with columns: code_municip, mean_resid, n_obs,
#'   geometry (point centroid from lat/lon).
extract_municipality_residuals <- function(model, coord_lookup) {
    # Extract deviance residuals
    resids <- residuals(model, type = "deviance")
    n_resid <- length(resids)
    cat(sprintf("  Residuals: %d observations\n", n_resid))

    # Get code_municip from the model's own stored data
    if (inherits(model, "bam") || inherits(model, "gam")) {
        mf <- model$model
        if ("code_municip" %in% names(mf)) {
            municip_ids <- mf$code_municip
        } else {
            stop("code_municip not found in model$model. Was it included in the formula?")
        }
    } else {
        # fixest: use the provided data
        municip_ids <- coord_lookup$code_municip
    }

    # Collapse to municipality-level means
    resid_df <- data.frame(
        code_municip = municip_ids,
        .resid = resids
    ) %>%
        group_by(code_municip) %>%
        summarise(
            mean_resid = mean(.resid, na.rm = TRUE),
            n_obs      = n(),
            .groups    = "drop"
        )

    # Ensure code_municip types match for join
    resid_df$code_municip <- as.character(resid_df$code_municip)
    coord_lookup$code_municip <- as.character(coord_lookup$code_municip)

    # Attach coordinates from lookup table
    resid_df <- resid_df %>%
        left_join(
            coord_lookup %>%
                select(code_municip, lat, lon) %>%
                distinct(),
            by = "code_municip"
        )

    n_missing <- sum(is.na(resid_df$lat))
    if (n_missing > 0) {
        cat(sprintf("  Warning: %d municipalities missing coordinates (dropped)\n", n_missing))
        resid_df <- resid_df %>% filter(!is.na(lat))
    }

    # Convert to sf point geometry
    resid_sf <- st_as_sf(resid_df, coords = c("lon", "lat"), crs = 4326)

    cat(sprintf(
        "  Collapsed %d observations to %d municipalities\n",
        sum(resid_df$n_obs), nrow(resid_df)
    ))

    resid_sf
}


# ==============================================================================
# 2. COMPUTE MORAN'S I BY DISTANCE BAND
# ==============================================================================

#' Compute Moran's I at Multiple Distance Thresholds
#'
#' For each distance threshold, constructs a binary spatial weight matrix
#' (neighbors within d km) and computes Moran's I using a permutation test.
#'
#' @param resid_sf An sf point object with a \code{mean_resid} column
#'   (from \code{extract_municipality_residuals()}).
#' @param dist_bands_km Numeric vector of distance thresholds in km.
#' @param nsim Number of Monte Carlo simulations for permutation test.
#'
#' @return A data frame with columns: distance_km, morans_i, expected_i,
#'   variance, p_value, n_links, pct_connected.
compute_morans_i_by_distance <- function(resid_sf,
                                         dist_bands_km,
                                         nsim = 999) {
    # Project to SIRGAS 2000 / Brazil Polyconic (EPSG:5880) for distance calcs
    resid_proj <- st_transform(resid_sf, crs = 5880)
    coords <- st_coordinates(resid_proj)
    n <- nrow(resid_proj)

    cat(sprintf(
        "Computing Moran's I for %d municipalities across %d distance bands\n",
        n, length(dist_bands_km)
    ))
    cat(sprintf("  Permutations per band: %d\n\n", nsim))

    results <- vector("list", length(dist_bands_km))

    for (i in seq_along(dist_bands_km)) {
        d_km <- dist_bands_km[i]
        d_m <- d_km * 1000 # Convert to meters for projected CRS

        cat(sprintf(
            "  [%2d/%d] Distance: %d km ... ",
            i, length(dist_bands_km), d_km
        ))

        # Create neighbors within distance threshold
        nb <- spdep::dnearneigh(coords, d1 = 0, d2 = d_m)

        # Count connectivity
        n_links <- sum(spdep::card(nb))
        pct_connected <- 100 * sum(spdep::card(nb) > 0) / n

        if (n_links == 0) {
            cat("no links — skipping\n")
            results[[i]] <- tibble(
                distance_km   = d_km,
                morans_i      = NA_real_,
                expected_i    = -1 / (n - 1),
                variance      = NA_real_,
                p_value       = NA_real_,
                n_links       = 0L,
                pct_connected = 0
            )
            next
        }

        # Convert to spatial weights (row-standardized)
        lw <- spdep::nb2listw(nb, style = "W", zero.policy = TRUE)

        # Permutation-based Moran's I (more robust than asymptotic)
        mc <- spdep::moran.mc(
            resid_sf$mean_resid,
            listw       = lw,
            nsim        = nsim,
            zero.policy = TRUE,
            alternative = "two.sided"
        )

        results[[i]] <- tibble(
            distance_km   = d_km,
            morans_i      = mc$statistic,
            expected_i    = -1 / (n - 1),
            variance      = var(mc$res),
            p_value       = mc$p.value,
            n_links       = n_links,
            pct_connected = pct_connected
        )

        cat(sprintf(
            "I = %+.4f  p = %.4f  (%.0f%% connected)\n",
            mc$statistic, mc$p.value, pct_connected
        ))
    }

    bind_rows(results)
}


# ==============================================================================
# 3. PLOTTING
# ==============================================================================

#' Plot Moran's I by Distance Band
#'
#' Creates a diagnostic plot showing Moran's I decay with distance.
#' Significant values are highlighted, and the expected value under
#' spatial randomness is shown as a reference line.
#'
#' @param moran_df Data frame from \code{compute_morans_i_by_distance()}.
#' @param alpha Significance level for highlighting. Default: 0.05.
#' @param nsim Number of simulations (for subtitle). Default: 999.
#' @param current_cutoff Numeric or NULL. If non-NULL, draws a vertical line
#'   at this distance to show the current Conley cutoff. Default: NULL.
#'
#' @return A ggplot object.
plot_morans_i_by_distance <- function(moran_df,
                                      alpha = 0.05,
                                      nsim = 999,
                                      current_cutoff = NULL) {
    moran_df <- moran_df %>%
        filter(!is.na(morans_i)) %>%
        mutate(significant = p_value < alpha)

    expected_i <- unique(moran_df$expected_i)[1]

    p <- ggplot(moran_df, aes(x = distance_km, y = morans_i)) +

        # Reference line: expected I under no spatial autocorrelation
        geom_hline(
            yintercept = expected_i,
            linetype   = "dashed",
            color      = "gray50",
            linewidth  = 0.5
        ) +

        # Zero reference
        geom_hline(yintercept = 0, color = "gray80", linewidth = 0.3) +

        # Moran's I values
        geom_line(color = "steelblue", linewidth = 0.8) +
        geom_point(
            aes(fill = significant, shape = significant),
            size = 3, color = "steelblue"
        ) +
        scale_fill_manual(
            values = c("TRUE" = "steelblue", "FALSE" = "white"),
            labels = c("TRUE" = paste0("p < ", alpha), "FALSE" = paste0("p >= ", alpha)),
            name   = NULL
        ) +
        scale_shape_manual(
            values = c("TRUE" = 21, "FALSE" = 21),
            guide  = "none"
        ) +

        # Axis labels
        labs(
            x = "Distance threshold (km)",
            y = "Moran's I",
            title = "Spatial Autocorrelation of Model Residuals by Distance Band",
            subtitle = paste0(
                "Permutation-based Moran's I (", nsim, " simulations) | ",
                "Dashed line = expected I under spatial randomness"
            ),
            caption = "Filled points indicate statistical significance"
        ) +
        theme_project(base_size = 13) +
        theme(
            plot.title = element_text(face = "bold", size = 14),
            plot.subtitle = element_text(color = "gray40", size = 10),
            legend.position = "bottom"
        )

    # Optional: mark current Conley cutoff
    if (!is.null(current_cutoff)) {
        p <- p +
            geom_vline(
                xintercept = current_cutoff,
                linetype   = "dotted",
                color      = "firebrick",
                linewidth  = 0.7
            ) +
            annotate(
                "text",
                x     = current_cutoff + 10,
                y     = max(moran_df$morans_i, na.rm = TRUE) * 0.95,
                label = paste0("Current cutoff\n(", current_cutoff, " km)"),
                color = "firebrick",
                hjust = 0,
                size  = 3.5
            )
    }

    p
}


# ==============================================================================
# 4. SUMMARY TABLE
# ==============================================================================

#' Print a Summary Table of Distance Band Results
#'
#' @param moran_df Data frame from \code{compute_morans_i_by_distance()}.
#' @param alpha Significance level.
print_moran_summary <- function(moran_df, alpha = 0.05) {
    cat("\n")
    cat("=================================================================\n")
    cat("  MORAN'S I BY DISTANCE BAND — SUMMARY\n")
    cat("=================================================================\n")
    cat(sprintf(
        "  %-10s  %-10s  %-10s  %-12s  %-8s\n",
        "Dist (km)", "Moran's I", "p-value", "% Connected", "Signif"
    ))
    cat("-----------------------------------------------------------------\n")

    for (i in seq_len(nrow(moran_df))) {
        row <- moran_df[i, ]
        sig_flag <- ifelse(!is.na(row$p_value) & row$p_value < alpha, "  ***", "")
        cat(sprintf(
            "  %-10d  %+.6f  %-10.4f  %10.1f%%  %s\n",
            row$distance_km,
            ifelse(is.na(row$morans_i), NA, row$morans_i),
            ifelse(is.na(row$p_value), NA, row$p_value),
            row$pct_connected,
            sig_flag
        ))
    }

    cat("-----------------------------------------------------------------\n")

    # Identify suggested cutoff: first distance where I is non-significant
    first_ns <- moran_df %>%
        filter(!is.na(p_value), p_value >= alpha) %>%
        slice_min(distance_km, n = 1)

    if (nrow(first_ns) > 0) {
        cat(sprintf(
            "\n  Suggested Conley cutoff: %d km\n",
            first_ns$distance_km
        ))
        cat("  (First distance where Moran's I is not statistically significant)\n")
    } else {
        cat("\n  Note: Moran's I is significant at all tested distances.\n")
        cat("  Consider extending the distance range or using the maximum tested distance.\n")
    }

    cat("=================================================================\n\n")
}


# ==============================================================================
# 5. TIME-STRATIFIED MORAN'S I
# ==============================================================================

#' Compute Moran's I by Distance Band for Specific Years
#'
#' Checks whether the spatial correlation structure is stable over time
#' by computing Moran's I for residuals within specific years rather than
#' averaging over the full panel.
#'
#' For bam/gam models, extracts code_municip and year info from the model's
#' stored data frame to avoid row-count mismatches. The year is extracted
#' from state_year (e.g. "SP_2015" -> 2015) if date_month is not available.
#'
#' @param model Fitted model (bam/gam or fixest).
#' @param coord_lookup A data frame with columns code_municip, lat, lon
#'   (one row per municipality). Used to attach spatial coordinates.
#' @param years Integer vector of years to evaluate.
#' @param dist_bands_km Distance thresholds.
#' @param nsim Number of permutations.
#'
#' @return A data frame with an additional \code{year} column.
compute_morans_i_by_year <- function(model, coord_lookup,
                                     years = c(2005, 2010, 2015, 2019),
                                     dist_bands_km = c(100, 150, 200, 300),
                                     nsim = 499) {
    resids <- residuals(model, type = "deviance")

    # Build a data frame from the model's own stored data
    if (inherits(model, "bam") || inherits(model, "gam")) {
        mf <- model$model
        stopifnot(
            "code_municip not in model$model" = "code_municip" %in% names(mf)
        )

        # Extract year: prefer date_month, fall back to state_year
        if ("date_month" %in% names(mf)) {
            yr_vec <- as.integer(format(mf$date_month, "%Y"))
        } else if ("state_year" %in% names(mf)) {
            # state_year is created via interaction(abbrev_state, year) -> "SP.2015"
            sy_char <- as.character(mf$state_year)
            # Extract trailing 4-digit year after any separator (. or _)
            yr_vec <- as.integer(sub(".*[._](\\d{4})$", "\\1", sy_char))
            if (all(is.na(yr_vec))) {
                cat("  DEBUG: First state_year levels:", head(unique(sy_char), 5), "\n")
                stop("Could not parse year from state_year. Check the format above.")
            }
        } else {
            stop("Cannot determine year: neither date_month nor state_year found in model$model")
        }

        resid_data <- data.frame(
            code_municip = mf$code_municip,
            .year        = yr_vec,
            .resid       = resids
        )
    } else {
        # fixest: use the provided data
        resid_data <- data.frame(
            code_municip = coord_lookup$code_municip,
            .year        = as.integer(format(coord_lookup$date_month, "%Y")),
            .resid       = resids
        )
    }

    # Ensure types match for coordinate join
    resid_data$code_municip <- as.character(resid_data$code_municip)
    coord_lookup$code_municip <- as.character(coord_lookup$code_municip)

    coord_tbl <- coord_lookup %>%
        select(code_municip, lat, lon) %>%
        distinct()

    # Report available years
    avail_years <- sort(unique(resid_data$.year))
    cat(sprintf("  Available years in model: %s\n", paste(avail_years, collapse = ", ")))
    years <- intersect(years, avail_years)
    if (length(years) == 0) {
        stop("None of the requested years are present in the model data")
    }
    cat(sprintf("  Evaluating years: %s\n", paste(years, collapse = ", ")))

    results_list <- vector("list", length(years))

    for (j in seq_along(years)) {
        yr <- years[j]
        cat(sprintf("\n--- Year: %d ---\n", yr))

        yr_df <- resid_data %>%
            filter(.year == yr) %>%
            left_join(coord_tbl, by = "code_municip") %>%
            group_by(code_municip, lat, lon) %>%
            summarise(
                mean_resid = mean(.resid, na.rm = TRUE),
                n_obs      = n(),
                .groups    = "drop"
            ) %>%
            filter(!is.na(lat))

        yr_sf <- st_as_sf(yr_df, coords = c("lon", "lat"), crs = 4326)

        yr_moran <- compute_morans_i_by_distance(
            resid_sf      = yr_sf,
            dist_bands_km = dist_bands_km,
            nsim          = nsim
        )

        yr_moran$year <- yr
        results_list[[j]] <- yr_moran
    }

    bind_rows(results_list)
}
