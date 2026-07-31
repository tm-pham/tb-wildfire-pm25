# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham, mui.k.pham@gmail.com
# Title: basis_correlation() — Pearson correlation of penalized DL basis design
# ---------------------------------------------------------------------------- #
# Description:
# Diagnostic for penalized P-spline distributed-lag blocks built via
# create_penalized_lag_block(): computes the Pearson correlation matrix of the
# *projected design columns* Z = X B (one column per basis function k), and
# returns a heatmap plot. High off-diagonal magnitudes indicate collinearity
# in the GAM design, which is precisely what the smoothness penalty shrinks
# against; reporting this matrix makes that collinearity explicit.
#
# Returns: list(cor_mat, plot, k, n_obs)
# ============================================================================ #

basis_correlation <- function(pl,
                              label = "lag block",
                              prefix = NULL) {
    if (is.null(prefix)) prefix <- pl$dl_prefix %||% "dl_mat"

    Z <- pl$data[[prefix]]
    if (is.null(Z)) {
        stop("basis_correlation(): no design column '", prefix,
             "' on pl$data. Did you pass the result of create_penalized_lag_block()?")
    }
    Z <- as.matrix(Z)

    keep <- stats::complete.cases(Z)
    Z <- Z[keep, , drop = FALSE]
    k  <- ncol(Z)

    cor_mat <- stats::cor(Z, method = "pearson")
    rownames(cor_mat) <- colnames(cor_mat) <- paste0("B", seq_len(k))

    cor_long <- as.data.frame(cor_mat) %>%
        tibble::rownames_to_column("basis_x") %>%
        tidyr::pivot_longer(
            -basis_x, names_to = "basis_y", values_to = "corr"
        ) %>%
        dplyr::mutate(
            basis_x = factor(basis_x, levels = paste0("B", seq_len(k))),
            basis_y = factor(basis_y, levels = rev(paste0("B", seq_len(k))))
        )

    p <- ggplot2::ggplot(cor_long,
                         ggplot2::aes(x = basis_x, y = basis_y, fill = corr)) +
        ggplot2::geom_tile(color = "white", linewidth = 0.4) +
        ggplot2::geom_text(
            ggplot2::aes(label = sprintf("%.2f", corr)),
            size = 3, color = "grey20"
        ) +
        ggplot2::scale_fill_gradient2(
            low      = "#2166AC",
            mid      = "white",
            high     = "#B2182B",
            midpoint = 0,
            limits   = c(-1, 1),
            name     = "Pearson r"
        ) +
        ggplot2::coord_fixed() +
        ggplot2::labs(
            x = NULL, y = NULL,
            title    = paste0("Basis correlation matrix - ", label),
            subtitle = sprintf(
                "Pearson r between projected design columns Z = X B (k = %d basis functions, n = %s rows); off-diagonal magnitudes indicate collinearity in the GAM design.",
                k, format(nrow(Z), big.mark = ",")
            )
        ) +
        theme_project(base_size = 11) +
        ggplot2::theme(
            plot.title    = ggplot2::element_text(face = "bold", size = 12),
            plot.subtitle = ggplot2::element_text(color = "grey30", size = 9),
            panel.grid    = ggplot2::element_blank(),
            axis.ticks    = ggplot2::element_blank()
        )

    list(cor_mat = cor_mat, plot = p, k = k, n_obs = nrow(Z))
}

# Format a correlation matrix for printing into a text log.
format_basis_correlation <- function(cor_mat, digits = 3) {
    paste(
        utils::capture.output(print(round(cor_mat, digits))),
        collapse = "\n"
    )
}
