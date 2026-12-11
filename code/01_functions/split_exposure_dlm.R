# ============================================================================ #
# Split-exposure penalized DLM helpers
# ---------------------------------------------------------------------------- #
# Used by the transported-smoke (23_local_fire_activity/run_transported_smoke.R)
# and burning-season (27_burning_season/run_burning_season.R) sensitivities.
#
# The headline exposure X[, l] (exceedance days at lag l) is split into two
# parts by a 0/1 indicator per row and lag, X = X * I + X * (1 - I), and each
# part gets its own penalized P-spline lag block with the SAME basis/penalty.
# The headline model is the special case where both blocks share one
# coefficient vector, so the two lag-responses are directly comparable to it.
# ============================================================================ #

#' Split exceedance lag columns into two parts by a 0/1 indicator matrix
#'
#' @param data Data frame holding the exceedance lag columns.
#' @param lag_vars Character. Exceedance lag column names (lag order).
#' @param indicator N x length(lag_vars) matrix: 1 = part A, 0 = part B,
#'   NA = unclassifiable (both parts NA -> row dropped as incomplete).
#' @param part_names Length-2 character: column stems for parts A and B.
#' @return list(data, vars = list(A = ..., B = ...)) with 2 x length(lag_vars)
#'   new columns named <part>_lag<l>mo.
split_lag_columns <- function(data, lag_vars, indicator, part_names) {
    stopifnot(ncol(indicator) == length(lag_vars), nrow(indicator) == nrow(data),
              length(part_names) == 2)
    lags <- seq_along(lag_vars)
    vars_a <- sprintf("%s_lag%dmo", part_names[1], lags)
    vars_b <- sprintf("%s_lag%dmo", part_names[2], lags)
    for (l in lags) {
        x <- data[[lag_vars[l]]]
        data[[vars_a[l]]] <- x * indicator[, l]
        data[[vars_b[l]]] <- x * (1 - indicator[, l])
    }
    list(data = data, vars = setNames(list(vars_a, vars_b), part_names))
}

#' Share of exceedance days falling in part A, overall and by lag
split_exposure_share <- function(data, lag_vars, indicator) {
    X <- as.matrix(data[, lag_vars, drop = FALSE])
    ok <- !is.na(indicator) & !is.na(X)
    by_lag <- vapply(seq_along(lag_vars), function(l) {
        o <- ok[, l]
        sum(X[o, l] * indicator[o, l]) / sum(X[o, l])
    }, numeric(1))
    list(overall = sum(X[ok] * indicator[ok]) / sum(X[ok]), by_lag = by_lag)
}

#' Lag-responses, average monthly effects and block contrast for a 2-block fit
#'
#' One JOINT Conley sandwich over both blocks (2k x 2k), so the between-block
#' covariance enters the contrast test; per-block CIs use its diagonal blocks.
#'
#' @param model Fitted bam() with matrix terms named by `blocks`.
#' @param data Model frame data (lat/lon + block matrix columns).
#' @param blocks Named character: c(label_A = "dl_a", label_B = "dl_b").
#' @param lag_basis,lag_positions From create_penalized_lag_block().
#' @return list(curves = list per block, effects = data.frame, contrast =
#'   data.frame, vcov = joint Conley matrix)
summarise_split_blocks <- function(model, data, blocks, lag_basis, lag_positions,
                                   scale_per, cutoff, ci_level = 0.95) {
    V_joint <- vcov_conley_bam(model = model, data = data, cutoff = cutoff,
                               dl_prefix = unname(blocks), lat = "lat", lon = "lon",
                               verbose = FALSE)
    n_lags <- length(lag_positions)
    z <- qnorm(1 - (1 - ci_level) / 2)

    curves <- list()
    effects <- data.frame()
    w_cum <- colSums(lag_basis * scale_per)
    for (lab in names(blocks)) {
        bn <- grep(paste0("^", blocks[[lab]]), rownames(V_joint), value = TRUE)
        V_blk <- V_joint[bn, bn, drop = FALSE]
        attr(V_blk, "vcov_type") <- sprintf("Conley spatial HAC (cutoff = %g km)", cutoff)
        cur <- extract_lag_response_bam(
            model = model, lag_basis = lag_basis, dl_prefix = blocks[[lab]],
            lag_positions = lag_positions, scale_per = scale_per,
            vcov_override = V_blk)
        cum <- attr(cur, "cumulative")
        avg <- avg_from_cumulative(cum, n_lags)
        curves[[lab]] <- cur
        effects <- rbind(effects, data.frame(
            block           = lab,
            avg_monthly_pct = avg$pct_change,
            avg_monthly_lo  = avg$pct_change_lower,
            avg_monthly_hi  = avg$pct_change_upper,
            peak_lag        = cur$lag[which.max(cur$pct_change)],
            cumulative_pct  = cum$pct_change,
            cumulative_lo   = cum$pct_change_lower,
            cumulative_hi   = cum$pct_change_upper,
            edf             = sum(model$edf[grepl(paste0("^", blocks[[lab]]), names(coef(model)))]),
            stringsAsFactors = FALSE))
    }

    # Contrast A - B in the cumulative log-RR (equivalently in the average
    # monthly log-RR, which is cumulative / n_lags: same z and p).
    bn_a <- grep(paste0("^", blocks[[1]]), rownames(V_joint), value = TRUE)
    bn_b <- grep(paste0("^", blocks[[2]]), rownames(V_joint), value = TRUE)
    w <- c(w_cum, -w_cum)
    d <- sum(w * coef(model)[c(bn_a, bn_b)])
    se_d <- sqrt(as.numeric(t(w) %*% V_joint[c(bn_a, bn_b), c(bn_a, bn_b)] %*% w))
    contrast <- data.frame(
        contrast            = sprintf("%s vs %s", names(blocks)[1], names(blocks)[2]),
        avg_monthly_rr_ratio = exp(d / n_lags),
        avg_monthly_rr_ratio_lo = exp((d - z * se_d) / n_lags),
        avg_monthly_rr_ratio_hi = exp((d + z * se_d) / n_lags),
        z = d / se_d,
        p = 2 * pnorm(-abs(d / se_d)),
        stringsAsFactors = FALSE)

    list(curves = curves, effects = effects, contrast = contrast, vcov = V_joint)
}

#' Overlay of the two block lag-responses
plot_split_lag_responses <- function(curves, colours, ylab) {
    df <- do.call(rbind, lapply(names(curves), function(lab) {
        transform(curves[[lab]][, c("lag", "pct_change", "pct_change_lower", "pct_change_upper")],
                  block = lab)
    }))
    df$block <- factor(df$block, levels = names(curves))
    ggplot(df, aes(x = lag, y = pct_change, colour = block, fill = block)) +
        geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
        geom_ribbon(aes(ymin = pct_change_lower, ymax = pct_change_upper),
                    alpha = 0.15, colour = NA) +
        geom_line(linewidth = 0.9) +
        scale_colour_manual(values = colours, name = NULL) +
        scale_fill_manual(values = colours, name = NULL) +
        scale_x_continuous(breaks = seq(0, max(df$lag), 3)) +
        labs(x = "Lag (months)", y = ylab) +
        theme_classic(base_size = 11) +
        theme(axis.line = element_line(colour = "black"),
              legend.position = "top")
}
