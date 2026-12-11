# ============================================================================ #
# Project: TB air pollution
# Title: Shared helpers for figure scripts that read saved DLM runs
# ---------------------------------------------------------------------------- #
# Description:
# Helpers that used to be copy-pasted into the Fig3 / FigS_* scripts:
#   locate_in_run()     find a result file inside a run folder (or results/)
#   extract_pm_source() PM2.5 inventory tag from a run-folder name
#   simulate_peaks()    posterior peak-lag draws from a saved lag-response
#   compute_avg()       average monthly % change (geometric mean over lags)
# All four read the attributes that the penalized fitting scripts attach to
# the saved lag_response rds: lag_basis, gamma, V_gamma, scale_per.
# ============================================================================ #


# Find `filename` in run_dir or run_dir/results. A path that already exists
# is returned as is. required = FALSE returns NA instead of stopping.
locate_in_run <- function(run_dir, filename, required = TRUE) {
    if (file.exists(filename)) return(filename)
    candidates <- c(file.path(run_dir, filename),
                    file.path(run_dir, "results", filename))
    hit <- candidates[file.exists(candidates)]
    if (length(hit) > 0) return(hit[1])
    if (required) {
        stop("Could not find ", filename, " in ", run_dir, " (or its results/).")
    }
    NA_character_
}


# PM2.5 inventory tag ("GFED_fire", "QFED_fire", "wildfire", "total") from a
# run-folder path or name; NA when none matches.
extract_pm_source <- function(run_dir_path) {
    bn <- basename(run_dir_path)
    for (src in c("GFED_fire", "QFED_fire", "wildfire", "total")) {
        if (grepl(paste0("_", src, "_"), bn, fixed = TRUE)) return(src)
    }
    NA_character_
}


# Posterior peak-lag draws. Draws gamma ~ N(gamma_hat, V_gamma), rebuilds the
# lag-response per draw and takes the peak lag within search_range (NULL = all
# lags). peak_type: "max" (default), "min" or "abs".
# low_prominence flags draws whose within-window mean % change is non-positive
# or whose peak / mean ratio is below prominence_threshold (1.0 = only the
# non-positive-mean filter); callers drop those draws.
simulate_peaks <- function(lag_curve, n_sim, seed, search_range = NULL,
                           prominence_threshold = 1.0, peak_type = "max") {
    lag_basis     <- attr(lag_curve, "lag_basis")
    gamma_hat     <- attr(lag_curve, "gamma")
    V_gamma       <- attr(lag_curve, "V_gamma")
    scale_per     <- attr(lag_curve, "scale_per")
    lag_positions <- lag_curve$lag
    if (is.null(lag_basis) || is.null(gamma_hat) || is.null(V_gamma)) {
        stop("lag_curve is missing lag_basis / gamma / V_gamma attributes. ",
             "Re-run the fitting script to regenerate the lag-response rds.")
    }

    set.seed(seed)
    gamma_draws    <- MASS::mvrnorm(n = n_sim, mu = gamma_hat, Sigma = V_gamma)
    beta_draws_raw <- gamma_draws %*% t(lag_basis)

    cols_keep <- if (is.null(search_range)) {
        seq_along(lag_positions)
    } else {
        which(lag_positions >= search_range[1] &
              lag_positions <= search_range[2])
    }
    if (length(cols_keep) == 0) stop("search_range does not overlap the lag range.")
    beta_search <- beta_draws_raw[, cols_keep, drop = FALSE]

    sub_idx <- switch(peak_type,
        max = apply(beta_search, 1, which.max),
        min = apply(beta_search, 1, which.min),
        abs = apply(abs(beta_search), 1, which.max),
        stop("peak_type must be 'max', 'min' or 'abs'.")
    )
    peak_idx  <- cols_keep[sub_idx]
    peak_lags <- lag_positions[peak_idx]

    peak_pct <- (exp(beta_draws_raw[cbind(seq_len(n_sim), peak_idx)] *
                     scale_per) - 1) * 100
    mean_pct_search  <- rowMeans((exp(beta_search * scale_per) - 1) * 100)
    prominence_ratio <- ifelse(mean_pct_search > 0,
                               peak_pct / mean_pct_search, NA_real_)
    low_prominence   <- is.na(prominence_ratio) |
                        prominence_ratio < prominence_threshold

    data.frame(sim = seq_len(n_sim), peak_lag = peak_lags, peak_pct = peak_pct,
               scale_per = scale_per, prominence_ratio = prominence_ratio,
               low_prominence = low_prominence)
}


# Average monthly % change per scale_per units: geometric mean of the
# per-lag effects over the full curve, or over lags in lag_range = c(lo, hi).
# Returns a list: pct_change, n_months, and lo{level}/hi{level} per CI level
# (e.g. lo80, hi95).
compute_avg <- function(lag_curve, ci_levels = c(0.80, 0.95), lag_range = NULL) {
    B         <- attr(lag_curve, "lag_basis")
    gamma_hat <- attr(lag_curve, "gamma")
    V_gamma   <- attr(lag_curve, "V_gamma")
    scale_per <- attr(lag_curve, "scale_per")
    rows <- if (is.null(lag_range)) seq_len(nrow(B)) else
        which(lag_curve$lag >= lag_range[1] & lag_curve$lag <= lag_range[2])
    n_sub    <- length(rows)
    w        <- as.numeric(colSums(B[rows, , drop = FALSE])) * scale_per
    beta_sub <- sum(w * gamma_hat)
    se_sub   <- sqrt(as.numeric(t(w) %*% V_gamma %*% w))

    out <- list(pct_change = (exp(beta_sub)^(1 / n_sub) - 1) * 100,
                n_months   = n_sub)
    for (cil in ci_levels) {
        z   <- stats::qnorm(1 - (1 - cil) / 2)
        tag <- as.character(round(cil * 100))
        out[[paste0("lo", tag)]] <- (exp(beta_sub - z * se_sub)^(1 / n_sub) - 1) * 100
        out[[paste0("hi", tag)]] <- (exp(beta_sub + z * se_sub)^(1 / n_sub) - 1) * 100
    }
    out
}


# Single-month (point-lag) climate lag-response from a saved RUNNING-MEAN fit.
#
# The headline temperature / precipitation cross-bases are built on the
# running-mean columns avg_*_mean_lag{k}mo = mean(x[t-1], ..., x[t-k])
# (create_mean_lag), not on single-month lags. The saved curve is therefore
# f(k) = coefficient on the k-month running mean, which is not the effect of
# a change in one month. Expanding the running means gives the equivalent
# single-month distributed lag
#   sum_k f(k) R_k = sum_j g(j) x[t-j],   g(j) = sum_{k >= j} f(k) / k,
# i.e. g = T f with T[j, k] = 1/k for j <= k. This returns g(j) for
# j = 1..max(k) with delta-method CIs from the saved vcov (exact: g is linear
# in gamma). Columns of T sum to 1, so the cumulative (sustained-shift) effect
# is unchanged; this is asserted against the saved "cumulative" attribute.
#
# lag_curve : saved lag-response data.frame with attributes lag_basis, gamma,
#             V_gamma, scale_per (from extract_lag_response_bam()).
# scale_per : display scale for the single-month effect (default: the saved
#             one). Applied to both estimate and SE.
# window_lags : running-mean window k of each basis row (default lag_curve$lag).
rolling_to_point_lag_response <- function(lag_curve,
                                          scale_per   = attr(lag_curve, "scale_per"),
                                          ci_level    = 0.95,
                                          window_lags = lag_curve$lag) {
    B  <- attr(lag_curve, "lag_basis")
    g  <- attr(lag_curve, "gamma")
    V  <- attr(lag_curve, "V_gamma")
    s0 <- attr(lag_curve, "scale_per")
    stopifnot(!is.null(B), !is.null(g), !is.null(V), !is.null(s0),
              nrow(B) == length(window_lags), ncol(B) == length(g),
              all(dim(V) == length(g)))
    B <- matrix(as.numeric(B), nrow = nrow(B))

    # The saved curve must be reproducible from its own attributes.
    stopifnot(max(abs(as.vector(B %*% g) * s0 - lag_curve$beta)) < 1e-10)

    J  <- seq_len(max(window_lags))
    Tm <- outer(J, window_lags, function(j, k) ifelse(j <= k, 1 / k, 0))
    A  <- (Tm %*% B) * scale_per                    # point-lag basis, scaled
    beta <- as.vector(A %*% g)
    se   <- sqrt(rowSums((A %*% V) * A))
    z    <- stats::qnorm(1 - (1 - ci_level) / 2)

    out <- data.frame(
        lag              = J,
        beta             = beta,
        se               = se,
        beta_lower       = beta - z * se,
        beta_upper       = beta + z * se,
        rr               = exp(beta),
        rr_lower         = exp(beta - z * se),
        rr_upper         = exp(beta + z * se),
        pct_change       = (exp(beta) - 1) * 100,
        pct_change_lower = (exp(beta - z * se) - 1) * 100,
        pct_change_upper = (exp(beta + z * se) - 1) * 100
    )

    # Sustained shift of +scale_per in every month of the window.
    w      <- colSums(A)
    b_cum  <- sum(w * g)
    se_cum <- sqrt(as.numeric(t(w) %*% V %*% w))
    cum_saved <- attr(lag_curve, "cumulative")
    if (!is.null(cum_saved)) {
        stopifnot(abs(b_cum * s0 / scale_per - cum_saved$beta) < 1e-8)
    }
    attr(out, "cumulative") <- data.frame(
        beta             = b_cum,
        se               = se_cum,
        rr               = exp(b_cum),
        rr_lower         = exp(b_cum - z * se_cum),
        rr_upper         = exp(b_cum + z * se_cum),
        pct_change       = (exp(b_cum) - 1) * 100,
        pct_change_lower = (exp(b_cum - z * se_cum) - 1) * 100,
        pct_change_upper = (exp(b_cum + z * se_cum) - 1) * 100
    )
    attr(out, "ci_level")  <- ci_level
    attr(out, "scale_per") <- scale_per
    attr(out, "lag_basis") <- Tm %*% B               # unscaled point-lag basis
    attr(out, "gamma")     <- g
    attr(out, "V_gamma")   <- V
    attr(out, "vcov_type") <- attr(lag_curve, "vcov_type")
    attr(out, "transform") <- "running-mean basis -> single-month lag (g = T f)"
    out
}
