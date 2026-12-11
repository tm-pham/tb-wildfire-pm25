# ==============================================================================
# SCPC and C-SCPC spatial-correlation-robust inference for a scalar contrast
# ==============================================================================
#
# Mueller & Watson (2022), "Spatial Correlation Robust Inference",
# Econometrica 90(6), https://doi.org/10.3982/ECTA19465 (SCPC), and
# Mueller & Watson (2023), "Spatial Correlation Robust Inference in Linear
# Regression and Panel Models", JBES 41(4):1050-1064,
# https://doi.org/10.1080/07350015.2022.2127737 (C-SCPC).
#
# Adapted to the penalized Poisson DLM through per-location influence values:
# for a scalar contrast theta = c'gamma of the exposure block,
#   phi_l = sum_{i in l} xb_i (y_i - mu_i),   xb_i = c' A z_i,
# where z_i is the exposure design row with all other model terms partialled
# out and A = Vp_dl / scale is the dl block of the inverse penalized Hessian.
# theta_hat - theta ~= sum_l phi_l, and phi plays the role of u_hat_l in
# Mueller-Watson (clusters l = municipalities, all months within a cluster).
#
#   SCPC:   SE = sqrt( q^-1 sum_j (r_j' phi)^2 ),  r_j = top-q eigenvectors of
#           M1 Sigma(c_min) M1 with r_j'r_j = n, Sigma(c)_lk = exp(-c d_lk)
#           (great-circle km); CI = theta_hat +/- cv * SE with cv chosen so
#           that size <= alpha for every c >= c_min, where c_min gives average
#           pairwise correlation rho_max (eq. 5, Sec. 5.1).
#   C-SCPC: cv = max(cv_SCPC, cv_V), cv_V controlling size conditional on the
#           regressors under e_l = x_l^s a_l (Sec. 2.3, 5.1). GLM version uses
#           the working-weight transform x*_i = sqrt(w_i) xb_i (see
#           scpc_cond_W()). The penalized / GLM adaptation is ours, not the
#           paper's; validate with 03_diagnostics/sim_conley_cutoff_coverage.R.
#
# Rejection probabilities of the Gaussian quadratic form are computed exactly
# with Imhof's (1961) formula.
# ==============================================================================

# Great-circle distance matrix (km) between points (lat, lon in degrees).
scpc_dist_km <- function(lat, lon) {
    la <- lat * pi / 180; lo <- lon * pi / 180
    h <- sin(outer(la, la, "-") / 2)^2 + outer(cos(la), cos(la)) * sin(outer(lo, lo, "-") / 2)^2
    6371 * 2 * asin(pmin(sqrt(h), 1))
}

# P(sum_k lambda_k chi2_1 > 0) by Imhof's formula.
scpc_imhof_gt0 <- function(lambda) {
    lambda <- lambda / max(abs(lambda))
    lambda <- lambda[abs(lambda) > 1e-12]
    if (all(lambda > 0)) return(1)
    if (all(lambda < 0)) return(0)
    f <- function(u) {
        lu <- outer(lambda, u)
        th <- 0.5 * colSums(atan(lu))
        rho <- exp(0.25 * colSums(log1p(lu^2)))
        sin(th) / (u * rho)
    }
    v <- stats::integrate(f, 0, Inf, subdivisions = 2000L, rel.tol = 1e-9,
                          stop.on.error = FALSE)$value
    min(max(0.5 + v / pi, 0), 1)
}

# Rejection probability of (h1)^2 > cv^2 q^-1 sum_{j<=q} h_{j+1}^2, h ~ N(0, Omega)
# (Omega = W' Sigma W restricted to the first q + 1 columns).
scpc_reject_prob <- function(Omega, cv, q) {
    idx <- seq_len(q + 1)
    Om <- Omega[idx, idx, drop = FALSE]
    U <- chol((Om + t(Om)) / 2, pivot = TRUE)
    piv <- attr(U, "pivot")
    rk <- attr(U, "rank")
    U <- U[seq_len(rk), order(piv), drop = FALSE]
    Dm <- diag(c(1, rep(-cv^2 / q, q)), q + 1)
    lam <- eigen(U %*% Dm %*% t(U), symmetric = TRUE, only.values = TRUE)$values
    scpc_imhof_gt0(lam)
}

# Smallest cv with max_c P(reject) <= alpha.
scpc_cv <- function(Omega_list, q, alpha = 0.05) {
    f <- function(cv) max(vapply(Omega_list, scpc_reject_prob, numeric(1), cv = cv, q = q)) - alpha
    hi <- 4
    while (f(hi) > 0 && hi < 1e4) hi <- hi * 2
    stats::uniroot(f, c(1e-3, hi), tol = 1e-6)$root
}

# p-value of |tau|: max over c of the rejection probability at cv = |tau|.
scpc_pvalue <- function(Omega_list, tau, q) {
    max(vapply(Omega_list, scpc_reject_prob, numeric(1), cv = abs(tau), q = q))
}

# W' Sigma(c) W for every c in the grid (+ the iid limit Sigma = I).
scpc_omega_list <- function(W, setup) {
    out <- lapply(setup$c_grid, function(cc) {
        K <- exp(-cc * setup$D)
        crossprod(W, K %*% W)
    })
    c(out, list(crossprod(W)))
}

#' Location-only part of SCPC: kernel, eigenvectors, q, cv_SCPC.
#' @param lat,lon Location coordinates (one per cluster, in phi's order).
#' @param rho_max Largest average pairwise correlation to guard against.
#' @param q_max Largest number of principal components considered.
#' @param grid_fac,rho_floor Size-control grid c_min * grid_fac^k up to the c
#'   with average correlation rho_floor (plus the iid limit), as in the
#'   Mueller-Watson reference code (factor 1.2, floor 1e-5).
#' @param alpha Test level (CI level 1 - alpha).
scpc_setup <- function(lat, lon, rho_max, q_max = 40, grid_fac = 1.2,
                       rho_floor = 1e-5, alpha = 0.05, verbose = TRUE) {
    n <- length(lat)
    D <- scpc_dist_km(lat, lon)
    rhobar <- function(cc) (sum(exp(-cc * D)) - n) / (n * (n - 1))
    c_of <- function(rb) exp(stats::uniroot(function(lc) rhobar(exp(lc)) - rb,
                                            c(log(1e-7), log(100)), tol = 1e-8)$root)
    c_min <- c_of(rho_max)
    c_max <- c_of(rho_floor)
    c_grid <- c_min * grid_fac^(0:max(1, ceiling(log(c_max / c_min) / log(grid_fac))))

    K <- exp(-c_min * D)
    K <- K - rowMeans(K) # M1 K M1 (K symmetric)
    K <- t(t(K) - colMeans(K))
    ev <- eigen((K + t(K)) / 2, symmetric = TRUE)
    rm(K)
    R <- ev$vectors[, seq_len(q_max), drop = FALSE] * sqrt(n)

    setup <- list(n = n, D = D, rho_max = rho_max, c_min = c_min, c_grid = c_grid,
                  alpha = alpha, R_all = R)
    W <- cbind(1, R)
    Om <- scpc_omega_list(W, setup)

    # q: minimize expected CI length under iid, cv(q) * E sqrt(chi2_q / q).
    e_sd <- function(q) sqrt(2 / q) * exp(lgamma((q + 1) / 2) - lgamma(q / 2))
    qs <- seq_len(q_max)
    cvs <- vapply(qs, function(q) scpc_cv(Om, q, alpha), numeric(1))
    len <- cvs * e_sd(qs)
    q <- qs[which.min(len)]
    if (verbose) {
        cat(sprintf("SCPC setup: n = %d, rho_max = %g, c_min = %.3g /km (corr %.2f at 100 km), q = %d, cv = %.3f\n",
                    n, rho_max, c_min, exp(-c_min * 100), q, cvs[q]))
    }
    setup$q <- q
    setup$R <- R[, seq_len(q), drop = FALSE]
    setup$cv_scpc <- cvs[q]
    setup$Omega_scpc <- Om
    setup$q_table <- data.frame(q = qs, cv = cvs, rel_length = len / min(len))
    setup
}

#' Conditional W-tilde for C-SCPC (GLM working-weight version), in two steps
#' mirroring the reference set_Wx_cluster (Stata; scpcR .orthogonalize_W_cluster):
#' (1) scpc_cond_V(): worst-case error directions, the regressor unit-normalized
#'     WITHIN each location, x*_i / ||x*_l|| times R[l, j], with
#'     x*_i = sqrt(w_i) xb_i (returned on the unweighted scale, divided by sqrt(w));
#' (2) the caller partials ALL model terms out of V (weighted projection,
#'     .conley_residualize(model, V, dl)); (3) scpc_cond_W() aggregates the
#'     influence of those errors per location: sum_i w_i xb_i V_res_ij.
#' The normalization must come BEFORE the residualization: residualizing mixes
#' rows across locations (state x year / state x month FEs), so dividing
#' afterwards (the pre-2026-11-23 version) is not equivalent and lets the
#' worst-case errors scale with |x|, inflating cv_C-SCPC.
#' @param xb N-vector, effective scalar regressor c' A z_i (other terms out).
#' @param w N-vector of working weights.
#' @param loc_idx N-vector of location indices (1..n, setup order).
#' @param R n x q matrix of SCPC eigenvectors (setup$R).
scpc_cond_V <- function(xb, w, loc_idx, R) {
    nrm <- sqrt(as.numeric(rowsum(w * xb^2, loc_idx, reorder = TRUE)))
    s <- ifelse(nrm[loc_idx] > 0, xb / nrm[loc_idx], 0)
    s * R[loc_idx, , drop = FALSE]
}
#' @param V_res N x q matrix: scpc_cond_V() output with ALL model terms
#'   (FEs, covariates, every penalized block) partialled out by the fit's
#'   weighted penalized projection.
scpc_cond_W <- function(xb, w, loc_idx, V_res, n) {
    nrm <- sqrt(as.numeric(rowsum(w * xb^2, loc_idx, reorder = TRUE)))
    stopifnot(length(nrm) == n)
    cbind(nrm, rowsum(w * xb * V_res, loc_idx, reorder = TRUE))
}

#' SCPC and C-SCPC inference for theta from per-location influences phi.
#' @param phi n-vector of influences in setup location order.
#' @param theta Point estimate (same scale as phi).
#' @param setup From scpc_setup().
#' @param W_cond Optional n x (q+1) matrix from scpc_cond_W() for C-SCPC.
scpc_inference <- function(phi, theta, setup, W_cond = NULL) {
    q <- setup$q
    se <- sqrt(mean(drop(crossprod(setup$R, phi))^2))
    tau <- theta / se
    res <- data.frame(method = "SCPC", rho_max = setup$rho_max, q = q,
                      se = se, cv = setup$cv_scpc,
                      lo = theta - setup$cv_scpc * se, hi = theta + setup$cv_scpc * se,
                      p = scpc_pvalue(setup$Omega_scpc, tau, q))
    if (!is.null(W_cond)) {
        Om_v <- scpc_omega_list(W_cond, setup)
        cv_v <- scpc_cv(Om_v, q, setup$alpha)
        cv_c <- max(setup$cv_scpc, cv_v)
        res <- rbind(res, data.frame(method = "C-SCPC", rho_max = setup$rho_max, q = q,
                                     se = se, cv = cv_c,
                                     lo = theta - cv_c * se, hi = theta + cv_c * se,
                                     p = max(res$p, scpc_pvalue(Om_v, tau, q))))
    }
    res
}
