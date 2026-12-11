# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Penalized Spline Distributed Lag Model - Continuous PM2.5 (mgcv::bam)
# ------------------------------------------------------------------------------
# Description:
# Implements a distributed lag model for continuous PM2.5 using a penalized
# spline basis over the lag dimension (lags 1-18 months), fitted via
# mgcv::bam for scalability with large panel data.
#
# Approach:
#   The lag-response function f(l) is modeled via the cross-basis trick:
#   construct K basis variables CB_k = sum_l B_k(l) * X_{t-l}, then include
#   them as parametric terms in bam(). The smoothness of f(l) is NOT penalized
#   in the GAM sense (cross-basis terms are parametric), but the basis
#   dimension K controls flexibility — set K generously and compare results
#   across K values to assess sensitivity, or treat it as an unpenalized
#   spline with fixed K (same as the fixest version).
#
#   NOTE: If you want true REML-penalized smoothness over lags, see the
#   alternative formulation in fit_penalized_dlm_smooth() which uses a
#   custom smooth constructor. The parametric cross-basis approach here
#   is simpler and directly comparable to the fixest pipeline.
#
# Fixed effects strategy for bam():
#   - Municipality, state×year, and state×month are included as parametric
#     factor terms (true fixed effects — no shrinkage, no distributional
#     assumptions). bam(discrete=TRUE) handles the large factor levels
#     efficiently via its discretized sparse matrix approach.
#
# Model:
#   log(E[Y_it]) = sum_{k=1}^{K} gamma_k * CB_k(i,t)
#                + covariates
#                + f_municip + state_year + state_month
#                + offset(log(pop))
#
# Dependencies:
#   - fixest (fepois, for unpenalized cross-basis models)
#   - mgcv (bam, for penalized lag models)
#   - splines (ns, for cross-basis construction)
#   - ggplot2, dplyr
# ==============================================================================

# Note: packages (mgcv, fixest, splines, dplyr, ggplot2) are loaded
# centrally via 00_config/packages.R → init.R

# Null-coalescing operator (used for optional attribute fallbacks)
`%||%` <- function(a, b) if (!is.null(a)) a else b


# ==============================================================================
# PART 1: CREATE CROSS-BASIS VARIABLES
# ==============================================================================

#' Create Cross-Basis Variables from Pre-Existing Lag Columns
#'
#' For each spline basis function B_k(l), creates:
#'   CB_k(i,t) = sum_{l=1}^{L} B_k(l) * X_{i,t-l}
#'
#' @param data Data frame containing the lag columns.
#' @param lag_varnames Character vector of lag column names in order (lag 1..L).
#' @param lag_df Integer. Degrees of freedom for the natural spline over lags.
#' @param prefix Character. Prefix for output cross-basis variable names.
#' @param intercept Logical. Passed to \code{splines::ns()}. TRUE (default)
#'   leaves the lag-response free at every lag. FALSE reproduces the pre-2026-11
#'   basis, in which every column is zero at the first lag, so the lag-response
#'   is forced to zero at lag 1 (the bug fixed in paneldlm 21658d2).
#' @param verbose Logical.
#'
#' @return A list with components:
#'   \describe{
#'     \item{data}{Data frame with K new cross-basis columns added.}
#'     \item{lag_basis}{Spline basis matrix B (n_lags x lag_df).}
#'     \item{lag_positions}{Integer vector of lag indices.}
#'     \item{cb_names}{Character vector of cross-basis column names.}
#'     \item{lag_df}{Degrees of freedom used.}
#'     \item{lag_varnames}{Original lag variable names.}
#'   }
#' @export
create_spline_crossbasis <- function(data,
                                     lag_varnames,
                                     lag_df = 5,
                                     lag_range = NULL,
                                     prefix = "pm25_cb",
                                     intercept = TRUE,
                                     verbose = TRUE) {
  # --- Optionally subset to a contiguous lag range ---
  # lag_range: integer vector of length 2, e.g. c(7, 18) to use lags 7-18 only.
  # lag_varnames is assumed to be ordered lag1, lag2, ..., lagN.
  if (!is.null(lag_range)) {
    stopifnot(length(lag_range) == 2, lag_range[1] >= 1, lag_range[2] >= lag_range[1])
    all_indices <- seq_along(lag_varnames) # 1, 2, ..., length(lag_varnames)
    keep <- all_indices >= lag_range[1] & all_indices <= lag_range[2]
    lag_varnames <- lag_varnames[keep]
  }

  n_lags <- length(lag_varnames)

  missing_vars <- setdiff(lag_varnames, names(data))
  if (length(missing_vars) > 0) {
    stop(
      "Lag variables not found in data: ",
      paste(head(missing_vars, 5), collapse = ", "),
      if (length(missing_vars) > 5) sprintf(" ... (%d more)", length(missing_vars) - 5)
    )
  }

  if (lag_df >= n_lags) {
    stop("lag_df (", lag_df, ") must be less than number of lags (", n_lags, ").")
  }

  # Use actual lag positions (e.g. 7:18) so the spline basis is placed correctly
  if (!is.null(lag_range)) {
    lags <- seq(lag_range[1], lag_range[2])
  } else {
    lags <- seq_len(n_lags)
  }

  if (verbose) {
    cat("Creating spline cross-basis variables\n")
    cat("  Lag variables:", lag_varnames[1], "...", lag_varnames[n_lags], "\n")
    cat("  Lag range:", min(lags), "to", max(lags), "months\n")
    cat("  Number of lags:", n_lags, "\n")
    cat("  Spline df:", lag_df, "\n")
  }

  # intercept = TRUE: without it every column is zero at the first lag, which
  # forces the lag-response to zero there.
  B <- ns(lags, df = lag_df, intercept = intercept, Boundary.knots = range(lags))

  if (verbose) {
    cat("  Basis matrix:", nrow(B), "lags x", ncol(B), "basis functions\n")
    knots <- attr(B, "knots")
    if (!is.null(knots)) {
      cat("  Internal knots at lags:", paste(round(knots, 1), collapse = ", "), "\n")
    }
  }

  lag_mat <- as.matrix(data[, lag_varnames, drop = FALSE])
  cb_names <- paste0(prefix, "_b", seq_len(lag_df))

  for (k in seq_len(lag_df)) {
    data[[cb_names[k]]] <- as.vector(lag_mat %*% B[, k])
  }

  if (verbose) {
    cat("  Cross-basis variables:", paste(cb_names, collapse = ", "), "\n")
    cat("✓ Cross-basis creation complete\n\n")
  }

  list(
    data          = data,
    lag_basis     = B,
    lag_positions = lags,
    cb_names      = cb_names,
    lag_df        = lag_df,
    lag_varnames  = lag_varnames
  )
}


# ==============================================================================
# PART 1B: CREATE PENALIZED LAG BLOCK (TRUE PENALIZATION VIA paraPen)
# ==============================================================================

#' Create a Penalized Distributed-Lag Block (dl_mat) from Pre-Existing Lag Columns
#'
#' This constructs a P-spline ("ps") basis over the lag index and projects the
#' lagged exposure matrix onto that basis:
#'   Z_k(i,t) = sum_l B_k(l) * X_{i,t-l}
#'
#' Then a true smoothness penalty over lags can be applied in mgcv::bam() via
#' paraPen = list(dl_mat = S), where S is the associated penalty matrix.
#'
#' @param data Data frame containing lag columns.
#' @param lag_varnames Character vector of lag column names in order (lag 1..L).
#' @param k Integer. Basis dimension (number of basis functions). Typical: 6-10.
#' @param prefix Character. Name for the matrix column (default "dl_mat").
#' @param verbose Logical.
#'
#' @return A list with components:
#'   \describe{
#'     \item{data}{Data frame with a matrix column \code{dl_mat} (N x k) added.}
#'     \item{lag_basis}{Basis matrix B (L x k).}
#'     \item{penalty_S}{Penalty matrix S (k x k).}
#'     \item{lag_positions}{Integer vector of lag indices.}
#'     \item{lag_varnames}{Original lag variable names.}
#'     \item{dl_prefix}{Name of the matrix column in data.}
#'     \item{dl_k}{Basis dimension k.}
#'   }
#' @export
create_penalized_lag_block <- function(data,
                                       lag_varnames,
                                       k = 8,
                                       lag_range = NULL,
                                       prefix = "dl_mat",
                                       verbose = TRUE) {
  # --- Optionally subset to a contiguous lag range ---
  if (!is.null(lag_range)) {
    stopifnot(length(lag_range) == 2, lag_range[1] >= 1, lag_range[2] >= lag_range[1])
    all_indices <- seq_along(lag_varnames)
    keep <- all_indices >= lag_range[1] & all_indices <= lag_range[2]
    lag_varnames <- lag_varnames[keep]
  }

  n_lags <- length(lag_varnames)

  missing_vars <- setdiff(lag_varnames, names(data))
  if (length(missing_vars) > 0) {
    stop(
      "Lag variables not found in data: ",
      paste(head(missing_vars, 5), collapse = ", "),
      if (length(missing_vars) > 5) sprintf(" ... (%d more)", length(missing_vars) - 5)
    )
  }

  if (k >= n_lags) {
    stop("k (", k, ") must be less than number of lags (", n_lags, ").")
  }

  # Use actual lag positions (e.g. 7:18) so the spline is placed correctly
  if (!is.null(lag_range)) {
    lags <- seq(lag_range[1], lag_range[2])
  } else {
    lags <- seq_len(n_lags)
  }

  if (verbose) {
    cat("Creating penalized lag block (P-spline over lag index)\n")
    cat("  Lag variables:", lag_varnames[1], "...", lag_varnames[n_lags], "\n")
    cat("  Lag range:", min(lags), "to", max(lags), "months\n")
    cat("  Number of lags:", n_lags, "\n")
    cat("  Basis type: ps | k =", k, "\n")
  }

  # Build basis and penalty using mgcv smooth constructor
  sc <- smoothCon(
    s(lags, bs = "ps", k = k),
    data = data.frame(lags = lags),
    absorb.cons = FALSE # keep B at full rank k so dimensions match penalty S
  )

  B <- sc[[1]]$X # (n_lags x k) — absorb.cons=FALSE ensures full-rank basis matching S
  S <- sc[[1]]$S[[1]] # (k x k)      — penalty matrix; must match ncol(B) for paraPen

  # Dimension guard: basis and penalty must agree for paraPen to apply correctly
  stopifnot(
    ncol(B) == k,
    nrow(S) == k,
    ncol(S) == k
  )

  if (verbose) {
    cat("  Basis matrix:", nrow(B), "lags x", ncol(B), "basis functions\n")
    cat("✓ Penalized lag block basis/penalty constructed\n\n")
  }

  lag_mat <- as.matrix(data[, lag_varnames, drop = FALSE]) # (N x n_lags)
  Z <- lag_mat %*% B # (N x k)

  # Store as matrix column so mgcv names coefficients consistently and paraPen can target the block
  data[[prefix]] <- I(Z)

  list(
    data          = data,
    lag_basis     = B,
    penalty_S     = S,
    lag_positions = lags,
    lag_varnames  = lag_varnames,
    dl_prefix     = prefix,
    dl_k          = k
  )
}


# ==============================================================================
# PART 2: PREPARE DATA FOR BAM
# ==============================================================================

#' Prepare Factor Variables for bam() Fixed Effects
#'
#' Ensures the columns needed for parametric fixed effects in bam() are factors.
#' Assumes state_year and state_month interaction columns already exist in the
#' data (e.g., created during data preparation). This function converts
#' code_municip, state_year, and state_month to factors if they are not already.
#'
#' Slim down a fitted bam/gam model before saving
#'
#' Strips large internal structures from a fitted bam() or gam() object that
#' are not needed for downstream extraction (lag-response curves, vcov,
#' predictions on new data with predict.gam, summary, AIC). With thousands of
#' fixed-effect levels, the default model object can be 5+ GB; this typically
#' reduces it by 90-99%.
#'
#' Preserved fields: coefficients, Vp/Ve (posterior vcov), edf, edf1, family,
#' formula, smooth, paraPen info, sp, scale, sig2, deviance, aic, df.residual,
#' nsdf, rank, null.deviance, iter, conv, method, prior.weights summary, and
#' all custom attributes (e.g., conley_vcov, elapsed_min, vcov_type).
#'
#' Removed fields: model frame, fitted values, residuals, weights, offset,
#' linear predictors, Q/R workspace (qrx, R), bam internal setup matrices (G).
#'
#' Note: predict() on new data still works because the smooth specification
#' and coefficients are preserved. Re-fitting (update()) does NOT work because
#' the model frame is gone.
#'
#' @param model A fitted bam() or gam() object.
#' @return The same object with bulky internal slots removed.
#' @export
#' Save residual diagnostics for a (soon-to-be-slimmed) bam model.
#'
#' Writes a small RDS containing fitted values, response/Pearson/deviance
#' residuals, and the offset, keyed by code_municip and date_month so the
#' table can be joined back to the panel later for diagnostics, residual
#' maps, dispersion checks, etc.
#'
#' Call this BEFORE slim_bam_model(), while residuals/fitted are still on
#' the model object.
#'
#' @param model Fitted bam()/gam() object (not yet slimmed).
#' @param data  The data frame the model was fitted on (for ID columns).
#' @param path  Output .rds path.
#' @param id_cols Character vector of ID columns to keep from `data`.
#' @export
save_bam_diagnostics <- function(model, data, path,
                                 id_cols = c("code_municip", "date_month"),
                                 cb_prefixes = NULL) {
  keep <- intersect(id_cols, names(data))
  if (length(keep) < length(id_cols)) {
    warning("Missing ID columns: ",
            paste(setdiff(id_cols, keep), collapse = ", "))
  }
  n <- length(model$fitted.values)
  if (nrow(data) != n) {
    # bam() drops rows with NAs (e.g. early periods of lag matrices). Realign
    # via the na.action attribute so diagnostics correspond to fitted rows.
    omitted <- model$na.action
    if (!is.null(omitted) && nrow(data) - length(omitted) == n) {
      data <- data[-as.integer(omitted), , drop = FALSE]
    } else {
      stop("nrow(data) (", nrow(data), ") != length(fitted) (", n,
           "). Pass the exact data frame used for fitting.")
    }
  }
  diag_df <- data.frame(
    data[, keep, drop = FALSE],
    fitted        = unname(model$fitted.values),
    resid_response = unname(residuals(model, type = "response")),
    resid_pearson  = unname(residuals(model, type = "pearson")),
    resid_deviance = unname(residuals(model, type = "deviance")),
    stringsAsFactors = FALSE
  )
  saveRDS(diag_df, path)

  # Optional: persist the artifacts needed for the posterior-predictive ACF
  # envelope diagnostic (see run_penalized_DLM_diagnostics.R, section 5).
  # Saved as a sibling file so the main diag_df stays small for users who
  # don't need the envelope.
  if (!is.null(cb_prefixes)) {
    coef_all <- names(coef(model))
    block_names <- unlist(lapply(cb_prefixes, function(p) {
      grep(paste0("^", p), coef_all, value = TRUE)
    }))
    if (length(block_names) > 0) {
      # Smoothing-parameter-uncertainty-corrected covariance Vc preferred;
      # if unavailable, fall back to the conditional Vp.
      V_block <- tryCatch(
        vcov(model, unconditional = TRUE)[block_names, block_names, drop = FALSE],
        error = function(e) vcov(model)[block_names, block_names, drop = FALSE]
      )
      X_block <- .extract_design_block(data, block_names, cb_prefixes)
      env_path <- file.path(
        dirname(path),
        sub("\\.rds$", "_envelope.rds", basename(path))
      )
      saveRDS(list(
        block_names = block_names,
        beta_block  = coef(model)[block_names],
        V_block     = V_block,
        X_block     = X_block,
        bread_type  = if (inherits(try(vcov(model, unconditional = TRUE), silent = TRUE),
                                   "try-error")) "Vp (conditional)" else "Vc (unconditional)"
      ), env_path)
    }
  }
  invisible(path)
}

# Internal: pull the design-matrix columns matching `block_names` out of
# `data`, handling both penalized matrix columns (e.g. data$dl_mat, n x k)
# and unpenalized scalar columns (e.g. data$temp_cb_b1 ... data$temp_cb_bK).
.extract_design_block <- function(data, block_names, cb_prefixes) {
  cols <- lapply(block_names, function(nm) {
    if (nm %in% names(data) && !is.matrix(data[[nm]])) {
      return(as.numeric(data[[nm]]))
    }
    for (p in cb_prefixes) {
      if (startsWith(nm, p) && p %in% names(data) && is.matrix(data[[p]])) {
        idx <- suppressWarnings(as.integer(substr(nm, nchar(p) + 1, nchar(nm))))
        if (!is.na(idx) && idx >= 1L && idx <= ncol(data[[p]])) {
          return(as.numeric(data[[p]][, idx]))
        }
      }
    }
    stop("Could not locate design column for coefficient '", nm, "'.")
  })
  out <- do.call(cbind, cols)
  colnames(out) <- block_names
  out
}


#' Plot standard residual diagnostics for a fitted bam/gam model.
#'
#' Produces a 2x3 panel: (1) deviance residuals vs fitted (log scale),
#' (2) QQ plot of deviance residuals, (3) scale-location, (4) residual
#' histogram, (5) mean residual over time (if `date_month` provided),
#' (6) text panel with overall fit statistics (deviance, dispersion).
#'
#' Pass either a fitted (un-slimmed) `model` + `data`, OR a precomputed
#' `diag_df` from `save_bam_diagnostics()`.
#'
#' @param diag_df Data frame from save_bam_diagnostics() (preferred — works
#'   even after the model is slimmed).
#' @param model   Optional fitted bam()/gam() (used only for the dispersion
#'   text panel; ignored if NULL).
#' @param path    Output PDF path.
#' @param title   Plot title.
#' @export
plot_bam_diagnostics <- function(diag_df,
                                 model = NULL,
                                 path,
                                 title = "Model diagnostics") {
  stopifnot(is.data.frame(diag_df),
            all(c("fitted", "resid_deviance", "resid_pearson") %in% names(diag_df)))

  has_date <- "date_month" %in% names(diag_df)

  # 1. Deviance residuals vs fitted
  p1 <- ggplot(diag_df, aes(x = fitted, y = resid_deviance)) +
    geom_point(alpha = 0.15, size = 0.4) +
    geom_hline(yintercept = 0, color = "grey40") +
    geom_smooth(se = FALSE, color = "#B2182B", linewidth = 0.6) +
    scale_x_log10() +
    labs(x = "Fitted (log)", y = "Deviance residual",
         title = "Residuals vs fitted") +
    theme_project()

  # 2. QQ plot
  p2 <- ggplot(diag_df, aes(sample = resid_deviance)) +
    stat_qq(alpha = 0.2, size = 0.4) +
    stat_qq_line(color = "#B2182B") +
    labs(x = "Theoretical quantiles", y = "Deviance residual quantiles",
         title = "Normal QQ (deviance residuals)") +
    theme_project()

  # 3. Scale-location
  p3 <- ggplot(diag_df, aes(x = fitted, y = sqrt(abs(resid_deviance)))) +
    geom_point(alpha = 0.15, size = 0.4) +
    geom_smooth(se = FALSE, color = "#B2182B", linewidth = 0.6) +
    scale_x_log10() +
    labs(x = "Fitted (log)", y = expression(sqrt("|deviance residual|")),
         title = "Scale-location") +
    theme_project()

  # 4. Histogram
  p4 <- ggplot(diag_df, aes(x = resid_deviance)) +
    geom_histogram(bins = 60, fill = "#2166AC", color = "white", linewidth = 0.2) +
    geom_vline(xintercept = 0, color = "grey40", linetype = "dashed") +
    labs(x = "Deviance residual", y = "Count",
         title = "Residual distribution") +
    theme_project()

  # 5. Residuals over time (mean ± SD per month)
  if (has_date) {
    by_month <- diag_df %>%
      dplyr::group_by(date_month) %>%
      dplyr::summarise(
        mean_r = mean(resid_deviance, na.rm = TRUE),
        sd_r   = sd(resid_deviance,   na.rm = TRUE),
        .groups = "drop"
      )
    p5 <- ggplot(by_month, aes(x = date_month, y = mean_r)) +
      geom_ribbon(aes(ymin = mean_r - sd_r, ymax = mean_r + sd_r),
                  fill = "#2166AC", alpha = 0.2) +
      geom_line(color = "#2166AC", linewidth = 0.5) +
      geom_hline(yintercept = 0, color = "grey40", linetype = "dashed") +
      labs(x = NULL, y = "Mean deviance residual (± SD)",
           title = "Residuals over time") +
      theme_project()
  } else {
    p5 <- patchwork::plot_spacer()
  }

  # 6. Stats panel (text)
  stats_lines <- c(
    sprintf("N obs:            %d", nrow(diag_df)),
    sprintf("Mean fitted:      %.3f", mean(diag_df$fitted, na.rm = TRUE)),
    sprintf("Mean dev resid:   %.4f", mean(diag_df$resid_deviance, na.rm = TRUE)),
    sprintf("SD dev resid:     %.4f", sd(diag_df$resid_deviance, na.rm = TRUE)),
    sprintf("Pearson chisq:    %.1f", sum(diag_df$resid_pearson^2, na.rm = TRUE)),
    sprintf("Sum sq dev resid: %.1f", sum(diag_df$resid_deviance^2, na.rm = TRUE))
  )
  if (!is.null(model)) {
    df_resid <- tryCatch(model$df.residual, error = function(e) NA_real_)
    if (!is.null(df_resid) && !is.na(df_resid) && df_resid > 0) {
      disp <- sum(diag_df$resid_pearson^2, na.rm = TRUE) / df_resid
      stats_lines <- c(stats_lines,
        sprintf("df residual:      %.0f", df_resid),
        sprintf("Dispersion phi:   %.3f", disp))
    }
  }
  p6 <- ggplot() +
    annotate("text", x = 0, y = seq_along(stats_lines),
             label = rev(stats_lines),
             hjust = 0, family = "mono", size = 3.4) +
    xlim(0, 1) + ylim(0.5, length(stats_lines) + 0.5) +
    labs(title = "Fit statistics") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0, face = "bold", size = 11))

  combined <- patchwork::wrap_plots(p1, p2, p3, p4, p5, p6, ncol = 3) +
    patchwork::plot_annotation(title = title)

  ggsave(path, combined, width = 12, height = 8, dpi = 200)
  invisible(path)
}


slim_bam_model <- function(model) {
  # Save attributes (custom ones like conley_vcov are not slot fields)
  attrs <- attributes(model)

  drop_fields <- c(
    "model", "y", "residuals", "fitted.values", "linear.predictors",
    "weights", "prior.weights", "offset", "wt",
    "qrx", "R", "G",
    "z", "w", "working.weights",
    # bam-specific bulk
    "Sl", "Vc", "Ve",
    # discrete=TRUE leftovers
    "dinfo"
  )
  for (f in drop_fields) {
    if (!is.null(model[[f]])) model[[f]] <- NULL
  }

  # The biggest hidden cost in saved bam objects: environments attached to
  # formula / terms / pred.formula / family carry the full fit-time data frame
  # (including cross-basis matrices). Detach them.
  empty_env <- new.env(parent = emptyenv())
  for (slot in c("formula", "pred.formula", "terms", "pterms")) {
    if (!is.null(model[[slot]])) {
      try(environment(model[[slot]]) <- empty_env, silent = TRUE)
    }
  }
  if (!is.null(model$family)) {
    for (fn in names(model$family)) {
      if (is.function(model$family[[fn]])) {
        try(environment(model$family[[fn]]) <- empty_env, silent = TRUE)
      }
    }
  }
  # do.call(bam, list(data = <df>, ...)) embeds the whole data frame (and
  # weights) in model$call, and a formula built inside a function (fit_dlm)
  # drags that function's frame -- data plus the unslimmed model -- along with
  # it. That made the main model 3.5 GB and the fit_dlm-based fits ~21 GB.
  # Nothing downstream re-evaluates the call.
  if (!is.null(model$call)) {
    model$call$data <- NULL
    model$call$weights <- NULL
    if (inherits(model$call$formula, "formula")) {
      environment(model$call$formula) <- empty_env
    }
  }
  # smooth$xt sometimes carries large auxiliary matrices for paraPen smooths
  if (!is.null(model$smooth)) {
    for (i in seq_along(model$smooth)) {
      model$smooth[[i]]$xt <- NULL
    }
  }

  # Restore attributes (slimming above only modifies list contents, but be safe)
  for (a in names(attrs)) {
    if (a %in% c("names", "class", "row.names")) next
    attr(model, a) <- attrs[[a]]
  }

  model
}


#' @param data Data frame with code_municip, state_year, and state_month columns.
#' @return Data frame with factor columns ready for bam().
#' @export
prepare_bam_factors <- function(data) {
  required <- c("code_municip", "state_year", "state_month")
  missing <- setdiff(required, names(data))
  if (length(missing) > 0) {
    stop(
      "Required columns not found: ", paste(missing, collapse = ", "),
      "\nEnsure state_year and state_month interaction columns are created ",
      "before calling prepare_bam_factors()."
    )
  }

  data %>%
    mutate(
      code_municip = factor(code_municip),
      state_year   = factor(state_year),
      state_month  = factor(state_month)
    )
}


# ==============================================================================
# PART 3: FIT DISTRIBUTED LAG MODEL
# ==============================================================================
# Backend selection:
#   - Unpenalized (mode = "unpenalized_ns"): uses fixest::fepois() for speed.
#     Cross-basis terms are ordinary parametric regressors; fixest's concentrated
#     fixed-effects Poisson is much faster than bam() for this case.
#   - Penalized (mode = "penalized_ps"): uses mgcv::bam() with paraPen to
#     estimate the smoothing parameter via fREML. Only bam() supports this.
#
# Both backends produce models with coef() and vcov(), so downstream functions
# (extract_lag_response_bam, etc.) work identically on either.
# ==============================================================================

#' Fit Distributed Lag Model (fixest for unpenalized, bam for penalized)
#'
#' Fits a Poisson model with:
#'   - Cross-basis or penalized-basis variables for PM2.5
#'   - Municipality, state×year, state×month fixed effects
#'   - Population offset
#'
#' Two modes:
#'   - mode = "unpenalized_ns": fits via fixest::fepois() with concentrated
#'     fixed effects (fast, directly comparable to the main fixest pipeline)
#'   - mode = "penalized_ps": fits via mgcv::bam() with paraPen for
#'     REML-penalized smoothness over the lag dimension
#'
#' @param data Data frame with cross-basis variables and factor columns.
#' @param mode Character. Either "unpenalized_ns" or "penalized_ps".
#' @param cb_names Character vector of PM2.5 cross-basis variable names
#'   (required for mode = "unpenalized_ns").
#' @param dl_prefix Character. Name of the matrix column created by
#'   \code{create_penalized_lag_block()} (for mode = "penalized_ps").
#' @param penalty_S Penalty matrix from \code{create_penalized_lag_block()$penalty_S}
#'   (required for mode = "penalized_ps").
#' @param dl_k Integer. Basis dimension from \code{create_penalized_lag_block()$dl_k}
#'   (optional, used for reporting only).
#' @param outcome_var Character. Outcome variable name.
#' @param covar_terms Character vector. Additional parametric covariate names.
#' @param fe_terms Character vector of fixed-effect factor columns to include as
#'   parametric terms. Default municipality + state×year + state×month. Pass
#'   \code{c("code_municip", "state_year_month")} for a saturated
#'   state×year×month time effect.
#' @param cluster_var Character. Variable for clustered SEs (fixest only,
#'   used when conley_cutoff is NULL). Default: "code_municip".
#' @param conley_cutoff Numeric or NULL. If non-NULL, uses Conley spatial
#'   HAC standard errors with this distance cutoff in km. For fixest models,
#'   uses \code{fixest::vcov_conley()}; for bam models, computes a post-hoc
#'   sandwich estimator via \code{vcov_conley_bam()} on the dl_mat block.
#'   The Conley vcov is attached as \code{attr(model, "conley_vcov")}.
#'   Requires latitude and longitude columns in the data. Default: NULL.
#' @param conley_lat Character. Name of the latitude column (default "lat").
#' @param conley_lon Character. Name of the longitude column (default "lon").
#' @param time_var Character or NULL. Name of an integer time variable for
#'   spatio-temporal Conley kernel (bam only). Default: NULL (spatial only).
#' @param time_cutoff Integer. Maximum time distance for the Bartlett temporal
#'   kernel (bam only). Default: 12.
#' @param use_discrete Logical. Use bam() discrete method (penalized mode only,
#'   default TRUE).
#' @param nthreads Integer. Threads for parallel computation (default 4).
#' @param drop_unused Logical. Drop unused factor levels before fitting
#'   (default TRUE, recommended to avoid singularities).
#' @param pop_weights Numeric vector or NULL. If non-NULL, passed as
#'   \code{weights} to \code{bam()} (penalized mode only). Typically
#'   \code{population / mean(population)} for population-weighted regression.
#'   Default: NULL (unweighted).
#' @param verbose Logical.
#'
#' @return Fitted model object (fixest or bam) with metadata attributes.
#'   Downstream functions like \code{extract_lag_response_bam()} work on either.
#' @export
fit_dlm <- function(data,
                    mode = c("unpenalized_ns", "penalized_ps"),
                    cb_names = NULL,
                    dl_prefix = "dl_mat",
                    penalty_S = NULL,
                    dl_k = NULL,
                    outcome_var = "total_cases",
                    covar_terms = character(0),
                    fe_terms = c("code_municip", "state_year", "state_month"),
                    cluster_var = "code_municip",
                    conley_cutoff = NULL,
                    conley_lat = "lat",
                    conley_lon = "lon",
                    time_var = NULL,
                    time_cutoff = 12,
                    use_discrete = TRUE,
                    nthreads = 4,
                    drop_unused = TRUE,
                    pop_weights = NULL,
                    offset_var = "population",
                    family = poisson(link = "log"),
                    lag_basis = NULL,
                    lag_positions = NULL,
                    lag_varnames = NULL,
                    verbose = TRUE) {
  mode <- match.arg(mode)

  # ---------------------------------------------------------------------------
  # Common validation
  # ---------------------------------------------------------------------------
  cov_terms <- covar_terms[nzchar(covar_terms)]

  all_needed <- c(outcome_var, offset_var, fe_terms, cov_terms)

  if (mode == "unpenalized_ns") {
    if (is.null(cb_names) || length(cb_names) == 0) {
      stop("mode='unpenalized_ns' requires cb_names from create_spline_crossbasis().")
    }
    all_needed <- c(all_needed, cb_names)
  } else {
    if (!all(dl_prefix %in% names(data))) {
      stop(
        "mode='penalized_ps' requires matrix columns named '", paste(dl_prefix, collapse = ", "),
        "' created by create_penalized_lag_block()."
      )
    }
    if (is.null(penalty_S)) {
      stop("mode='penalized_ps' requires penalty_S (from create_penalized_lag_block()).")
    }
    all_needed <- c(all_needed, dl_prefix)
  }

  missing_vars <- setdiff(all_needed, names(data))
  if (length(missing_vars) > 0) {
    stop("Variables not found in data: ", paste(missing_vars, collapse = ", "))
  }

  if (drop_unused) {
    for (fe in fe_terms) {
      if (is.factor(data[[fe]])) data[[fe]] <- droplevels(data[[fe]])
    }
  }

  # ---------------------------------------------------------------------------
  # Dispatch to backend
  # ---------------------------------------------------------------------------
  if (mode == "unpenalized_ns") {
    model <- .fit_dlm_fixest(
      data = data, cb_names = cb_names, outcome_var = outcome_var,
      cov_terms = cov_terms, fe_terms = fe_terms,
      cluster_var = cluster_var, conley_cutoff = conley_cutoff,
      conley_lat = conley_lat, conley_lon = conley_lon,
      offset_var = offset_var, verbose = verbose
    )
  } else {
    model <- .fit_dlm_bam(
      data = data, dl_prefix = dl_prefix, penalty_S = penalty_S,
      outcome_var = outcome_var, cov_terms = cov_terms, fe_terms = fe_terms,
      conley_cutoff = conley_cutoff, conley_lat = conley_lat,
      conley_lon = conley_lon, time_var = time_var, time_cutoff = time_cutoff,
      use_discrete = use_discrete, nthreads = nthreads,
      pop_weights = pop_weights, offset_var = offset_var,
      family = family, verbose = verbose
    )
  }

  # ---------------------------------------------------------------------------
  # Common metadata
  # ---------------------------------------------------------------------------
  attr(model, "model_type") <- if (mode == "unpenalized_ns") "fixest_crossbasis" else "bam_penalized_lag"
  attr(model, "fit_date") <- Sys.Date()
  attr(model, "mode") <- mode
  if (mode == "unpenalized_ns") {
    attr(model, "cb_names") <- cb_names
  } else {
    attr(model, "dl_prefix") <- dl_prefix
    attr(model, "dl_k") <- dl_k
    # Store the lag basis and variable names for downstream PAF computation.
    # These are small objects (~200 bytes each) and survive slim_bam_model()
    # because it preserves custom attributes.
    if (!is.null(lag_basis))     attr(model, "lag_basis")     <- lag_basis
    if (!is.null(lag_positions)) attr(model, "lag_positions") <- lag_positions
    if (!is.null(lag_varnames))  attr(model, "lag_varnames")  <- lag_varnames
  }

  model
}


# ---------------------------------------------------------------------------
# Backend: fixest (unpenalized cross-basis)
# ---------------------------------------------------------------------------
.fit_dlm_fixest <- function(data, cb_names, outcome_var, cov_terms, fe_terms,
                            cluster_var, conley_cutoff, conley_lat, conley_lon,
                            offset_var = "population", verbose) {
  lag_rhs <- paste(cb_names, collapse = " + ")
  rhs_parts <- c(lag_rhs, cov_terms,
                 sprintf("offset(log(%s))", offset_var))
  rhs <- paste(rhs_parts[nzchar(rhs_parts)], collapse = " + ")

  fe_spec <- paste(fe_terms, collapse = " + ")
  fml <- as.formula(sprintf("%s ~ %s | %s", outcome_var, rhs, fe_spec))

  # Determine variance-covariance estimator
  use_conley <- !is.null(conley_cutoff)
  if (use_conley) {
    stopifnot(conley_lat %in% names(data), conley_lon %in% names(data))
    vcov_label <- sprintf(
      "Conley spatial (cutoff = %g km, lat = '%s', lon = '%s')",
      conley_cutoff, conley_lat, conley_lon
    )
  } else {
    vcov_label <- paste0("Clustered (", cluster_var, ")")
  }

  if (verbose) {
    cat("Fitting DLM via fixest::fepois()\n")
    cat("  Cross-basis terms:", length(cb_names), "\n")
    cat("  Fixed effects:", fe_spec, "\n")
    cat("  SEs:", vcov_label, "\n")
    cat("  N observations:", nrow(data), "\n\n")
  }

  t0 <- Sys.time()

  # Fit model (with clustered SEs initially; Conley vcov applied post-hoc)
  model <- fixest::fepois(
    fml,
    data  = data,
    vcov  = if (use_conley) "iid" else as.formula(paste0("~", cluster_var)),
    notes = FALSE
  )

  # Apply Conley vcov post-estimation (allows explicit lat/lon column names)
  if (use_conley) {
    model <- summary(
      model,
      vcov = fixest::vcov_conley(
        model,
        lat    = conley_lat,
        lon    = conley_lon,
        cutoff = conley_cutoff
      )
    )
  }

  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  attr(model, "elapsed_min") <- elapsed

  if (verbose) {
    cat(sprintf("✓ Model fitted in %.1f minutes\n", elapsed))
    cat("  N observations:", nobs(model), "\n")
    cat("  Pseudo R²:", sprintf("%.4f", fixest::r2(model, type = "pr2")), "\n\n")
  }

  model
}


# ---------------------------------------------------------------------------
# Backend: bam (penalized lag smooth)
# ---------------------------------------------------------------------------
.fit_dlm_bam <- function(data, dl_prefix, penalty_S, outcome_var, cov_terms,
                         fe_terms, conley_cutoff = NULL, conley_lat = "lat",
                         conley_lon = "lon", time_var = NULL, time_cutoff = 12,
                         use_discrete, nthreads, pop_weights = NULL,
                         offset_var = "population",
                         family = poisson(link = "log"),
                         conley_unconditional = FALSE, verbose) {
  lag_rhs <- paste0("0 + ", paste(dl_prefix, collapse = " + "))
  rhs <- paste(c(lag_rhs, cov_terms, fe_terms), collapse = " + ")

  fml_str <- sprintf("%s ~ %s + offset(log(%s))",
                     outcome_var, rhs, offset_var)
  fml <- as.formula(fml_str)

  if (is.list(penalty_S) && length(dl_prefix) > 1) {
    paraPen <- list()
    for (i in seq_along(dl_prefix)) {
      paraPen[[dl_prefix[i]]] <- list(as.matrix(penalty_S[[i]]))
    }
  } else {
    paraPen <- setNames(list(list(as.matrix(penalty_S))), dl_prefix[1])
  }

  # Determine SE label
  se_label <- if (!is.null(conley_cutoff)) {
    sprintf("Conley spatial (cutoff = %g km)", conley_cutoff)
  } else {
    "bam default (Bayesian posterior)"
  }

  # nb() returns an "extended.family" with iterative theta estimation; bam's
  # discrete path does not support that, so force discrete=FALSE for anything
  # that isn't a plain glm-family Poisson.
  family_label <- family$family
  is_plain_poisson <- inherits(family, "family") &&
                      !inherits(family, "extended.family") &&
                      identical(family_label, "poisson")
  if (!is_plain_poisson && isTRUE(use_discrete)) {
    if (verbose) cat("  Note: forcing discrete=FALSE because family is", family_label, "\n")
    use_discrete <- FALSE
  }

  if (verbose) {
    cat("Fitting DLM via mgcv::bam()\n")
    cat("  Family:", family_label, "\n")
    cat("  Penalized lag block:", dl_prefix, "\n")
    cat(
      "  FE levels — municipality:", nlevels(data$code_municip),
      "| state-year:", nlevels(data$state_year),
      "| state-month:", nlevels(data$state_month), "\n"
    )
    cat("  discrete =", use_discrete, "| nthreads =", nthreads, "\n")
    cat("  Population weights:", if (!is.null(pop_weights)) "YES" else "NO", "\n")
    cat("  SEs:", se_label, "\n")
    cat("  N observations:", nrow(data), "\n\n")
  }

  t0 <- Sys.time()

  bam_args <- list(
    formula = fml,
    data = data,
    family = family,
    method = "fREML",
    discrete = use_discrete,
    nthreads = nthreads,
    drop.unused.levels = TRUE,
    control = gam.control(trace = verbose),
    paraPen = paraPen
  )
  if (!is.null(pop_weights)) bam_args$weights <- pop_weights

  model <- do.call(bam, bam_args)

  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  attr(model, "elapsed_min") <- elapsed

  if (verbose) {
    cat(sprintf("✓ Model fitted in %.1f minutes\n", elapsed))
    cat("  N observations:", nobs(model), "\n")
    cat("  AIC:", round(AIC(model), 1), "\n")
    cat("  Deviance explained:", sprintf("%.1f%%", summary(model)$dev.expl * 100), "\n\n")
  }

  # Post-hoc Conley spatial HAC vcov (replaces Bayesian posterior for CIs)
  if (!is.null(conley_cutoff)) {
    attr(model, "conley_vcov") <- vcov_conley_bam(
      model         = model,
      data          = data,
      cutoff        = conley_cutoff,
      dl_prefix     = dl_prefix,
      lat           = conley_lat,
      lon           = conley_lon,
      time_var      = time_var,
      time_cutoff   = time_cutoff,
      unconditional = conley_unconditional,
      verbose       = verbose
    )
    attr(model, "vcov_type") <- sprintf(
      "Conley spatial HAC (cutoff = %g km)", conley_cutoff
    )
  } else {
    attr(model, "vcov_type") <- "bam default (Bayesian posterior)"
  }

  model
}

# ==============================================================================
# PART 3B: CONLEY SPATIAL HAC FOR BAM MODELS
# ==============================================================================

#' Conley Spatial HAC Variance-Covariance for bam() Models
#'
#' Computes a sandwich-type Conley spatial HAC variance-covariance matrix for
#' the penalized lag block coefficients of a \code{bam()} model. This replaces
#' the default Bayesian posterior covariance (which can be too narrow due to
#' penalty shrinkage) with a heteroskedasticity- and spatial-autocorrelation-
#' consistent estimator.
#'
#' The sandwich estimator is:
#'   V_conley = V_bread * M_meat * V_bread
#' where:
#'   V_bread = vcov(model)[dl_names, dl_names] / scale   (Bayesian posterior
#'             Vp = scale * H^-1, so this is the dl block of the inverse
#'             penalized Hessian; scale = 1 for Poisson / NB)
#'   M_meat  = sum_{a,b} K(d_ab <= cutoff) * s_a * t(s_b), s_a summed by location
#'   score_i = Z_i * w_i * (y_i - mu_i) * mu.eta(eta_i) / V(mu_i)
#'             (= Z_i * (y_i - mu_i) for unweighted Poisson log link)
#'
#' With \code{partial_out = TRUE} (default), Z is the dl design block with all
#' other model terms (fixed effects, covariates, other lag blocks) partialled
#' out by weighted least squares with the fit's working weights (Frisch-Waugh).
#' Then V_conley is exactly the dl block of the full sandwich H^-1 M H^-1. With
#' \code{partial_out = FALSE}, Z is the raw dl block, which ignores the
#' off-diagonal blocks of H^-1 and keeps variation the FEs absorb (e.g. the
#' common seasonal / state-year exposure pattern). That was the estimator used
#' for all results before 2026-11 (see paneldlm commit 364a3c2).
#'
#' Only the dl_mat coefficient block (k columns) is corrected — the full
#' model matrix (including FE columns) is never materialized; FEs are removed
#' by weighted alternating projections.
#'
#' @param model Fitted bam() model from \code{fit_dlm(mode = "penalized_ps")}.
#' @param data Data frame used to fit the model (must contain lat/lon and dl_mat).
#' @param cutoff Numeric. Spatial distance cutoff in km for the kernel.
#'   Observation pairs farther than this are uncorrelated. Default: 150.
#' @param dl_prefix Character. Name of the matrix column in data
#'   (default "dl_mat").
#' @param lat Character. Name of the latitude column (default "lat").
#' @param lon Character. Name of the longitude column (default "lon").
#' @param time_var Character or NULL. If non-NULL, name of an integer time
#'   variable for spatio-temporal kernel. Default: NULL (spatial only).
#' @param time_cutoff Integer. Maximum time distance for temporal kernel
#'   (Bartlett kernel). Only used when time_var is not NULL. Default: 12.
#' @param unconditional Logical. If TRUE, use the Marra & Wood (2012) corrected
#'   posterior covariance \code{Vc} (accounts for smoothing-parameter
#'   uncertainty) as the bread; if FALSE (default), use the conditional
#'   posterior \code{Vp}. Passed through to \code{mgcv::vcov.gam()}.
#'   Not recommended: Vc adds a smoothing-parameter correction that is not
#'   part of the inverse Hessian, so it is not a valid sandwich bread.
#' @param partial_out Logical. TRUE (default) partials all other model terms
#'   out of the dl block before forming scores (exact dl block of the full
#'   sandwich). FALSE reproduces the pre-2026-11 estimator.
#' @param paraPen Ignored; kept so existing calls keep working. Penalized
#'   nuisance blocks (e.g. NO2, O3, penalized climate) are handled through the
#'   fit's own inverse penalized Hessian (Vp), so no penalty matrices are needed.
#' @param fe_tol,fe_max_iter Convergence tolerance (relative) and iteration
#'   cap for the alternating projections that remove the fixed effects.
#' @param verbose Logical. Print progress and SE comparison.
#'
#' @return A k x k variance-covariance matrix with attributes:
#'   \code{vcov_type}, \code{cutoff_km}, \code{dl_names}, \code{bread_type},
#'   \code{partial_out}.
#' @export
vcov_conley_bam <- function(model,
                            data,
                            cutoff = 150,
                            dl_prefix = "dl_mat",
                            lat = "lat",
                            lon = "lon",
                            time_var = NULL,
                            time_cutoff = 12,
                            unconditional = FALSE,
                            partial_out = TRUE,
                            paraPen = NULL,
                            fe_tol = 1e-8,
                            fe_max_iter = 5000,
                            verbose = TRUE) {
  # -------------------------------------------------------------------------
  # (a) Find dl_mat coefficient names
  #
  # Caveat: grep("^p", ...) matches by start-anchored substring. If any two
  # entries of dl_prefix share a common prefix string (e.g. "dl_pm_cerrado"
  # and "dl_pm_cerrado_sul"), the longer-named block's coefficients will be
  # double-matched, producing a singular X_dl and wrong off-diagonal blocks
  # in the joint sandwich. The stopifnot() below catches that at runtime;
  # callers building dl_prefix from machine-generated names should ensure
  # uniqueness up to start-anchored substring.
  # -------------------------------------------------------------------------
  dl_names <- unlist(lapply(dl_prefix, function(p) {
    grep(paste0("^", p), names(coef(model)), value = TRUE)
  }))
  if (length(dl_names) == 0) {
    stop("No coefficients matching prefix(es) '", paste(dl_prefix, collapse = ", "), "' found in model.")
  }
  if (anyDuplicated(dl_names)) {
    stop("Duplicate coefficient names matched by dl_prefix(es) ",
         "'", paste(dl_prefix, collapse = ", "), "'. ",
         "One prefix is a start-anchored substring of another. ",
         "Rename to disambiguate.")
  }
  k <- length(dl_names)

  # -------------------------------------------------------------------------
  # (b) Get bread: V_bread = vcov(model)[dl_block]  (Bayesian posterior)
  #
  # For bam() with paraPen, vcov(model) returns the well-conditioned Bayesian
  # posterior covariance. vcov(model, freq=TRUE) returns a penalized Hessian
  # inverse that is near-singular for penalized terms, producing an unstable
  # sandwich. We use the Bayesian posterior as the bread.
  #
  # If unconditional = TRUE, mgcv returns the Marra & Wood (2012) corrected
  # posterior Vc, which adds the variance contribution from smoothing-parameter
  # uncertainty. Default FALSE preserves the conditional Vp.
  #
  # Vp = scale * H^-1 while the scores carry no scale, so the bread is
  # Vp / scale (scale = 1 for Poisson and NB; only quasi families change).
  # partial_out = FALSE keeps the legacy unscaled Vp.
  # -------------------------------------------------------------------------
  # The corrected estimator always uses Vp: Vc adds a smoothing-parameter
  # correction that is not part of the inverse Hessian, so it is not a valid
  # bread (paneldlm 4ea78af). unconditional = TRUE is honoured only on the
  # legacy path (partial_out = FALSE), to reproduce old runs.
  if (unconditional && partial_out) {
    warning("vcov_conley_bam(unconditional = TRUE) is ignored with ",
            "partial_out = TRUE: the Conley bread is Vp (Vc is not the ",
            "inverse Hessian).", call. = FALSE)
    unconditional <- FALSE
  }
  bread_scale <- if (partial_out) (model$sig2 %||% 1) else 1
  V_bread <- vcov(model, unconditional = unconditional)[dl_names, dl_names, drop = FALSE] /
    bread_scale

  # -------------------------------------------------------------------------
  # (c) Extract X_dl from the MODEL FRAME (not the original data)
  #
  # bam() may drop rows (NAs, unused factor levels), so model$y can have
  # fewer elements than nrow(data). We must use the same rows throughout.
  # -------------------------------------------------------------------------
  # Map model-frame rows to rows of `data` by row name, not by position:
  # as.integer(rownames()) silently picks the wrong rows when `data` was
  # subset or re-ordered after the fit, or had its row names reset.
  used_rows <- match(rownames(model$model), rownames(data))
  if (anyNA(used_rows)) {
    stop("vcov_conley_bam: ", sum(is.na(used_rows)), " model-frame rows have ",
         "no matching row name in `data`. Pass the exact data frame given to ",
         "bam()/gam(), without subsetting or resetting its row names.",
         call. = FALSE)
  }
  X_dl <- do.call(cbind, lapply(dl_prefix, function(p) as.matrix(model$model[[p]]))) # n_used x k
  stopifnot(ncol(X_dl) == k, ncol(X_dl) == length(unique(dl_names)))
  N <- nrow(X_dl)
  stopifnot(N == length(model$y))

  if (verbose) {
    cat(sprintf("  Rows used by model: %d (of %d in data)\n", N, nrow(data)))
  }

  # -------------------------------------------------------------------------
  # (d) Score factor per row. Legacy: raw residual y - mu (the Poisson score
  # only when unweighted). Default: the GLM score factor
  # w_prior * (y - mu) * mu.eta(eta) / V(mu), correct for prior weights
  # (USE_POP_WEIGHTS) and for NB.
  # -------------------------------------------------------------------------
  score_factor <- if (partial_out) {
    .conley_glm_score_factor(model)
  } else {
    residuals(model, type = "response")
  }

  # -------------------------------------------------------------------------
  # (e) Partial the other model terms out of X_dl (Frisch-Waugh), then
  # score matrix S_mat = Z * score_factor (N x k, row-wise multiply)
  # -------------------------------------------------------------------------
  # If the partial-out cannot be done (unsupported term such as a formula
  # interaction or an s() smooth), fall
  # back to the legacy estimator with a loud warning instead of stopping: the
  # run scripts compute Conley before saving the fit, so an error here would
  # throw away a multi-hour fit. The result is flagged via attr "partial_out".
  partial_out_error <- NULL
  if (partial_out) {
    t_po <- Sys.time()
    Z_po <- tryCatch(
      .conley_partial_out(model, X_dl, dl_prefix, paraPen,
                          tol = fe_tol, max_iter = fe_max_iter,
                          verbose = verbose),
      error = function(e) e
    )
    if (inherits(Z_po, "error")) {
      partial_out_error <- conditionMessage(Z_po)
      warning("vcov_conley_bam: partial-out FAILED, falling back to the ",
              "LEGACY Conley estimator (raw dl columns). Reason: ",
              partial_out_error, call. = FALSE)
      partial_out <- FALSE
      V_bread <- V_bread * bread_scale
      score_factor <- residuals(model, type = "response")
    } else {
      X_dl <- Z_po
      if (verbose) {
        cat(sprintf("  Partialled out other terms from dl block (%.1f s)\n",
                    as.numeric(difftime(Sys.time(), t_po, units = "secs"))))
      }
    }
    rm(Z_po)
  }
  S_mat <- X_dl * score_factor # element-wise: each row scaled by its score factor

  # -------------------------------------------------------------------------
  # (f) Compute Conley meat — aggregated by unique location
  #
  # Panel data has N observations but only M unique (lat, lon) locations
  # (M << N, typically ~5000 municipalities observed over ~100+ months).
  # Instead of the O(N²) pairwise approach, we:
  #   1. Aggregate score vectors by unique location: S_loc[m,] = sum_{i in m} S_mat[i,]
  #   2. Compute an M×M spatial kernel matrix
  #   3. Accumulate meat as: M_meat = t(S_loc) %*% K_loc %*% S_loc
  # This reduces the distance computation from O(N²) to O(M²).
  # -------------------------------------------------------------------------
  lat_vals <- data[[lat]][used_rows]
  lon_vals <- data[[lon]][used_rows]
  # Missing coordinates would all collapse into one "NA_NA" location and
  # silently enter the meat as a single giant cluster.
  if (anyNA(lat_vals) || anyNA(lon_vals)) {
    stop("vcov_conley_bam: ", sum(is.na(lat_vals) | is.na(lon_vals)),
         " rows used by the model have missing '", lat, "'/'", lon, "'.",
         call. = FALSE)
  }

  # Create location key and find unique locations
  loc_key <- paste(lat_vals, lon_vals, sep = "_")
  ulocs <- unique(data.frame(
    lat = lat_vals, lon = lon_vals, key = loc_key,
    stringsAsFactors = FALSE
  ))
  M <- nrow(ulocs)

  # Map each observation to its unique location index
  loc_idx <- match(loc_key, ulocs$key)

  # Aggregate scores by location: S_loc (M x k)
  S_loc <- matrix(0, M, k)
  for (m in seq_len(M)) {
    rows_m <- which(loc_idx == m)
    S_loc[m, ] <- colSums(S_mat[rows_m, , drop = FALSE])
  }

  # Convert unique locations to radians
  lat_rad <- ulocs$lat * pi / 180
  lon_rad <- ulocs$lon * pi / 180

  if (verbose) {
    cat("Computing Conley spatial HAC vcov\n")
    cat(sprintf("  Spatial cutoff: %g km | Kernel: uniform\n", cutoff))
    cat(sprintf(
      "  N observations: %d | M unique locations: %d | dl_mat block: %d coefficients\n",
      N, M, k
    ))
    cat(sprintf(
      "  Speed-up: computing %s distances instead of %s (%.0fx reduction)\n",
      format(as.numeric(M) * (M - 1) / 2, big.mark = ","),
      format(as.numeric(N) * (N - 1) / 2, big.mark = ","),
      (as.numeric(N)^2) / (as.numeric(M)^2)
    ))
  }

  # Compute M×M spatial kernel using vectorized haversine
  # Process in chunks to avoid materializing huge intermediate matrices
  K_loc <- matrix(0, M, M)
  chunk_size <- min(2000, M)
  n_chunks <- ceiling(M / chunk_size)

  for (ch in seq_len(n_chunks)) {
    i_start <- (ch - 1) * chunk_size + 1
    i_end <- min(ch * chunk_size, M)
    rows_i <- i_start:i_end

    # Latitude pre-filter: max possible distance from lat difference alone
    # 1 degree latitude ≈ 111 km, so if |dlat| > cutoff/111, skip
    lat_threshold <- cutoff / 111.0

    for (j in seq_len(M)) {
      # Quick latitude pre-filter (vectorized over chunk)
      dlat_deg <- abs(ulocs$lat[rows_i] - ulocs$lat[j])
      candidates <- which(dlat_deg <= lat_threshold)
      if (length(candidates) == 0) next

      # Haversine only for candidates
      ci <- rows_i[candidates]
      dlat <- lat_rad[j] - lat_rad[ci]
      dlon <- lon_rad[j] - lon_rad[ci]
      a <- sin(dlat / 2)^2 + cos(lat_rad[ci]) * cos(lat_rad[j]) * sin(dlon / 2)^2
      d <- 6371 * 2 * asin(pmin(sqrt(a), 1))
      within <- d <= cutoff
      K_loc[ci[within], j] <- 1
    }

    if (verbose && (ch %% 5 == 0 || ch == n_chunks)) {
      cat(sprintf("    location chunk %d/%d done\n", ch, n_chunks))
    }
  }

  # Force symmetry (should already be, but numerical safety)
  K_loc <- pmax(K_loc, t(K_loc))

  # Meat: t(S_loc) %*% K_loc %*% S_loc  (k×M %*% M×M %*% M×k = k×k)
  M_meat <- t(S_loc) %*% K_loc %*% S_loc

  # -------------------------------------------------------------------------
  # (g) Sandwich: V_conley = V_bread %*% M_meat %*% V_bread, force symmetry
  # -------------------------------------------------------------------------
  V_conley <- V_bread %*% M_meat %*% V_bread
  V_conley <- (V_conley + t(V_conley)) / 2 # force symmetry

  # Enforce positive semi-definiteness by clamping negative eigenvalues
  eig <- eigen(V_conley, symmetric = TRUE)
  if (any(eig$values < 0)) {
    n_neg <- sum(eig$values < 0)
    if (verbose) {
      cat(sprintf(
        "  Note: clamping %d/%d negative eigenvalues to zero for PSD enforcement\n",
        n_neg, k
      ))
    }
    eig$values <- pmax(eig$values, 0)
    # Use diag(..., nrow = k) so a length-1 eigenvalue vector produces a
    # 1x1 matrix (default diag() interprets a length-1 numeric as a size).
    V_conley <- eig$vectors %*% diag(eig$values, nrow = length(eig$values)) %*% t(eig$vectors)
    V_conley <- (V_conley + t(V_conley)) / 2
  }

  # -------------------------------------------------------------------------
  # (h) Attach attributes
  # -------------------------------------------------------------------------
  attr(V_conley, "vcov_type") <- sprintf("Conley spatial HAC (cutoff = %g km)", cutoff)
  attr(V_conley, "cutoff_km") <- cutoff
  attr(V_conley, "dl_names") <- dl_names
  attr(V_conley, "bread_type") <- if (unconditional) {
    "Bayesian posterior (unconditional, Vc)"
  } else {
    "Bayesian posterior (conditional, Vp)"
  }
  attr(V_conley, "unconditional") <- unconditional
  attr(V_conley, "partial_out") <- partial_out
  attr(V_conley, "partial_out_error") <- partial_out_error
  rownames(V_conley) <- dl_names
  colnames(V_conley) <- dl_names

  # -------------------------------------------------------------------------
  # (i) Print SE comparison (Bayesian posterior vs Conley)
  # -------------------------------------------------------------------------
  if (verbose) {
    se_bayesian <- sqrt(diag(vcov(model, unconditional = unconditional)[dl_names, dl_names, drop = FALSE]))
    se_conley <- sqrt(diag(V_conley))
    cat(sprintf("\n  SE comparison (dl_mat block, %d coefficients):\n", k))
    cat(sprintf(
      "    Bayesian posterior (%s): range [%.6f, %.6f]\n",
      if (unconditional) "unconditional Vc" else "conditional Vp",
      min(se_bayesian), max(se_bayesian)
    ))
    cat(sprintf(
      "    Conley spatial:    range [%.6f, %.6f]\n",
      min(se_conley), max(se_conley)
    ))
    cat(sprintf(
      "    Ratio (Conley/Bayesian): range [%.2f, %.2f]\n",
      min(se_conley / se_bayesian), max(se_conley / se_bayesian)
    ))
    cat("✓ Conley spatial HAC vcov computed\n\n")
  }

  V_conley
}


# ------------------------------------------------------------------------------
# Internal helpers for vcov_conley_bam() (ported from paneldlm R/conley.R,
# commits 364a3c2 and 4ea78af)
# ------------------------------------------------------------------------------

# GLM score factor w_prior * (y - mu) * mu.eta(eta) / V(mu); for an unweighted
# Poisson log-link fit this is y - mu.
.conley_glm_score_factor <- function(model) {
  fam <- model$family
  if (!is.function(fam$variance) || !is.function(fam$mu.eta)) {
    stop("Conley SEs need a family with variance() and mu.eta() functions.",
         call. = FALSE)
  }
  w <- model$prior.weights %||% rep(1, length(model$y))
  mu <- model$fitted.values
  w * (model$y - mu) * fam$mu.eta(model$linear.predictors) / fam$variance(mu)
}

# Cache for the FE-demeaned non-FE columns of the last fit (see
# .conley_nonfe_parts()).
.conley_cache <- new.env(parent = emptyenv())

# Split the model's parametric terms into fixed-effect factors (absorbed by
# weighted alternating projections) and non-FE numeric / matrix columns, with
# the coefficient names of the latter (dl block first). Stops on terms it
# cannot map to model-frame columns (formula interactions, transformations,
# s()/te() smooths); vcov_conley_bam() then falls back to the legacy estimator.
.conley_design_parts <- function(model, dl_prefix) {
  if (length(model$smooth) > 0) {
    stop("Conley partial-out does not support s()/te() smooth terms; ",
         "only parametric and paraPen terms.", call. = FALSE)
  }
  mf <- model$model
  tt <- stats::terms(model)
  labels <- attr(tt, "term.labels")
  bad <- setdiff(labels, names(mf))
  if (length(bad) > 0) {
    stop("Conley partial-out cannot map these terms to model-frame columns ",
         "(interactions / transformations?): ", paste(bad, collapse = ", "),
         ". Pre-compute them as columns, or use partial_out = FALSE.",
         call. = FALSE)
  }
  n <- nrow(mf)
  cn <- names(stats::coef(model))
  groups <- list()
  cols <- list()
  col_names <- character()
  for (nm in c(dl_prefix, setdiff(labels, dl_prefix))) {
    v <- mf[[nm]]
    if (is.factor(v) || is.character(v)) {
      groups[[nm]] <- as.integer(droplevels(as.factor(v)))
      next
    }
    if (is.logical(v)) {
      cols[[nm]] <- matrix(as.numeric(v), nrow = n)
      col_names <- c(col_names, paste0(nm, "TRUE"))
    } else if (is.matrix(v)) {
      cols[[nm]] <- matrix(as.numeric(v), nrow = n)
      # mgcv names matrix-term coefficients by the matrix's column names when it
      # has them (a dlnm crossbasis: "cb_pm25v1.l1"), else by position.
      nm_cols <- paste0(nm, seq_len(ncol(v)))
      if (!is.null(colnames(v)) && all(paste0(nm, colnames(v)) %in% cn)) {
        nm_cols <- paste0(nm, colnames(v))
      }
      col_names <- c(col_names, nm_cols)
    } else {
      cols[[nm]] <- matrix(as.numeric(v), nrow = n)
      col_names <- c(col_names, nm)
    }
  }
  if (attr(tt, "intercept") == 1) {
    if (length(groups) == 0) groups <- list(intercept = rep(1L, n))
  }
  miss <- setdiff(col_names, cn)
  if (length(miss) > 0) {
    stop("Conley partial-out: coefficient names not found for model-frame ",
         "columns: ", paste(head(miss, 5), collapse = ", "), call. = FALSE)
  }
  list(groups = groups, X = do.call(cbind, cols), names = col_names,
       w = as.numeric(model$weights))
}

# FE-demeaned non-FE columns and the matching block of the inverse penalized
# Hessian, Vp / scale. Because the FEs are unpenalized, this block equals the
# inverse of the FE-eliminated penalized Hessian (Schur complement), so no
# penalty matrices are needed: they are already inside Vp.
.conley_nonfe_parts <- function(model, dl_prefix, tol, max_iter, verbose) {
  dp <- .conley_design_parts(model, dl_prefix)
  if (verbose) {
    cat(sprintf("  Partial-out: %d FE factor(s) [%s], %d non-FE column(s)\n",
                length(dp$groups), paste(names(dp$groups), collapse = ", "),
                ncol(dp$X)))
  }
  # The FE demeaning is the slow step (minutes on the national panel) and is
  # the same for every call on one fit (cutoff sweeps, one call per exposure
  # block), so the last result is cached, keyed on the fit and the tolerance.
  # Only the column order (dl block first) differs between calls.
  key <- paste(length(model$y), sprintf("%.15g", sum(model$fitted.values)),
               sprintf("%.15g", sum(stats::coef(model), na.rm = TRUE)), tol,
               paste(sort(dp$names), collapse = ","))
  if (identical(.conley_cache$key, key)) {
    Xt <- .conley_cache$Xt[, match(dp$names, .conley_cache$names), drop = FALSE]
    if (verbose) cat("  (FE demeaning reused from the previous call on this fit)\n")
  } else {
    Xt <- if (length(dp$groups) > 0) {
      .conley_weighted_demean(dp$X, dp$groups, dp$w, tol, max_iter)
    } else {
      dp$X
    }
    .conley_cache$key <- key
    .conley_cache$Xt <- Xt
    .conley_cache$names <- dp$names
  }
  scale <- model$sig2 %||% 1
  Vnn <- stats::vcov(model)[dp$names, dp$names, drop = FALSE] / scale
  list(Xt = Xt, Vnn = Vnn, names = dp$names, groups = dp$groups, w = dp$w)
}

# Exposure (dl) block with every other model term partialled out by the fit's
# weighted penalized projection (Frisch-Waugh), on the model-frame rows:
#   Z = Xt_dl - Xt_C Gamma,  Gamma = (C'WC + S_C)^-1 C'W X_dl (FE-demeaned).
# Computed from Vp: with B = [Vnn]_{dl, .} and A = [Vnn]_{dl, dl},
# Xt B' = Z A, so Z = Xt B' A^-1. bread_dl %*% meat(Z) %*% bread_dl is then
# exactly the dl block of the full sandwich H^-1 M H^-1. Penalized nuisance
# blocks (NO2, O3, penalized climate, ...) are handled without their penalty
# matrices. `X_dl` and `paraPen` are kept for backward compatibility; the dl
# columns are taken from the model frame.
.conley_partial_out <- function(model, X_dl, dl_prefix, paraPen = NULL,
                                tol = 1e-8, max_iter = 5000, verbose = TRUE) {
  np <- .conley_nonfe_parts(model, dl_prefix, tol, max_iter, verbose)
  k <- ncol(X_dl)
  dl_idx <- seq_len(k)
  B <- np$Vnn[dl_idx, , drop = FALSE]
  A <- np$Vnn[dl_idx, dl_idx, drop = FALSE]
  Z <- np$Xt %*% t(B) %*% solve(A)
  dimnames(Z) <- NULL
  Z
}

# M_V V: residualize arbitrary columns V (model-frame rows) on ALL model terms
# (FEs, covariates and every penalized block, exposure included) with the
# fit's weighted penalized projection. Used by C-SCPC.
.conley_residualize <- function(model, V, dl_prefix, tol = 1e-8, max_iter = 5000,
                                verbose = FALSE) {
  np <- .conley_nonfe_parts(model, dl_prefix, tol, max_iter, verbose)
  Vt <- if (length(np$groups) > 0) {
    .conley_weighted_demean(as.matrix(V), np$groups, np$w, tol, max_iter)
  } else {
    as.matrix(V)
  }
  Vt - np$Xt %*% (np$Vnn %*% crossprod(np$Xt, np$w * Vt))
}

# Weighted residuals of the columns of X after projecting onto the dummy spans
# of all factors in `groups` (integer codes): repeatedly subtract weighted
# group means until the largest step is below tol * max|X|.
.conley_weighted_demean <- function(X, groups, w, tol, max_iter) {
  wsum <- lapply(groups, function(g) as.numeric(rowsum(w, g, reorder = TRUE)))
  scale <- max(abs(X), 1)
  for (it in seq_len(max_iter)) {
    change <- 0
    for (j in seq_along(groups)) {
      m <- rowsum(w * X, groups[[j]], reorder = TRUE) / pmax(wsum[[j]], 1e-300)
      step <- m[groups[[j]], , drop = FALSE]
      X <- X - step
      change <- max(change, abs(step))
    }
    # One factor is an exact projection after one pass.
    if (length(groups) == 1 || change <= tol * scale) return(X)
  }
  warning("Partialling out the fixed effects for Conley SEs did not converge ",
          "in ", max_iter, " iterations.", call. = FALSE)
  X
}



# ==============================================================================
# PART 4: EXTRACT LAG-RESPONSE CURVE
# ==============================================================================

#' Extract Lag-Response Curve from Cross-Basis Model
#'
#' Recovers lag-specific effects beta(l) = B(l,.) %*% gamma from fitted
#' cross-basis coefficients, with delta-method CIs.
#'
#' Works identically for fixest and bam models — only needs coef() and vcov().
#'
#' @param model Fitted model (bam or fixest)
#' @param lag_basis Spline basis matrix B (from create_spline_crossbasis)
#' @param cb_names Character vector of cross-basis variable names
#' @param lag_positions Integer vector of lag months
#' @param ci_level Confidence level (default 0.95)
#' @param scale_per Scale for interpretation (e.g., 10 = per 10 µg/m³)
#' @param vcov_override Optional vcov matrix to use instead of the model's
#'   default vcov. Typically the Conley spatial HAC matrix from
#'   \code{attr(model, "conley_vcov")}. Default: NULL (uses vcov(model)).
#'
#' @return Data frame with lag-specific effects. Cumulative effect as attribute.
#'   Includes \code{attr(result, "vcov_type")} indicating the vcov source.
#' @export
extract_lag_response_bam <- function(model,
                                     lag_basis,
                                     cb_names = NULL,
                                     dl_prefix = "dl_mat",
                                     lag_positions = NULL,
                                     ci_level = 0.95,
                                     scale_per = 1,
                                     vcov_override = NULL) {
  coef_all <- coef(model)
  # Use externally-provided vcov (e.g. Conley spatial HAC) if supplied;
  # otherwise fall back to the model's default vcov.
  if (!is.null(vcov_override)) {
    vcov_all <- vcov_override
  } else {
    vcov_all <- vcov(model)
  }

  # Two supported cases:
  #   (a) Unpenalized cross-basis: cb_names provided
  #   (b) Penalized lag block: coefficients are the dl_mat columns; cb_names can be NULL
  if (!is.null(cb_names) && length(cb_names) > 0) {
    missing <- setdiff(cb_names, names(coef_all))
    if (length(missing) > 0) {
      stop("Cross-basis variables not found in model: ", paste(missing, collapse = ", "))
    }
    gamma_names <- cb_names
  } else {
    gamma_names <- grep(paste0("^", dl_prefix), names(coef_all), value = TRUE)
    if (length(gamma_names) == 0) {
      stop("No lag-basis coefficients found. Provide cb_names (unpenalized) or ensure model has a matrix term named '", dl_prefix, "'.")
    }
  }

  gamma <- coef_all[gamma_names]
  V_gamma <- vcov_all[gamma_names, gamma_names, drop = FALSE]

  B <- lag_basis
  n_lags <- nrow(B)
  K <- ncol(B)
  stopifnot(length(gamma) == K)

  beta <- as.vector(B %*% gamma) * scale_per
  B_scaled <- B * scale_per
  se <- sqrt(rowSums((B_scaled %*% V_gamma) * B_scaled))

  z <- qnorm(1 - (1 - ci_level) / 2)
  if (is.null(lag_positions)) lag_positions <- seq_len(n_lags)

  result <- data.frame(
    lag              = lag_positions,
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

  # Cumulative effect
  w_cum <- colSums(B_scaled)
  beta_cum <- sum(w_cum * gamma)
  se_cum <- sqrt(as.numeric(t(w_cum) %*% V_gamma %*% w_cum))

  attr(result, "cumulative") <- data.frame(
    beta             = beta_cum,
    se               = se_cum,
    rr               = exp(beta_cum),
    rr_lower         = exp(beta_cum - z * se_cum),
    rr_upper         = exp(beta_cum + z * se_cum),
    pct_change       = (exp(beta_cum) - 1) * 100,
    pct_change_lower = (exp(beta_cum - z * se_cum) - 1) * 100,
    pct_change_upper = (exp(beta_cum + z * se_cum) - 1) * 100
  )

  attr(result, "ci_level") <- ci_level
  attr(result, "scale_per") <- scale_per
  attr(result, "lag_basis") <- B
  attr(result, "gamma") <- gamma
  attr(result, "V_gamma") <- V_gamma
  attr(result, "vcov_type") <- attr(vcov_override, "vcov_type") %||%
    "bam default (Bayesian posterior)"

  result
}


#' Compute geometric-mean per-month (average) effect from a cumulative summary.
#'
#' Given the "cumulative" attribute produced by \code{extract_lag_response_bam()}
#' and the number of lags summed into it, returns a one-row data.frame with the
#' per-month average effect on the RR / percent-change scale. The geometric mean
#' is used because the cumulative RR is the product of per-lag RRs, so the
#' "average" per-lag RR is the n-th root of the cumulative RR (not the
#' arithmetic mean of the per-lag pct_changes).
#'
#' @param cum Cumulative data.frame from \code{attr(lag_curve, "cumulative")}.
#' @param n_lags Number of lags summed into the cumulative (e.g., MAX_LAG - MIN_LAG + 1).
#' @return Single-row data.frame with rr, rr_lower, rr_upper, pct_change,
#'   pct_change_lower, pct_change_upper columns.
#' @export
avg_from_cumulative <- function(cum, n_lags) {
  data.frame(
    rr               = cum$rr^(1 / n_lags),
    rr_lower         = cum$rr_lower^(1 / n_lags),
    rr_upper         = cum$rr_upper^(1 / n_lags),
    pct_change       = (cum$rr^(1 / n_lags) - 1) * 100,
    pct_change_lower = (cum$rr_lower^(1 / n_lags) - 1) * 100,
    pct_change_upper = (cum$rr_upper^(1 / n_lags) - 1) * 100
  )
}


# ==============================================================================
# PART 5: PLOT LAG-RESPONSE CURVE
# ==============================================================================

#' Plot Lag-Response Curve
#'
#' @param lag_data Output from extract_lag_response()
#' @param show_cumulative Annotate with cumulative effect
#' @param show_null Show null reference line
#' @param y_scale "pct_change", "rr", or "beta"
#' @param color Curve color
#' @param xlab,ylab,title,subtitle Plot labels
#'
#' @return ggplot object
#' @export
plot_lag_response_bam <- function(lag_data,
                                  show_cumulative = FALSE,
                                  show_null = TRUE,
                                  y_scale = c("pct_change", "rr", "beta"),
                                  color = "#2166AC",
                                  xlab = "Lag (months)",
                                  ylab = NULL,
                                  title = "Lag-Response Curve: PM2.5 and TB Incidence",
                                  subtitle = NULL) {
  y_scale <- match.arg(y_scale)

  y_col <- switch(y_scale,
    pct_change = "pct_change",
    rr = "rr",
    beta = "beta"
  )
  y_lower <- switch(y_scale,
    pct_change = "pct_change_lower",
    rr = "rr_lower",
    beta = "beta_lower"
  )
  y_upper <- switch(y_scale,
    pct_change = "pct_change_upper",
    rr = "rr_upper",
    beta = "beta_upper"
  )
  null_val <- switch(y_scale,
    pct_change = 0,
    rr = 1,
    beta = 0
  )

  if (is.null(ylab)) {
    scale_per <- attr(lag_data, "scale_per")
    scale_lab <- if (!is.null(scale_per) && scale_per != 1) {
      sprintf(" per %g µg/m³", scale_per)
    } else {
      " per 1 µg/m³"
    }
    ylab <- switch(y_scale,
      pct_change = paste0("% change in TB incidence", scale_lab),
      rr         = paste0("Rate Ratio", scale_lab),
      beta       = paste0("Log Rate Ratio", scale_lab)
    )
  }

  if (is.null(subtitle)) {
    ci_level <- attr(lag_data, "ci_level")
    cum <- attr(lag_data, "cumulative")
    n_lags <- nrow(lag_data)
    scale_per <- attr(lag_data, "scale_per")
    scale_lab <- if (!is.null(scale_per) && scale_per != 1) scale_per else 1
    # Geometric mean of per-lag effects: (1 + cum/100)^(1/n) - 1, in %.
    # This accounts for the nonlinearity of exp() — the cumulative RR is the
    # product of per-lag RRs, so the "average" per-lag RR is the geometric
    # (not arithmetic) mean. For the CI bounds, apply the same transform.
    avg_pct <- (cum$rr^(1 / n_lags) - 1) * 100
    avg_lo  <- (cum$rr_lower^(1 / n_lags) - 1) * 100
    avg_hi  <- (cum$rr_upper^(1 / n_lags) - 1) * 100
    subtitle <- sprintf(
      paste0(
        "%d%% CI | Avg monthly effect: %.2f%% [%.2f%%, %.2f%%]\n",
        "Cumulative (sum over %d months per +%g high-exposure days): %.2f%% [%.2f%%, %.2f%%]"
      ),
      round(ci_level * 100),
      avg_pct, avg_lo, avg_hi,
      n_lags, scale_lab,
      cum$pct_change, cum$pct_change_lower, cum$pct_change_upper
    )
  }

  p <- ggplot(lag_data, aes(x = lag))

  if (show_null) {
    p <- p + geom_hline(yintercept = null_val, linetype = "dashed", color = "gray50")
  }

  p <- p +
    geom_ribbon(aes(ymin = .data[[y_lower]], ymax = .data[[y_upper]]),
      fill = color, alpha = 0.25
    ) +
    geom_line(aes(y = .data[[y_col]]), color = color, linewidth = 1.1) +
    geom_point(aes(y = .data[[y_col]]), color = color, size = 2)

  if (show_cumulative) {
    cum <- attr(lag_data, "cumulative")
    cum_text <- sprintf(
      "Cumulative: %.2f%%\n[%.2f%%, %.2f%%]",
      cum$pct_change, cum$pct_change_lower, cum$pct_change_upper
    )
    y_range <- range(c(lag_data[[y_lower]], lag_data[[y_upper]]), na.rm = TRUE)
    y_pos <- y_range[2] - diff(y_range) * 0.1
    p <- p + annotate("text",
      x = max(lag_data$lag) * 0.75,
      y = y_pos,
      label = cum_text, hjust = 0, vjust = 1,
      size = 3.5, color = "gray30", fontface = "italic"
    )
  }

  p +
    scale_x_continuous(breaks = lag_data$lag) +
    labs(x = xlab, y = ylab, title = title, subtitle = subtitle) +
    theme_project(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(color = "gray40", size = 10)
    )
}


# ==============================================================================
# PART 5b: CLIMATE LAG-RESPONSE EXTRACTION + PLOTTING HELPER
# ==============================================================================

#' Extract and plot temperature + precipitation lag-response from a fitted DLM
#'
#' Convenience wrapper that extracts lag-response curves for the temperature
#' and precipitation cross-basis blocks from a fitted bam/gam model, saves the
#' underlying data as RDS files, and produces a side-by-side ggplot panel.
#'
#' Reuses Conley HAC vcov stored on the model (if any), matching how the
#' pollutant lag-response is computed in the same scripts.
#'
#' @param model A fitted bam/gam model containing temp + precip cross-basis
#'   coefficients (named per `cb_temp$cb_names` / `cb_precip$cb_names`).
#' @param cb_temp Return list from `create_spline_crossbasis()` for temperature.
#' @param cb_precip Return list from `create_spline_crossbasis()` for precipitation.
#' @param scale_per_temp Numeric. Display scale for temperature (e.g., 5 for "per +5 C").
#' @param scale_per_precip Numeric. Display scale for precipitation (e.g., 10 for "per +10 mm").
#' @param stage_label Character. Stage tag for plot title (e.g., "B", "C", "interaction").
#' @param title_suffix Character. Optional suffix appended to the panel title.
#' @param results_dir Character. Directory to write RDS files.
#' @param plots_dir Character. Directory to write the combined PDF.
#' @param file_suffix Character. Filename stem (e.g., "stageB", "pediatric_0_14").
#' @param ci_level Numeric. Confidence level for the lag-response intervals.
#' @param verbose Logical. Print progress messages.
#'
#' @return Invisibly: a list with `lag_curve_temp`, `lag_curve_precip`, and `plot`.
#' @export
extract_and_plot_climate_lag_response <- function(model,
                                                  cb_temp,
                                                  cb_precip,
                                                  scale_per_temp = 5,
                                                  scale_per_precip = 10,
                                                  stage_label = "B",
                                                  title_suffix = "",
                                                  results_dir,
                                                  plots_dir,
                                                  file_suffix = "stageB",
                                                  ci_level = 0.95,
                                                  verbose = TRUE) {
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("Package 'patchwork' is required for combined climate lag-response plots.")
  }

  # NOTE: We do NOT pass Conley HAC vcov here. The Conley vcov stored on the
  # model is computed only for the pollutant (PM2.5/NO2) lag block and does
  # not contain rows/columns for the climate cross-basis coefficients
  # (temp_cb_b*, precip_cb_b*). For climate covariates (which are adjustment
  # terms, not the exposure of interest), the model's default Bayesian
  # posterior vcov is appropriate.

  # ---- Temperature lag-response ----
  # Climate blocks may be either an unpenalized cross-basis (cb_names set,
  # dl_prefix NULL) or a penalized P-spline (cb_names NULL, dl_prefix set,
  # the latter created by create_penalized_lag_block()).
  lag_curve_temp <- extract_lag_response_bam(
    model         = model,
    lag_basis     = cb_temp$lag_basis,
    cb_names      = cb_temp$cb_names,
    dl_prefix     = if (is.null(cb_temp$cb_names)) cb_temp$dl_prefix else "dl_mat",
    lag_positions = cb_temp$lag_positions,
    scale_per     = scale_per_temp,
    ci_level      = ci_level,
    vcov_override = NULL
  )

  # ---- Precipitation lag-response ----
  lag_curve_precip <- extract_lag_response_bam(
    model         = model,
    lag_basis     = cb_precip$lag_basis,
    cb_names      = cb_precip$cb_names,
    dl_prefix     = if (is.null(cb_precip$cb_names)) cb_precip$dl_prefix else "dl_mat",
    lag_positions = cb_precip$lag_positions,
    scale_per     = scale_per_precip,
    ci_level      = ci_level,
    vcov_override = NULL
  )

  cum_temp   <- attr(lag_curve_temp, "cumulative")
  cum_precip <- attr(lag_curve_precip, "cumulative")

  # ---- Save RDS ----
  saveRDS(lag_curve_temp,
          file.path(results_dir, sprintf("lag_response_temp_%s.rds", file_suffix)))
  saveRDS(lag_curve_precip,
          file.path(results_dir, sprintf("lag_response_precip_%s.rds", file_suffix)))

  # ---- Build plots ----
  temp_color   <- "#D55E00"  # vermillion
  precip_color <- "#0072B2"  # blue

  ylab_temp <- sprintf("%% change in TB incidence per %g C", scale_per_temp)
  ylab_precip <- sprintf("%% change in TB incidence per %g mm", scale_per_precip)

  subtitle_temp <- sprintf(
    "Per %g C | %d%% CI | Cumulative: %.2f%% [%.2f%%, %.2f%%]",
    scale_per_temp, round(ci_level * 100),
    cum_temp$pct_change, cum_temp$pct_change_lower, cum_temp$pct_change_upper
  )
  subtitle_precip <- sprintf(
    "Per %g mm | %d%% CI | Cumulative: %.2f%% [%.2f%%, %.2f%%]",
    scale_per_precip, round(ci_level * 100),
    cum_precip$pct_change, cum_precip$pct_change_lower, cum_precip$pct_change_upper
  )

  p_temp <- plot_lag_response_bam(
    lag_curve_temp,
    y_scale  = "pct_change",
    color    = temp_color,
    ylab     = ylab_temp,
    title    = bquote("Lag-Response: Temperature -> TB (Stage " * .(stage_label) * ")" * .(title_suffix)),
    subtitle = subtitle_temp
  )

  p_precip <- plot_lag_response_bam(
    lag_curve_precip,
    y_scale  = "pct_change",
    color    = precip_color,
    ylab     = ylab_precip,
    title    = bquote("Lag-Response: Precipitation -> TB (Stage " * .(stage_label) * ")" * .(title_suffix)),
    subtitle = subtitle_precip
  )

  combined <- patchwork::wrap_plots(p_temp, p_precip, nrow = 1)

  out_pdf <- file.path(plots_dir, sprintf("lag_response_climate_%s.pdf", file_suffix))
  ggsave(out_pdf, combined, width = 14, height = 5, dpi = 300)

  if (verbose) {
    cat(sprintf("Climate lag-response saved: %s\n", basename(out_pdf)))
    cat(sprintf("  Temperature cumulative (per %g C): %.3f%% [%.3f, %.3f]\n",
                scale_per_temp, cum_temp$pct_change,
                cum_temp$pct_change_lower, cum_temp$pct_change_upper))
    cat(sprintf("  Precipitation cumulative (per %g mm): %.3f%% [%.3f, %.3f]\n",
                scale_per_precip, cum_precip$pct_change,
                cum_precip$pct_change_lower, cum_precip$pct_change_upper))
  }

  invisible(list(
    lag_curve_temp   = lag_curve_temp,
    lag_curve_precip = lag_curve_precip,
    plot             = combined
  ))
}


# ==============================================================================
# PART 6: RUN OUTPUT DIRECTORY MANAGEMENT
# ==============================================================================

#' Create a Timestamped Run Output Directory
#'
#' Creates an isolated output directory for a single analysis run, with
#' subdirectories for models, results, plots, and logs. Optionally saves
#' a README.txt with a description/rationale for the run.
#'
#' @param base_dir Character. Parent directory for all runs of this analysis
#'   type (e.g., \code{file.path(PANEL_RESULTS, "spline_dlm_fixest")}).
#' @param run_label Character. Short identifier for the analysis type
#'   (e.g., "fixest", "penalized"). Included in the folder name.
#' @param suffix Character or NULL. Optional user-specified string appended
#'   to the folder name to distinguish runs (e.g., "sensitivity_test",
#'   "no_climate_covars").
#' @param pandemic_phase Logical or NULL. If TRUE, appends \code{"_phaseFE"} to
#'   the folder name (state x pandemic_phase interaction FE was included).
#'   If FALSE, appends \code{"_nophaseFE"}. If NULL (default), no tag is added
#'   - use for scripts that don't define an \code{INCLUDE_PANDEMIC_PHASE} flag.
#' @param description Character or NULL. Optional free-text description of
#'   the run rationale, saved as README.txt inside the run directory.
#'
#' @return A list with components:
#'   \describe{
#'     \item{run_id}{Character. The generated run ID (folder name).}
#'     \item{run_dir}{Character. Full path to the run output directory.}
#'     \item{run_timestamp}{Character. Timestamp string (YYYYMMDD_HHMMSS).}
#'     \item{models_dir}{Character. Path to models/ subdirectory.}
#'     \item{results_dir}{Character. Path to results/ subdirectory.}
#'     \item{plots_dir}{Character. Path to plots/ subdirectory.}
#'     \item{log_dir}{Character. Path to log/ subdirectory.}
#'   }
#'
#' @details
#' The run directory is created directly under \code{base_dir}:
#' \preformatted{
#'   {base_dir}/
#'   └── {YYYYMMDD_HHMMSS}_{run_label}[_{suffix}]/
#'       ├── README.txt      (if description provided)
#'       ├── models/
#'       ├── results/
#'       ├── plots/
#'       └── log/
#' }
#'
#' @examples
#' \dontrun{
#' run_dirs <- create_run_output_dir(
#'   base_dir    = file.path(PANEL_RESULTS, "spline_dlm_fixest"),
#'   run_label   = "fixest",
#'   suffix      = "sensitivity_df3_6",
#'   description = "Testing df sensitivity with df = 3,4,5,6"
#' )
#'
#' # Use individual paths downstream
#' saveRDS(model, file.path(run_dirs$models_dir, "stageA_df3.rds"))
#' ggsave(file.path(run_dirs$plots_dir, "lag_response.pdf"), p)
#' }
#'
#' @export
create_run_output_dir <- function(base_dir,
                                  run_label,
                                  suffix = NULL,
                                  pandemic_phase = NULL,
                                  description = NULL) {
  run_timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")

  pm_source <- Sys.getenv("PM25_SOURCE", unset = "")

  # Build run ID: {timestamp}_[source_]{label}[_{suffix}][_{phase_tag}]
  run_id <- run_timestamp
  if (nzchar(pm_source)) {
    run_id <- paste0(run_id, "_", pm_source)
  }
  run_id <- paste0(run_id, "_", run_label)

  if (!is.null(suffix) && nzchar(suffix)) {
    run_id <- paste0(run_id, "_", suffix)
  }

  if (!is.null(pandemic_phase)) {
    phase_tag <- if (is.character(pandemic_phase)) {
      # Caller-provided tag, e.g. "phaseSmooth" for the fs paraPen variant.
      paste0("_", pandemic_phase)
    } else if (isTRUE(pandemic_phase)) {
      "_phaseFE"
    } else {
      "_nophaseFE"
    }
    run_id <- paste0(run_id, phase_tag)
  }

  run_dir <- file.path(base_dir, run_id)

  # Create subdirectories
  subdirs <- c("models", "results", "plots", "log")
  subdir_paths <- setNames(
    file.path(run_dir, subdirs),
    paste0(subdirs, "_dir")
  )
  for (d in subdir_paths) {
    ok <- dir.create(d, recursive = TRUE, showWarnings = TRUE)
    if (!ok && !dir.exists(d)) {
      stop(sprintf("Failed to create directory: %s", d))
    }
  }
  if (!dir.exists(run_dir)) {
    stop(sprintf("Run directory was not created: %s", run_dir))
  }

  # Write description / rationale
  if (!is.null(description) && nzchar(description)) {
    readme_path <- file.path(run_dir, "README.txt")
    writeLines(c(
      paste("Run ID:", run_id),
      paste("Created:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
      "",
      "Description:",
      description
    ), readme_path)
  }

  cat("Run output directory created:\n")
  cat("  Run ID:", run_id, "\n")
  cat("  Path:  ", run_dir, "\n")
  if (!is.null(description) && nzchar(description)) {
    cat("  Description:", description, "\n")
  }
  cat("\n")

  c(
    list(
      run_id        = run_id,
      run_dir       = run_dir,
      run_timestamp = run_timestamp
    ),
    as.list(subdir_paths)
  )
}


#' Register automatic cleanup of a run directory on error.
#'
#' Call this right after \code{create_run_output_dir()} to ensure that
#' the newly created run folder is deleted if the script errors out before
#' finishing. On successful completion, call \code{cancel_run_cleanup()} to
#' disarm it. Uses \code{reg.finalizer()} on a sentinel environment that
#' fires when R's garbage collector runs — but the recommended pattern is
#' the explicit \code{on.exit()} wrapper shown below.
#'
#' Recommended usage pattern at the TOP of every analysis script, right
#' after \code{create_run_output_dir()}:
#' \preformatted{
#'   run_dirs <- create_run_output_dir(...)
#'   on.exit(cleanup_failed_run(run_dirs$run_dir), add = TRUE)
#'
#'   # ... analysis code ...
#'
#'   # At the very end, if everything succeeded:
#'   on.exit(NULL)  # disarm the cleanup
#' }
#'
#' @param run_dir Character path to the run directory to delete on error.
#' @param verbose Logical. Print a message when cleaning up.
#' @export
cleanup_failed_run <- function(run_dir, verbose = TRUE) {
  # Only clean up if there was actually an error. Check sys.calls() for
  # error-handling frames — if we're inside normal exit (successful
  # completion forgot to call on.exit(NULL)), don't delete.
  # The presence of on.exit(NULL) at the end of the script disarms this,
  # so if we reach here it means the script errored.
  if (!is.null(run_dir) && dir.exists(run_dir)) {
    # Check if any files beyond the initial README/subdirs were created.
    # If the run produced substantial output, don't delete (partial results
    # may be useful for debugging).
    files <- list.files(run_dir, recursive = TRUE, all.files = FALSE)
    n_files <- length(files)
    if (n_files > 5) {
      if (verbose) {
        message(sprintf(
          "\n*** Run directory has %d files — keeping for debugging: %s ***\n",
          n_files, basename(run_dir)
        ))
      }
      return(invisible(NULL))
    }
    if (verbose) {
      message(sprintf(
        "\n*** Cleaning up failed run directory (%d files): %s ***\n",
        n_files, basename(run_dir)
      ))
    }
    unlink(run_dir, recursive = TRUE)
  }
}


#' Arm cleanup-on-error for a run directory.
#'
#' Registers a global calling handler that deletes \code{run_dir} if the script
#' raises an unhandled error. Unlike \code{on.exit()}, this works under any
#' source mechanism — including RStudio's "Source with Progress" which
#' evaluates each top-level expression in its own short-lived \code{eval()}
#' frame (where \code{on.exit()} fires immediately instead of at script end).
#'
#' Call this right after \code{create_run_output_dir()}, and call
#' \code{disarm_run_cleanup()} with the returned state object at the very end
#' of the script to prevent cleanup on successful completion.
#'
#' @param run_dir Path to the run directory to clean up on error.
#' @return A state environment. Pass it to \code{disarm_run_cleanup()} on
#'   successful completion.
#' @export
arm_run_cleanup <- function(run_dir) {
  state <- new.env(parent = emptyenv())
  state$run_dir <- run_dir
  state$armed <- TRUE

  handler <- function(cond) {
    if (isTRUE(state$armed) &&
        !is.null(state$run_dir) &&
        dir.exists(state$run_dir)) {
      cleanup_failed_run(state$run_dir)
      state$armed <- FALSE
    }
  }

  globalCallingHandlers(error = handler)
  state
}

#' Disarm cleanup-on-error registered by \code{arm_run_cleanup()}.
#'
#' @param state The state environment returned by \code{arm_run_cleanup()}.
#' @export
disarm_run_cleanup <- function(state) {
  if (!is.null(state)) state$armed <- FALSE
  invisible(NULL)
}


# ==============================================================================
# PART 7: MAP OF INCLUDED MUNICIPALITIES
# ==============================================================================

#' Plot Included Municipalities on a Brazilian Map
#'
#' Downloads municipality and state geometries via the \code{geobr} package and
#' creates a choropleth map showing which municipalities are included in the
#' analysis sample.
#'
#' @param included_codes Character or numeric vector of IBGE municipality codes
#'   that are included in the analysis (e.g., unique values of
#'   \code{analysis_df$code_municip}).
#' @param year Integer. Reference year for municipality boundaries.
#'   Default: 2020.
#' @param title Character. Plot title.
#' @param subtitle Character. Plot subtitle. If NULL, auto-generated with counts.
#' @param included_color Character. Fill color for included municipalities.
#'   Default: "#2166AC" (blue).
#' @param excluded_color Character. Fill color for excluded municipalities.
#'   Default: "#F0F0F0" (light gray).
#' @param border_color Character. Municipality border color. Default: "gray80".
#' @param state_border_color Character. State boundary color. Default: "gray30".
#' @param show_legend Logical. Show legend. Default: TRUE.
#'
#' @return A ggplot object.
#'
#' @details
#' Requires the \code{geobr} and \code{sf} packages.
#' Municipality shapes are downloaded/cached by geobr automatically.
#' The \code{included_codes} are matched against geobr's \code{code_muni}
#' column (7-digit IBGE codes).
#'
#' @examples
#' \dontrun{
#' p <- plot_included_municipalities(
#'   included_codes = unique(analysis_df$code_municip),
#'   title = "Municipalities Included in Analysis"
#' )
#' ggsave("municipality_map.pdf", p, width = 10, height = 10)
#' }
#'
#' @export
plot_included_municipalities <- function(included_codes,
                                         year = 2020,
                                         title = "Municipalities Included in Analysis",
                                         subtitle = NULL,
                                         included_color = "#2166AC",
                                         excluded_color = "#F0F0F0",
                                         border_color = "gray80",
                                         state_border_color = "gray30",
                                         show_legend = TRUE) {
  if (!requireNamespace("geobr", quietly = TRUE)) {
    stop("Package 'geobr' is required. Install with: install.packages('geobr')")
  }
  if (!requireNamespace("sf", quietly = TRUE)) {
    stop("Package 'sf' is required. Install with: install.packages('sf')")
  }

  cat("Downloading municipality shapes (year =", year, ")...\n")
  munis <- geobr::read_municipality(
    code_muni = "all", year = year,
    simplified = TRUE, showProgress = FALSE
  )

  cat("Downloading state boundaries...\n")
  states <- geobr::read_state(
    year = year, simplified = TRUE,
    showProgress = FALSE
  )

  # Match included codes
  included_codes <- as.character(included_codes)
  munis$code_muni <- as.character(munis$code_muni)

  munis$included <- ifelse(munis$code_muni %in% included_codes,
    "Included", "Excluded"
  )

  n_included <- sum(munis$included == "Included")
  n_total <- nrow(munis)
  n_excluded <- n_total - n_included

  cat(sprintf(
    "  Matched: %d / %d municipalities (%.1f%%)\n",
    n_included, n_total, 100 * n_included / n_total
  ))

  # Check for unmatched codes
  unmatched <- setdiff(included_codes, munis$code_muni)
  if (length(unmatched) > 0) {
    cat(sprintf(
      "  Warning: %d included codes not found in geobr shapes\n",
      length(unmatched)
    ))
    if (length(unmatched) <= 10) {
      cat("    Unmatched codes:", paste(unmatched, collapse = ", "), "\n")
    }
  }

  if (is.null(subtitle)) {
    subtitle <- sprintf(
      "%d of %d municipalities included (%.1f%%) | %d excluded",
      n_included, n_total, 100 * n_included / n_total, n_excluded
    )
  }

  # Build plot
  p <- ggplot() +
    geom_sf(
      data = munis,
      aes(fill = included),
      color = border_color,
      linewidth = 0.05
    ) +
    geom_sf(
      data = states,
      fill = NA,
      color = state_border_color,
      linewidth = 0.3
    ) +
    scale_fill_manual(
      values = c("Included" = included_color, "Excluded" = excluded_color),
      name = NULL
    ) +
    labs(title = title, subtitle = subtitle) +
    theme_void(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
      plot.subtitle = element_text(
        color = "gray40", hjust = 0.5, size = 10,
        margin = margin(t = 4, b = 10)
      ),
      legend.position = if (show_legend) "bottom" else "none",
      legend.text = element_text(size = 11),
      plot.margin = margin(10, 10, 10, 10)
    )

  # Add per-state count annotation (number of included municipalities per state)
  state_counts <- munis %>%
    filter(included == "Included") %>%
    sf::st_drop_geometry() %>%
    group_by(abbrev_state) %>%
    summarise(n = n(), .groups = "drop")

  states_annotated <- states %>%
    left_join(state_counts, by = "abbrev_state") %>%
    mutate(n = ifelse(is.na(n), 0L, n))

  # Compute state centroids for label placement
  centroids <- sf::st_centroid(sf::st_geometry(states_annotated))
  coords <- sf::st_coordinates(centroids)
  states_annotated$label_x <- coords[, 1]
  states_annotated$label_y <- coords[, 2]

  p <- p +
    geom_text(
      data = sf::st_drop_geometry(states_annotated),
      aes(
        x = label_x, y = label_y,
        label = paste0(abbrev_state, "\n", n)
      ),
      size = 2.5, color = "gray20", fontface = "bold",
      lineheight = 0.85
    )

  p
}
