# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Randomization-inference distant negative-control exposure (NCE) helpers
# ------------------------------------------------------------------------------
# Description:
# Randomization-inference falsification test for the collapsed-lag
# PM2.5 -> TB threshold model. Each municipality is paired at random with a
# distant donor municipality (above a minimum distance), the model is refitted
# with the donor's exposure, and the distribution of donor coefficients is
# compared with the real local coefficient. Random pairing avoids the bias of
# a fixed farthest-partner pairing, which matched southern municipalities to
# Amazon municipalities with high TB and high PM2.5.
#
# Models are fitted with fixest::fepois() (unpenalized).
# ==============================================================================


# ==============================================================================
# 1. RANDOM PAIRING
# ==============================================================================

#' Generate random distant-municipality pairs with a minimum-distance floor.
#'
#' For each municipality, draws one partner uniformly from the eligible
#' municipalities at least `min_dist_km` away.
#'
#' @param munis Character vector of `code_municip`, in the row order of `D_km`.
#' @param D_km  Square matrix of pairwise distances (km), `-Inf` on the
#'   diagonal.
#' @param min_dist_km Minimum pair distance (km).
#' @param seed RNG seed.
#' @param eligible_idx Indices into `munis` that may act as partners (e.g.
#'   from `high_coverage_munis()`). Default: all.
#' @return data.table with columns code_municip, code_municip_distant, dist_km.
#' @export
generate_random_distant_pairs <- function(munis, D_km, min_dist_km = 1500,
                                          seed, eligible_idx = NULL) {
  stopifnot(length(munis) == nrow(D_km), nrow(D_km) == ncol(D_km))
  N <- length(munis)
  if (is.null(eligible_idx)) eligible_idx <- seq_len(N)
  elig_mask <- logical(N)
  elig_mask[eligible_idx] <- TRUE

  set.seed(seed)
  partner_idx <- integer(N)
  for (i in seq_len(N)) {
    elig <- which(D_km[i, ] >= min_dist_km & elig_mask)
    if (length(elig) == 0L) {
      stop(sprintf(
        "Municipality %s has no eligible partner at distance >= %g km in the eligible pool. Lower min_dist_km or relax coverage.",
        munis[i], min_dist_km
      ))
    }
    partner_idx[i] <- if (length(elig) == 1L) elig else sample(elig, 1L)
  }
  data.table::data.table(
    code_municip         = munis,
    code_municip_distant = munis[partner_idx],
    dist_km              = D_km[cbind(seq_len(N), partner_idx)]
  )
}


#' Municipalities with near-complete coverage of an exposure column. Used as
#' the partner pool so the donor join produces few missing values.
#'
#' @param panel data.frame with `code_municip` and `exposure_col`.
#' @param exposure_col Column name to check.
#' @param min_frac Minimum number of non-NA months, as a fraction of the
#'   largest per-municipality count. Default 0.9.
#' @return Character vector of `code_municip` values that pass.
#' @export
high_coverage_munis <- function(panel, exposure_col, min_frac = 0.9) {
  stopifnot(exposure_col %in% names(panel),
            "code_municip" %in% names(panel))
  pdt <- data.table::as.data.table(panel)
  cov <- pdt[!is.na(get(exposure_col)), .N, by = code_municip]
  threshold <- min_frac * max(cov$N)
  cov[N >= threshold, as.character(code_municip)]
}


# ==============================================================================
# 2. ATTACH DISTANT EXPOSURE
# ==============================================================================

#' Attach the partner municipality's local exposure series to the panel.
#'
#' Each row gets the partner's value of `local_col` in the same month.
#'
#' @param panel data.frame with `code_municip`, `date_month` and `local_col`.
#' @param pair_table Output of `generate_random_distant_pairs()`.
#' @param local_col Local exceedance column.
#' @param new_col Name of the new distant column.
#' @return A data.table copy of `panel` with `code_municip_distant` and
#'   `new_col` added or overwritten.
#' @export
attach_distant_exposure <- function(panel, pair_table, local_col,
                                    new_col = "exc_distant") {
  stopifnot(local_col %in% names(panel),
            all(c("code_municip", "code_municip_distant") %in% names(pair_table)))

  out <- data.table::as.data.table(panel)

  # Cast the pair-table keys to the panel's code_municip type for the joins.
  panel_code_class <- class(out$code_municip)[1]
  cast_fun <- switch(panel_code_class,
    "character" = as.character,
    "integer"   = as.integer,
    "numeric"   = as.numeric,
    "double"    = as.numeric,
    as.character
  )
  pt <- data.table::as.data.table(pair_table)[
    , .(code_municip         = cast_fun(code_municip),
        code_municip_distant = cast_fun(code_municip_distant))
  ]

  drop <- intersect(c("code_municip_distant", new_col), names(out))
  if (length(drop) > 0L) out[, (drop) := NULL]

  out <- merge(out, pt, by = "code_municip", all.x = TRUE, sort = FALSE)

  slice <- data.table::as.data.table(panel)[
    , .(code_municip_distant = cast_fun(code_municip), date_month,
        ..value.. = get(local_col))
  ]
  data.table::setnames(slice, "..value..", new_col)

  out <- merge(out, slice, by = c("code_municip_distant", "date_month"),
               all.x = TRUE, sort = FALSE)
  out
}


# ==============================================================================
# 3. SINGLE FEPOIS FIT (collapsed-lag, local + optional distant)
# ==============================================================================

#' Fit one collapsed-lag fepois model with Conley spatial SEs.
#'
#' With `distant_col = NULL` only the local term enters (reference fit).
#'
#' @param panel Data frame with the columns named below.
#' @param local_col Local exceedance column.
#' @param distant_col Distant (donor) exceedance column, or NULL.
#' @param design "joint" (local + distant) or "substitution" (distant only).
#' @param climate_vars Climate terms as formula strings, e.g.
#'   `splines::ns(avg_temp_mean_lag1_3mo, df = 3)`.
#' @param fe_terms Fixed-effect column names.
#' @param outcome_var Outcome column.
#' @param conley_cutoff Conley cutoff (km). NA or NULL keeps iid SEs.
#' @param lat,lon Latitude and longitude column names.
#' @return One-row data.table with the fit summary, NA-filled on failure.
#' @export
fit_nce_collapsed_fepois <- function(panel,
                                     local_col,
                                     distant_col   = NULL,
                                     design        = c("joint", "substitution"),
                                     climate_vars  = character(0),
                                     fe_terms      = c("code_municip", "state_year", "state_month"),
                                     outcome_var   = "total_cases",
                                     conley_cutoff = 300,
                                     lat = "lat", lon = "lon") {
  design <- match.arg(design)
  na_row <- data.table::data.table(
    local_beta = NA_real_, local_se = NA_real_,
    local_lo   = NA_real_, local_hi = NA_real_,
    distant_beta = NA_real_, distant_se = NA_real_,
    distant_lo   = NA_real_, distant_hi = NA_real_,
    n_obs = NA_integer_, converged = FALSE
  )

  # joint:        y ~ local + distant (+ climate). The distant coefficient is
  #               conditional on local exposure.
  # substitution: y ~ distant (+ climate). The donor exposure replaces the
  #               real one (placebo). Its coefficient goes to distant_*, and
  #               local_* stay NA.
  if (design == "substitution") {
    if (is.null(distant_col)) {
      stop("design = 'substitution' requires a non-NULL distant_col (the donor exposure).")
    }
    rhs <- c(distant_col)
  } else {
    rhs <- c(local_col)
    if (!is.null(distant_col)) rhs <- c(rhs, distant_col)
  }
  if (length(climate_vars) > 0L) rhs <- c(rhs, climate_vars)

  fml <- stats::as.formula(sprintf(
    "%s ~ %s | %s",
    outcome_var,
    paste(rhs, collapse = " + "),
    paste(fe_terms, collapse = " + ")
  ))

  fit_res <- tryCatch({
    m <- fixest::fepois(fml, data = panel, offset = ~log(population),
                        vcov = "iid", notes = FALSE)
    # conley_cutoff = NA or NULL keeps iid SEs. The permutation test uses only
    # point estimates, so per-draw fits can skip Conley. Reference fits keep it.
    if (!is.null(conley_cutoff) && !is.na(conley_cutoff)) {
      m <- summary(m, vcov = fixest::vcov_conley(
        m, lat = lat, lon = lon, cutoff = conley_cutoff
      ))
    }
    m
  }, error = function(e) {
    message("  fit failed: ", conditionMessage(e))
    NULL
  })

  if (is.null(fit_res)) return(na_row)

  cf  <- stats::coef(fit_res)
  se  <- sqrt(diag(stats::vcov(fit_res)))
  z   <- stats::qnorm(0.975)

  out <- na_row
  out$local_beta <- unname(cf[local_col])
  out$local_se   <- unname(se[local_col])
  out$local_lo   <- out$local_beta - z * out$local_se
  out$local_hi   <- out$local_beta + z * out$local_se
  if (!is.null(distant_col)) {
    out$distant_beta <- unname(cf[distant_col])
    out$distant_se   <- unname(se[distant_col])
    out$distant_lo   <- out$distant_beta - z * out$distant_se
    out$distant_hi   <- out$distant_beta + z * out$distant_se
  }
  out$n_obs <- as.integer(stats::nobs(fit_res))
  out$converged <- TRUE
  out
}


# ==============================================================================
# 4. BATCH RANDOMIZATION DRIVER
# ==============================================================================

#' Default climate terms for the collapsed-lag model: 3-month lag-group means
#' over lags 1-18, as natural splines with df = 3 (temperature) and df = 4
#' (precipitation).
#' @export
default_collapsed_climate_vars <- function() {
  blocks <- c("1_3", "4_6", "7_9", "10_12", "13_15", "16_18")
  c(
    sprintf("splines::ns(avg_temp_mean_lag%smo, df = 3)",   blocks),
    sprintf("splines::ns(avg_precip_mean_lag%smo, df = 4)", blocks)
  )
}


#' Run a batch of B random distant pairings and refit the collapsed-lag model.
#'
#' @param panel Cleaned analytic panel with the local exceedance column,
#'   `code_municip`, `date_month`, lat/lon, climate variables and `population`.
#' @param cent_sf sf POINT object, one row per municipality (EPSG:5880). It is
#'   reordered to match `unique(panel$code_municip)`.
#' @param threshold Exceedance threshold (µg/m³).
#' @param collapsed_lag Collapsed lag in months, one of PM25_LAG_MONTHS.
#' @param min_dist_km Minimum pair distance (km).
#' @param n_draws Number of randomization draws.
#' @param conley_cutoff Conley cutoff (km). NA skips Conley in each draw.
#' @param base_seed Draw b uses seed base_seed + b - 1.
#' @param design "joint" or "substitution", see `fit_nce_collapsed_fepois()`.
#' @param climate_vars Climate terms (default 3-month groups).
#' @param min_coverage_frac Coverage required of partner municipalities, see
#'   `high_coverage_munis()`.
#' @return data.table with one row per draw and the fit summary columns.
#' @export
run_nce_randomization <- function(panel,
                                  cent_sf,
                                  threshold     = 35,
                                  collapsed_lag = 12,
                                  min_dist_km   = 1500,
                                  n_draws       = 500,
                                  conley_cutoff = 300,
                                  base_seed     = 1L,
                                  design        = c("joint", "substitution"),
                                  climate_vars  = default_collapsed_climate_vars(),
                                  min_coverage_frac = 0.9) {
  design <- match.arg(design)
  local_col <- sprintf("pm25_exceed%d_lag%dmo", threshold, collapsed_lag)
  if (!local_col %in% names(panel)) {
    stop("Local exceedance column not found in panel: ", local_col,
         "\nAvailable PM25 collapsed lags: see PM25_LAG_MONTHS in config.R.")
  }

  munis <- as.character(unique(panel$code_municip))
  cent_munis <- as.character(cent_sf$code_municip)
  if (!setequal(munis, cent_munis)) {
    stop("cent_sf municipality set does not match panel municipality set.")
  }
  cent_sf <- cent_sf[match(munis, cent_munis), ]

  # Partners must have near-complete coverage of the exposure column.
  # clean_panel_data() enforces only an overall coverage threshold, so the
  # donor join would otherwise leave many missing values.
  good_munis <- high_coverage_munis(panel, local_col, min_frac = min_coverage_frac)
  eligible_idx <- which(munis %in% good_munis)
  message(sprintf(
    "Eligible partner pool: %d / %d munis with >= %.0f%% coverage of %s",
    length(eligible_idx), length(munis), 100 * min_coverage_frac, local_col
  ))

  # Pairwise distances (km), -Inf on the diagonal.
  message(sprintf("Computing %dx%d distance matrix...", length(munis), length(munis)))
  t_dist <- Sys.time()
  D_m  <- sf::st_distance(cent_sf)
  D_km <- as.numeric(D_m) / 1000
  dim(D_km) <- dim(D_m)
  diag(D_km) <- -Inf
  message(sprintf("  done in %.1f s", as.numeric(difftime(Sys.time(), t_dist, units = "secs"))))

  results <- data.table::data.table(
    draw         = seq_len(n_draws),
    seed         = integer(n_draws),
    mean_pair_dist = NA_real_,
    min_pair_dist  = NA_real_,
    cor_local_distant = NA_real_,
    local_beta = NA_real_, local_se = NA_real_, local_lo = NA_real_, local_hi = NA_real_,
    distant_beta = NA_real_, distant_se = NA_real_, distant_lo = NA_real_, distant_hi = NA_real_,
    n_obs = NA_integer_, converged = FALSE
  )

  pdt <- data.table::as.data.table(panel)

  # Memory: attach_distant_exposure() copies the whole panel, and over hundreds
  # of draws the copies exhaust memory. Instead, build a keyed (muni, date)
  # exposure lookup once and overwrite the exc_distant column in place each
  # draw. The result is the same.
  panel_code_class <- class(pdt$code_municip)[1]
  cast_fun <- switch(panel_code_class,
    "character" = as.character, "integer" = as.integer,
    "numeric"   = as.numeric,   "double"  = as.numeric, as.character)
  exp_lk <- pdt[, .(code_municip, date_month, exp_val = get(local_col))]
  data.table::setkey(exp_lk, code_municip, date_month)
  row_muni <- pdt$code_municip
  row_date <- pdt$date_month
  pdt[, exc_distant := NA_real_]            # column exists; overwritten each draw

  t_loop <- Sys.time()

  for (b in seq_len(n_draws)) {
    seed_b <- base_seed + b - 1L
    pair_b <- generate_random_distant_pairs(
      munis, D_km, min_dist_km,
      seed = seed_b, eligible_idx = eligible_idx
    )

    # Donor of each panel row, then the donor's exposure in the same month.
    # The keyed joins return vectors in pdt row order.
    pt <- data.table::data.table(
      code_municip         = cast_fun(pair_b$code_municip),
      code_municip_distant = cast_fun(pair_b$code_municip_distant)
    )
    data.table::setkey(pt, code_municip)
    donor_vec <- pt[.(row_muni), code_municip_distant]
    exc       <- exp_lk[.(donor_vec, row_date), exp_val]
    data.table::set(pdt, j = "exc_distant", value = exc)

    cor_ld <- suppressWarnings(stats::cor(
      pdt[[local_col]], pdt$exc_distant,
      use = "pairwise.complete.obs", method = "pearson"
    ))

    fit <- fit_nce_collapsed_fepois(
      panel        = pdt,
      local_col    = local_col,
      distant_col  = "exc_distant",
      design       = design,
      climate_vars = climate_vars,
      conley_cutoff = conley_cutoff
    )

    data.table::set(results, b, "seed", seed_b)
    data.table::set(results, b, "mean_pair_dist", mean(pair_b$dist_km))
    data.table::set(results, b, "min_pair_dist",  min(pair_b$dist_km))
    data.table::set(results, b, "cor_local_distant", cor_ld)
    for (cn in setdiff(names(fit), character(0))) {
      data.table::set(results, b, cn, fit[[cn]])
    }
    rm(pair_b, pt, donor_vec, exc)
    invisible(gc(FALSE))

    if (b == 10L) {
      per_draw <- as.numeric(difftime(Sys.time(), t_loop, units = "secs")) / 10
      eta_min  <- per_draw * (n_draws - 10) / 60
      message(sprintf(
        "  ~%.1f s/draw after 10 draws -> estimated total runtime: %.1f min",
        per_draw, eta_min
      ))
    }
    if (b %% 50L == 0L && b != n_draws) {
      message(sprintf("  draw %d/%d done (%.1f min elapsed)",
                      b, n_draws,
                      as.numeric(difftime(Sys.time(), t_loop, units = "mins"))))
    }
  }

  message(sprintf("All %d draws done in %.1f min",
                  n_draws,
                  as.numeric(difftime(Sys.time(), t_loop, units = "mins"))))

  attr(results, "local_col")     <- local_col
  attr(results, "min_dist_km")   <- min_dist_km
  attr(results, "threshold")     <- threshold
  attr(results, "collapsed_lag") <- collapsed_lag
  attr(results, "conley_cutoff") <- conley_cutoff
  results
}


# ==============================================================================
# 5. SENSITIVITY WRAPPER
# ==============================================================================

#' Run the randomization NCE over a grid of threshold, lag and minimum
#' distance. Writes one parquet file per combination and a summary file.
#'
#' @export
run_nce_sensitivity <- function(panel,
                                cent_sf,
                                thresholds     = c(15, 25, 35),
                                collapsed_lags = c(6, 12, 18),
                                min_dists      = c(1000, 1500, 2000),
                                n_draws        = 500,
                                conley_cutoff  = 300,
                                base_seed      = 1L,
                                results_dir,
                                reference_local_betas = NULL,
                                climate_vars = default_collapsed_climate_vars(),
                                min_coverage_frac = 0.9) {
  if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)
  combos <- expand.grid(
    threshold     = thresholds,
    collapsed_lag = collapsed_lags,
    min_dist_km   = min_dists,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )

  summary_rows <- vector("list", nrow(combos))
  for (i in seq_len(nrow(combos))) {
    cb <- combos[i, ]
    message(sprintf(
      "\n=== combo %d/%d: T=%d  lag=%dmo  min_dist=%d km ===",
      i, nrow(combos), cb$threshold, cb$collapsed_lag, cb$min_dist_km
    ))
    res <- run_nce_randomization(
      panel         = panel,
      cent_sf       = cent_sf,
      threshold     = cb$threshold,
      collapsed_lag = cb$collapsed_lag,
      min_dist_km   = cb$min_dist_km,
      n_draws       = n_draws,
      conley_cutoff = conley_cutoff,
      base_seed     = base_seed,
      climate_vars  = climate_vars,
      min_coverage_frac = min_coverage_frac
    )
    fname <- sprintf("draws_T%d_lag%dmo_mind%d.parquet",
                     cb$threshold, cb$collapsed_lag, cb$min_dist_km)
    arrow::write_parquet(res, file.path(results_dir, fname))

    ref_local <- if (!is.null(reference_local_betas)) {
      reference_local_betas[[paste(cb$threshold, cb$collapsed_lag, sep = "_")]]
    } else NA_real_
    summary_rows[[i]] <- summarize_nce_results(res, reference_local_beta = ref_local) %>%
      cbind(cb, .)
  }
  summary_dt <- data.table::rbindlist(summary_rows, fill = TRUE)
  arrow::write_parquet(summary_dt, file.path(results_dir, "sensitivity_summary.parquet"))
  summary_dt
}


# ==============================================================================
# 6. DIAGNOSTICS
# ==============================================================================

#' Summarize the per-draw randomization results into a one-row tibble.
#' @export
summarize_nce_results <- function(results, reference_local_beta = NA_real_) {
  ok <- results[converged == TRUE]
  if (nrow(ok) == 0L) {
    return(data.table::data.table(n_converged = 0L))
  }
  data.table::data.table(
    n_converged          = nrow(ok),
    distant_beta_mean    = mean(ok$distant_beta),
    distant_beta_median  = stats::median(ok$distant_beta),
    distant_beta_sd      = stats::sd(ok$distant_beta),
    distant_beta_q025    = stats::quantile(ok$distant_beta, 0.025),
    distant_beta_q975    = stats::quantile(ok$distant_beta, 0.975),
    local_beta_mean      = mean(ok$local_beta),
    local_beta_sd        = stats::sd(ok$local_beta),
    reference_local_beta = reference_local_beta,
    p_two_sided          = if (is.na(reference_local_beta)) NA_real_
                           else mean(abs(ok$distant_beta) >= abs(reference_local_beta)),
    p_one_sided          = if (is.na(reference_local_beta)) NA_real_
                           else mean(ok$distant_beta >= reference_local_beta),
    mean_pair_dist       = mean(ok$mean_pair_dist),
    min_pair_dist        = min(ok$min_pair_dist),
    mean_cor_local_distant = mean(ok$cor_local_distant, na.rm = TRUE)
  )
}
