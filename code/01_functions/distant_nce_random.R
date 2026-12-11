# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Randomization-inference distant negative-control exposure (NCE) helpers
# ------------------------------------------------------------------------------
# Description:
# Functions to support a randomization-inference falsification test for the
# collapsed-lag PM2.5 -> TB threshold model. The deterministic max-distance
# distant pairing failed because it systematically paired southern munis with
# Amazon-region munis (high TB AND high PM2.5). This module instead draws B
# RANDOM pairings (with a min-distance floor), refits the model under each
# draw, and compares the distribution of distant coefficients to the
# reference local coefficient from a no-distant model.
#
# Backend: fixest::fepois() ONLY (no bam, no penalization).
# ==============================================================================


# ==============================================================================
# 1. RANDOM PAIRING
# ==============================================================================

#' Generate random distant-municipality pairs with a minimum-distance floor.
#'
#' For each municipality `i`, draws ONE partner uniformly at random from the
#' set of municipalities at least `min_dist_km` away AND in `eligible_idx`
#' (the indices of munis with sufficient temporal coverage of the exposure
#' column). Deterministic given the seed.
#'
#' @param munis Character vector of `code_municip` values, ordered identically
#'   to the rows of `D_km`.
#' @param D_km  Square numeric matrix of pairwise distances (km). Self-distance
#'   on the diagonal should be `-Inf`.
#' @param min_dist_km Numeric. Minimum acceptable pair distance in km.
#' @param seed Integer. RNG seed.
#' @param eligible_idx Integer vector of indices into `munis` that are
#'   eligible to act as a partner (e.g. munis with >= 90% coverage of the
#'   local exposure column). Default: all rows eligible.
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


#' Identify municipalities with near-complete temporal coverage of an exposure
#' column. Used to restrict the eligible partner pool so that the distant
#' self-join produces (almost) no missing values.
#'
#' @param panel data.frame with `code_municip` and `exposure_col`.
#' @param exposure_col Character. Column name to check.
#' @param min_frac Numeric. Minimum fraction of the maximum monthly count
#'   (per muni) that a muni must have non-NA for the column. Default 0.9.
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
#' Self-joins on (code_municip_distant, date_month) to pull each municipality's
#' partner's value of `local_col` at the same date, written into a new column.
#'
#' @param panel data.table or data.frame containing `code_municip`,
#'   `date_month`, and `local_col`.
#' @param pair_table data.table with `code_municip` -> `code_municip_distant`
#'   mapping (from `generate_random_distant_pairs()`).
#' @param local_col Character. Column name of the local exceedance variable.
#' @param new_col Character. Name for the new distant column (default
#'   "exc_distant").
#' @return A data.table copy of `panel` with `code_municip_distant` and
#'   `new_col` added/overwritten.
#' @export
attach_distant_exposure <- function(panel, pair_table, local_col,
                                    new_col = "exc_distant") {
  stopifnot(local_col %in% names(panel),
            all(c("code_municip", "code_municip_distant") %in% names(pair_table)))

  out <- data.table::as.data.table(panel)

  # Match the pair-table key types to the panel's code_municip type so the
  # joins don't fail with "Incompatible join types".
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

  # Drop any pre-existing version of these columns to keep the join clean.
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
#' If `distant_col` is non-NULL, the model includes both local and distant
#' scalar exceedance terms. If NULL, only the local term is included (used for
#' the no-distant reference fit).
#'
#' @param panel A data frame with the columns referenced below.
#' @param local_col Character. Local exceedance column name.
#' @param distant_col Character or NULL. Distant exceedance column name.
#' @param climate_vars Character vector of climate covariate terms (already
#'   formatted for the formula, e.g. `splines::ns(avg_temp_mean_lag1_3mo, df=3)`).
#' @param fe_terms Character vector of fixed-effect column names.
#' @param outcome_var Character. Outcome column.
#' @param conley_cutoff Numeric. Conley spatial cutoff in km.
#' @param lat,lon Character. Lat/lon column names.
#' @return A one-row data.table with fit summary, or NA-filled row on failure.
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

  # design = "joint"        : y ~ local + distant (+ climate) -- co-inclusion;
  #                           distant coefficient is conditional on local.
  # design = "substitution" : y ~ distant (+ climate), no local term -- the
  #                           donor exposure REPLACES the real one (placebo).
  #                           The donor coefficient is still reported in the
  #                           distant_* slots (local_* stay NA because local_col
  #                           is absent from the model -> coef()[local_col] = NA).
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
    # conley_cutoff = NA / NULL -> skip the Conley vcov and keep iid SEs. The
    # Conley step changes only the vcov, never coef(); the substitution
    # permutation reads POINT estimates only (its null is mean(|placebo| >= |real|),
    # per-draw SEs are never used), so per-draw Conley is unnecessary. NB it is
    # NOT the bottleneck -- the per-draw cost is dominated by the fepois Poisson
    # fit (~30 s on the full panel); skipping Conley saves only a few s/draw.
    # Reference fits keep Conley.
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

#' Default 3-month grouped climate covariate terms used by the collapsed-lag
#' scenario. Wraps each in `splines::ns(..., df=3)` for temperature and df=4
#' for precipitation, matching the user's requested form.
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
#' @param panel Cleaned analytic panel containing the local exceedance column,
#'   `code_municip`, `date_month`, lat/lon, climate vars, and `population`.
#' @param cent_sf sf POINT object (one row per surviving municipality, EPSG:5880),
#'   ordered to match `unique(panel$code_municip)`.
#' @param threshold Numeric exceedance threshold (15, 25, 35, ...).
#' @param collapsed_lag Integer in PM25_LAG_MONTHS (3, 6, 9, 12, 15, 18, 24).
#' @param min_dist_km Numeric distance floor for pairing.
#' @param n_draws Integer number of randomization draws.
#' @param conley_cutoff Conley spatial SE cutoff (km).
#' @param base_seed Integer base seed; draw b uses seed = base_seed + b - 1.
#' @param climate_vars Character vector of climate terms (default 3-month groups).
#' @return data.table with one row per draw (plus fit summary columns).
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
  # Reorder cent_sf to match `munis`
  cent_sf <- cent_sf[match(munis, cent_munis), ]

  # Restrict the eligible PARTNER pool to munis with near-complete coverage of
  # the local exposure column. Without this filter, the self-join still drops
  # many rows because clean_panel_data() only enforces a global coverage
  # threshold, not per-month presence.
  good_munis <- high_coverage_munis(panel, local_col, min_frac = min_coverage_frac)
  eligible_idx <- which(munis %in% good_munis)
  message(sprintf(
    "Eligible partner pool: %d / %d munis with >= %.0f%% coverage of %s",
    length(eligible_idx), length(munis), 100 * min_coverage_frac, local_col
  ))

  # Pairwise distances (km), self set to -Inf
  message(sprintf("Computing %dx%d distance matrix...", length(munis), length(munis)))
  t_dist <- Sys.time()
  D_m  <- sf::st_distance(cent_sf)
  D_km <- as.numeric(D_m) / 1000
  dim(D_km) <- dim(D_m)
  diag(D_km) <- -Inf
  message(sprintf("  done in %.1f s", as.numeric(difftime(Sys.time(), t_dist, units = "secs"))))

  # Pre-allocate result table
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

  # --- Memory: update only the distant-exposure COLUMN in place each draw -------
  # attach_distant_exposure() copies the WHOLE panel every draw; on a large panel
  # those copies accumulate faster than R reclaims them and OOM-kill long runs
  # (fine at B=5, dies by B=300). Instead we build a keyed (muni, date) ->
  # exposure lookup ONCE and, per draw, derive the length-N exc_distant vector by
  # keyed joins and write it into `pdt` IN PLACE (no full-panel copy), then gc().
  # This is identical to attach_distant_exposure()'s result, just allocation-free.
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

    # Map each panel row -> its donor, then look up the donor's exposure at the
    # same date. Keyed joins return vectors in `pdt` row order (no pdt copy).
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

#' Run the randomization NCE across a Cartesian grid of (threshold, lag, min_dist).
#' Writes per-combo parquet files and a top-level summary.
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
