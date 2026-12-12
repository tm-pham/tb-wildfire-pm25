# ============================================================================ #
# Run-script helpers shared across penalized/unpenalized DLM and DLNM drivers.
#
# log_msg()           : append a timestamped line to the script-local log_lines
#                       vector and echo to console. Each calling script must
#                       initialise `log_lines <- character()` at top-level.
#
# build_hybrid_vcov() : swap the cross-basis block of vcov(model) with a
#                       Conley HAC block, returning a hybrid vcov suitable for
#                       crosspred(..., vcov = ...). See spline_DLM_bam.R for
#                       the partner vcov_conley_bam() that produces the block.
# ============================================================================ #

log_msg <- function(msg) {
  log_lines <<- c(log_lines, paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", msg))
  cat(msg, "\n")
}

# conley_vcov_label() -- describe a vcov_conley_bam() result for logs, README
# and attributes. vcov_conley_bam() falls back to the legacy estimator (raw
# dl columns, no partial-out) with only a warning when the partial-out fails,
# and records that only as attr(V, "partial_out"). Writing the flag into the
# run log, README and result CSVs makes a fallback visible after the run.
conley_vcov_label <- function(V, cutoff) {
  if (is.null(V)) return("bam default (Bayesian posterior)")
  po <- isTRUE(attr(V, "partial_out"))
  err <- attr(V, "partial_out_error")
  sprintf("Conley spatial HAC (cutoff = %g km, %s)", cutoff,
          if (po) "partial-out estimator"
          else paste0("LEGACY FALLBACK, no partial-out",
                      if (!is.null(err)) paste0(": ", err) else ""))
}

# check_stageB_reference() -- guard for reusing Stage B from a finished run
# (STAGE_B_REF_RUN) in the NO2 / O3 co-pollutant scripts. Reads the reference
# run's README.txt and stops unless every setting that changes the Stage B
# fit matches this run: PM2.5 source, family, threshold, lags, k, scale_per,
# FE, covariates (so sensitivity tags such as noGX / everExposed / fit windows
# match), cleaning, weights, Conley cutoff, the code vintage marker in the
# description, and the number of analysis rows.
check_stageB_reference <- function(ref_dir, expect, n_rows, vintage_marker) {
  readme <- file.path(ref_dir, "README.txt")
  if (!file.exists(readme)) stop("Stage B reference has no README.txt: ", ref_dir, call. = FALSE)
  txt <- readLines(readme, warn = FALSE)
  get_param <- function(nm) {
    hit <- grep(sprintf("^\\s*%s\\s+=", nm), txt, value = TRUE)
    if (length(hit) == 0) return(NA_character_)
    trimws(sub("^[^=]*=", "", hit[1]))
  }
  bad <- character()
  for (nm in names(expect)) {
    want <- if (is.null(expect[[nm]])) "NULL" else paste(as.character(expect[[nm]]), collapse = ", ")
    got <- get_param(nm)
    if (is.na(got) || got != want) bad <- c(bad, sprintf("%s: reference '%s' vs this run '%s'", nm, got, want))
  }
  if (!any(grepl(vintage_marker, txt, fixed = TRUE))) {
    bad <- c(bad, sprintf("code vintage: reference description lacks '%s'", vintage_marker))
  }
  obs <- grep("^\\s*Observations\\s*:", txt, value = TRUE)
  if (length(obs) == 0) {
    bad <- c(bad, "row count: reference README has no 'Observations' line")
  } else if (as.integer(sub(".*:\\s*", "", obs[1])) != n_rows) {
    bad <- c(bad, sprintf("row count: reference %s vs this run %d", trimws(sub(".*:", "", obs[1])), n_rows))
  }
  if (length(bad) > 0) {
    stop("STAGE_B_REF_RUN does not match this run, refit Stage B instead:\n  ",
         paste(bad, collapse = "\n  "), call. = FALSE)
  }
  invisible(TRUE)
}

# crosspred_vcov() -- crosspred() with a user-supplied vcov. dlnm::crosspred()
# (checked in 2.4.10) re-reads coef(model) and vcov(model) whenever `model` is
# given and silently ignores a `vcov =` argument, so crosspred(cb, model,
# vcov = V) returns the model's own (Bayesian) CIs, not the Conley ones. This
# wrapper passes the cross-basis coefficients and the matching block of V via
# the coef/vcov interface instead. V may be the full hybrid vcov from
# build_hybrid_vcov() or NULL (then vcov(model) is used, as before).
crosspred_vcov <- function(basis, model, vcov = NULL, cb_prefix, ...) {
  b <- coef(model)
  idx <- grep(paste0("^", cb_prefix), names(b))
  if (length(idx) != ncol(basis))
    stop(sprintf("crosspred_vcov: %d coefficients match '%s', basis has %d columns",
                 length(idx), cb_prefix, ncol(basis)))
  V <- if (is.null(vcov)) stats::vcov(model) else vcov
  if (nrow(V) == length(b)) V <- V[idx, idx, drop = FALSE]
  if (nrow(V) != length(idx))
    stop("crosspred_vcov: vcov is neither full-model nor cross-basis sized")
  dlnm::crosspred(basis, coef = b[idx], vcov = V,
                  model.link = stats::family(model)$link, ...)
}

build_hybrid_vcov <- function(model, conley_block, cb_prefix,
                              unconditional = FALSE) {
  V_full <- vcov(model, unconditional = unconditional)
  cb_idx <- grep(paste0("^", cb_prefix), colnames(V_full))
  if (length(cb_idx) == 0) {
    warning("No coefficients matching '", cb_prefix, "' found; returning model vcov unchanged.")
    return(V_full)
  }
  V_full[cb_idx, cb_idx] <- conley_block[seq_along(cb_idx), seq_along(cb_idx)]
  V_full
}
