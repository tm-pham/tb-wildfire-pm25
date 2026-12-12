# ============================================================================ #
# Helpers shared by the DLM and DLNM run scripts.
#
# log_msg()           : append a timestamped line to `log_lines` and print it.
#                       The calling script must create `log_lines <- character()`.
# build_hybrid_vcov() : replace the cross-basis block of vcov(model) with a
#                       Conley HAC block (from vcov_conley_bam() in
#                       spline_DLM_bam.R).
# ============================================================================ #

log_msg <- function(msg) {
  log_lines <<- c(log_lines, paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", msg))
  cat(msg, "\n")
}

# conley_vcov_label(): label a vcov_conley_bam() result for logs and README.
# If the partial-out estimator fails, vcov_conley_bam() falls back to the raw
# dl columns with only a warning and sets attr(V, "partial_out") to FALSE. The
# label makes such a fallback visible in the run outputs.
conley_vcov_label <- function(V, cutoff) {
  if (is.null(V)) return("bam default (Bayesian posterior)")
  po <- isTRUE(attr(V, "partial_out"))
  err <- attr(V, "partial_out_error")
  sprintf("Conley spatial HAC (cutoff = %g km, %s)", cutoff,
          if (po) "partial-out estimator"
          else paste0("LEGACY FALLBACK, no partial-out",
                      if (!is.null(err)) paste0(": ", err) else ""))
}

# check_stageB_reference(): before reusing Stage B from a finished run
# (STAGE_B_REF_RUN) in the co-pollutant scripts, read that run's README.txt
# and stop unless every setting that affects the Stage B fit matches (source,
# family, threshold, lags, k, scale_per, FE, covariates, cleaning, weights,
# Conley cutoff), the description contains `vintage_marker`, and the number
# of rows is the same.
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

# crosspred_vcov(): crosspred() with a supplied vcov. When `model` is given,
# dlnm::crosspred() (2.4.10) uses vcov(model) and ignores `vcov =`, so it would
# return Bayesian rather than Conley CIs. This passes the cross-basis
# coefficients and the matching block of V through coef/vcov instead. V may be
# the full hybrid vcov or NULL (vcov(model)).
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
