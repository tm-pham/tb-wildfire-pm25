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
