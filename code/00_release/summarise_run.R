# ============================================================================ #
# Title: Export a model run folder as a small, public summary
# ---------------------------------------------------------------------------- #
# Description:
#   Called by export_public_repo.sh for every manifest row of kind "summary".
#   Copies the run README, the text logs and every CSV/TXT under results/ and
#   models/, and converts the small .rds result objects (lag-response curves,
#   cumulative effects, attributable fractions, interaction tests, crosspred
#   objects) to CSV. Fitted models, diagnostics objects and anything larger
#   than MAX_BYTES are left out. No .rds file is written.
#
#   Text files are copied verbatim here. Path and e-mail sanitizing is done
#   afterwards by the export script, which sanitizes the whole public tree.
#
# Usage (from any directory):
#   Rscript summarise_run.R <source run dir> <destination run dir>
# ============================================================================ #

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript summarise_run.R <source run dir> <destination run dir>")
}
src <- normalizePath(args[1], mustWork = TRUE)
dst <- args[2]

MAX_BYTES <- 5e6        # no exported file may be larger than this
MAX_RDS_BYTES <- 2e6    # larger .rds objects are diagnostics or model frames

dir.create(dst, recursive = TRUE, showWarnings = FALSE)
skipped <- character(0)
written <- character(0)

note_skip <- function(path, why) {
  skipped <<- c(skipped, sprintf("%s (%s)", sub(paste0(src, "/"), "", path, fixed = TRUE), why))
}

out_path <- function(rel) {
  p <- file.path(dst, rel)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}

write_csv_safe <- function(df, rel) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  is_list_col <- vapply(df, is.list, logical(1))
  if (any(is_list_col)) df <- df[, !is_list_col, drop = FALSE]
  if (ncol(df) == 0) return(invisible(FALSE))
  p <- out_path(rel)
  utils::write.csv(df, p, row.names = FALSE)
  if (file.size(p) > MAX_BYTES) {
    unlink(p)
    note_skip(rel, "CSV would exceed 5 MB")
    return(invisible(FALSE))
  }
  written <<- c(written, rel)
  invisible(TRUE)
}

copy_text <- function(path, rel) {
  if (file.size(path) > MAX_BYTES) return(note_skip(path, "text file > 5 MB"))
  file.copy(path, out_path(rel), overwrite = TRUE)
  written <<- c(written, rel)
}

# --- Converters for the result objects the run scripts save ------------------

scalar_attrs <- function(x) {
  a <- attributes(x)
  a <- a[setdiff(names(a), c("names", "row.names", "class", "dim", "dimnames",
                             ".internal.selfref", "sorted", "index"))]
  keep <- vapply(a, function(v) is.atomic(v) && length(v) <= 20 && is.null(dim(v)),
                 logical(1))
  a[keep]
}

convert_crosspred <- function(cp, stem) {
  overall <- data.frame(
    predvar = cp$predvar,
    allfit = cp$allfit, allse = cp$allse,
    allRRfit = cp$allRRfit, allRRlow = cp$allRRlow, allRRhigh = cp$allRRhigh
  )
  write_csv_safe(overall, paste0(stem, "_overall.csv"))
  if (!is.null(cp$matRRfit)) {
    m <- cp$matRRfit
    long <- data.frame(
      predvar = rep(cp$predvar, times = ncol(m)),
      lag = rep(colnames(m), each = nrow(m)),
      RRfit = as.vector(m),
      RRlow = as.vector(cp$matRRlow),
      RRhigh = as.vector(cp$matRRhigh)
    )
    write_csv_safe(long, paste0(stem, "_lag_specific.csv"))
  }
}

convert_df <- function(x, stem) {
  write_csv_safe(x, paste0(stem, ".csv"))
  cum <- attr(x, "cumulative")
  if (is.data.frame(cum)) write_csv_safe(cum, paste0(stem, "_cumulative.csv"))
  lb <- attr(x, "lag_basis")
  if (is.matrix(lb)) {
    lbd <- as.data.frame(lb)
    names(lbd) <- paste0("basis", seq_len(ncol(lb)))
    write_csv_safe(cbind(lag = if (!is.null(x$lag) && length(x$lag) == nrow(lb)) x$lag else seq_len(nrow(lb)), lbd),
                   paste0(stem, "_lag_basis.csv"))
  }
  g <- attr(x, "gamma")
  V <- attr(x, "V_gamma")
  if (is.numeric(g) && is.matrix(V)) {
    cv <- data.frame(term = if (is.null(names(g))) paste0("b", seq_along(g)) else names(g),
                     coef = as.numeric(g))
    Vd <- as.data.frame(V)
    names(Vd) <- paste0("vcov_", cv$term)
    write_csv_safe(cbind(cv, Vd), paste0(stem, "_coef_vcov.csv"))
  }
  sa <- scalar_attrs(x)
  sa <- sa[setdiff(names(sa), c("lag_basis", "gamma", "V_gamma"))]
  if (length(sa)) {
    write_csv_safe(data.frame(attribute = names(sa),
                              value = vapply(sa, function(v) paste(v, collapse = "; "), character(1))),
                   paste0(stem, "_attributes.csv"))
  }
}

convert_object <- function(x, stem, depth = 0) {
  if (inherits(x, "crosspred")) return(convert_crosspred(x, stem))
  if (is.data.frame(x)) return(convert_df(x, stem))
  if (is.matrix(x) && (is.numeric(x) || is.character(x))) {
    d <- as.data.frame(x)
    if (!is.null(rownames(x))) d <- cbind(row = rownames(x), d)
    return(write_csv_safe(d, paste0(stem, ".csv")))
  }
  if (is.atomic(x) && length(x) <= 10000) {
    nm <- names(x)
    if (is.null(nm)) nm <- seq_along(x)
    return(write_csv_safe(data.frame(name = nm, value = as.vector(x)), paste0(stem, ".csv")))
  }
  if (is.list(x) && depth < 2 && !inherits(x, c("gam", "bam", "glm", "lm", "fixest"))) {
    nms <- names(x)
    if (is.null(nms)) nms <- paste0("item", seq_along(x))
    nms[nms == ""] <- paste0("item", which(nms == ""))
    # Collect scalars of a flat list into one name/value table.
    is_scalar <- vapply(x, function(v) is.atomic(v) && length(v) == 1, logical(1))
    if (any(is_scalar)) {
      write_csv_safe(data.frame(name = nms[is_scalar],
                                value = vapply(x[is_scalar], function(v) as.character(v), character(1))),
                     paste0(stem, "_values.csv"))
    }
    for (i in which(!is_scalar)) {
      convert_object(x[[i]], paste0(stem, "_", gsub("[^A-Za-z0-9_.-]", "_", nms[i])), depth + 1)
    }
    return(invisible(TRUE))
  }
  note_skip(stem, paste("object of class", paste(class(x), collapse = "/"), "not converted"))
}

# --- Walk the run folder -------------------------------------------------------

if (file.exists(file.path(src, "README.txt"))) copy_text(file.path(src, "README.txt"), "README.txt")

for (sub in c("log", "results", "models", "diagnostics", "scpc")) {
  d <- file.path(src, sub)
  if (!dir.exists(d)) next
  files <- list.files(d, recursive = TRUE, full.names = TRUE)
  for (f in files) {
    rel <- file.path(sub, sub(paste0(d, "/"), "", f, fixed = TRUE))
    ext <- tolower(tools::file_ext(f))
    if (ext %in% c("csv", "txt")) {
      copy_text(f, rel)
    } else if (ext == "rds") {
      if (sub == "models") next                      # fitted models: never exported
      if (file.exists(sub("\\.rds$", ".csv", f, ignore.case = TRUE))) next  # the run wrote a CSV copy
      if (file.size(f) > MAX_RDS_BYTES) { note_skip(f, "large .rds (diagnostics or model frame)"); next }
      obj <- tryCatch(readRDS(f), error = function(e) NULL)
      if (is.null(obj)) { note_skip(f, "could not be read or is empty"); next }
      convert_object(obj, sub("\\.rds$", "", rel, ignore.case = TRUE))
    }
  }
}

# A run folder that holds the C-SCPC output in a subfolder (conley_partial_out_check/<run>/scpc).
if (!length(written) && dir.exists(src)) {
  for (f in list.files(src, pattern = "\\.(csv|txt)$", recursive = TRUE, full.names = TRUE)) {
    copy_text(f, sub(paste0(src, "/"), "", f, fixed = TRUE))
  }
}

manifest <- c(
  sprintf("Public summary of run folder: %s", basename(src)),
  "Fitted models (.rds, several GB) and large diagnostic objects are not included.",
  "Small .rds result objects were converted to CSV (see summarise_run.R in code/00_release/).",
  "",
  "Files:", paste0("  ", sort(unique(written))),
  "",
  "Not exported:", if (length(skipped)) paste0("  ", sort(skipped)) else "  (none)"
)
writeLines(manifest, file.path(dst, "SUMMARY_CONTENTS.txt"))
cat(sprintf("  %s: %d files, %d skipped\n", basename(src), length(written), length(skipped)))
