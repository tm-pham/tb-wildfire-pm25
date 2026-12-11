# ==============================================================================
# write_run_readme()  — Save run-specific parameter README
# ==============================================================================
#
# Writes a comprehensive README.txt into a run output directory, documenting
# all user-configurable parameters for reproducibility. Called from each
# analysis script after configuration is set.
#
# Usage:
#   write_run_readme(
#     run_dir     = run_dirs$run_dir,
#     script_name = "run_spline_DLNM_pm25.R",
#     description = RUN_DESCRIPTION,
#     params      = list(
#       "PM25_SOURCE"   = PM25_SOURCE,
#       "MAX_LAG"       = MAX_LAG,
#       ...
#     ),
#     sections = list(
#       "Notes" = c("Stage A uses ...", "Stage B adds ...")
#     )
#   )
# ==============================================================================

#' Write a Comprehensive Run README
#'
#' Generates a README.txt inside an analysis run output directory, recording
#' all relevant parameters, environment settings, and optional free-text notes.
#'
#' @param run_dir     Character. Path to the run output directory (e.g.,
#'                    `run_dirs$run_dir`).
#' @param script_name Character. Name of the calling script (e.g.,
#'                    `"run_spline_DLNM_pm25.R"`).
#' @param description Character. One-line description of the run.
#' @param params      Named list of parameter values to record. Names become
#'                    the labels; values are coerced to character.
#' @param sections    Optional named list of character vectors for additional
#'                    sections (e.g., `list("Notes" = c("line1", "line2"))`).
#'
#' @return Invisible path to the written README file.
#' @export
write_run_readme <- function(run_dir,
                              script_name = NULL,
                              description = NULL,
                              params      = list(),
                              sections    = list()) {

  readme_path <- file.path(run_dir, "README.txt")
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")

  lines <- character()

  # --- Header ---
  lines <- c(lines,
    strrep("=", 72),
    "RUN README",
    strrep("=", 72),
    ""
  )

  # --- Metadata ---
  lines <- c(lines, sprintf("Created:       %s", timestamp))
  if (!is.null(script_name) && nzchar(script_name)) {
    lines <- c(lines, sprintf("Script:        %s", script_name))
  }
  run_id <- basename(run_dir)
  lines <- c(lines, sprintf("Run ID:        %s", run_id))
  if (!is.null(description) && nzchar(description)) {
    lines <- c(lines, "", "Description:", sprintf("  %s", description))
  }

  # --- Parameters ---
  if (length(params) > 0) {
    lines <- c(lines, "",
      strrep("-", 72),
      "PARAMETERS",
      strrep("-", 72)
    )

    # Determine column width for alignment
    max_name_len <- max(nchar(names(params)))

    for (nm in names(params)) {
      val <- params[[nm]]
      # Format the value
      if (is.null(val)) {
        val_str <- "NULL"
      } else if (is.logical(val)) {
        val_str <- ifelse(val, "TRUE", "FALSE")
      } else if (is.numeric(val) && length(val) == 1) {
        val_str <- as.character(val)
      } else if (is.character(val) && length(val) == 1) {
        val_str <- val
      } else {
        # Multi-element: paste with commas
        val_str <- paste(val, collapse = ", ")
      }

      padding <- strrep(" ", max_name_len - nchar(nm))
      lines <- c(lines, sprintf("  %s%s = %s", nm, padding, val_str))
    }
  }

  # --- Additional sections ---
  if (length(sections) > 0) {
    for (sec_name in names(sections)) {
      lines <- c(lines, "",
        strrep("-", 72),
        toupper(sec_name),
        strrep("-", 72)
      )
      for (line in sections[[sec_name]]) {
        lines <- c(lines, sprintf("  %s", line))
      }
    }
  }

  # --- Footer ---
  lines <- c(lines, "",
    strrep("=", 72),
    sprintf("End of README — generated %s", timestamp),
    strrep("=", 72)
  )

  writeLines(lines, readme_path)
  cat(sprintf("README written: %s\n", readme_path))
  invisible(readme_path)
}


#' Append a section to an existing run README.
#'
#' Useful for recording values that are only known AFTER the data is loaded
#' (e.g. the actual date range / row count of the cleaned panel), without
#' having to delay the initial write_run_readme() call.
#'
#' @param run_dir Path to the run directory containing README.txt.
#' @param section_name Section heading.
#' @param lines Character vector of body lines.
#' @export
append_run_readme_section <- function(run_dir, section_name, lines) {
  readme_path <- file.path(run_dir, "README.txt")
  if (!file.exists(readme_path)) {
    warning("README not found at: ", readme_path, " — skipping append.")
    return(invisible(NULL))
  }
  block <- c("",
    strrep("-", 72),
    toupper(section_name),
    strrep("-", 72),
    paste0("  ", lines)
  )
  cat(paste0(block, collapse = "\n"), "\n",
      file = readme_path, append = TRUE, sep = "")
  invisible(readme_path)
}


#' Build a "Data extent" line block from a panel data frame.
#'
#' Returns a character vector summarizing the actual date range, number of
#' observations, and number of unique municipalities found in `data`. Pass
#' the result to `append_run_readme_section()`.
#'
#' @param data Data frame containing at least `date_month` and (optionally)
#'   `code_municip`.
#' @export
summarize_data_extent <- function(data) {
  stopifnot("date_month" %in% names(data))
  dr <- range(data$date_month, na.rm = TRUE)
  out <- c(
    sprintf("Actual date range : %s to %s",
            as.character(dr[1]), as.character(dr[2])),
    sprintf("Observations      : %d", nrow(data))
  )
  if ("code_municip" %in% names(data)) {
    out <- c(out, sprintf("Municipalities    : %d",
                          length(unique(data$code_municip))))
  }
  out
}
