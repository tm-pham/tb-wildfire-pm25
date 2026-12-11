# ==============================================================================
# Project: TB air pollution — NEGATIVE CONTROL OUTCOME sensitivity analysis
# Author: Thi Mui Pham
# Title: Create appendicitis panel regression data (negative control outcome)
#        — CSV / TabNet route
# ------------------------------------------------------------------------------
# Description:
# Builds the analysis-ready panel for the appendicitis NEGATIVE CONTROL OUTCOME
# (NCO) check on the wildfire-PM2.5 -> TB notification study, FROM A DATASUS
# TabNet CSV export (municipality x month wide table of appendicitis
# hospitalizations). This is the manual alternative to the programmatic
# microdatasus pull in code/02_data_processing/02_fetch_appendicitis_SIH.R;
# both write the SAME canonical monthly file the NCO analysis consumes:
#   data/processed/SIH_RD/appendicitis_municip_monthly.rds
#     Schema: code_municip (integer, 6-digit IBGE) | date_month (Date) |
#             appendicitis_cases (integer)
#
# Two stages (mirrors 11_prepare_dengue_nco_panel_data.R):
#
#   STAGE 1 (parse the wide CSV -> long monthly series)
#     Reads data/raw/Appendicitis_SUS/appendicitis_SUS.csv: a ";"-separated,
#     Latin-1, municipality (rows) x "YYYY/Mon" (columns) count table where the
#     TabNet zero marker "-" denotes a true zero. Melts to long, harmonises the
#     municipality label to the 6-digit IBGE code, parses the month headers, and
#     keeps the positive (muni, month) counts (absence == 0 is restored at the
#     join, matching the dengue/leprosy NCO convention).
#     Records coverage_start / coverage_end attributes (the first/last month the
#     export actually covers) so the join can fill NA -> 0 ONLY within coverage.
#
#   STAGE 2 (panel merge, coverage-aware)
#     Left-joins the counts onto the GFED-fire panel
#     (brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds), which already
#     carries every exposure lag, climate covariate, fixed-effect, offset and
#     lat/lon column. Within the SIH coverage window an absent (muni, month) is
#     a true zero (NA -> 0); BEFORE coverage the outcome is genuinely unknown
#     (NA, NOT zero — see COVERAGE NOTE below).
#     Output: data/processed/panel_regression_data/
#               brazil_appendicitis_pm25_GFED_fire_collapsed_analysis_data.rds
#
# COVERAGE NOTE (the appendicitis-specific gotcha; differs from dengue/leprosy):
#   SINAN dengue/leprosy cover the full 2003-2023 study window, so NA -> 0 after
#   the join is correct everywhere. SIH-RD appendicitis counts in this export
#   begin in 2007-07. Filling NA -> 0 across 2003-01 .. 2007-06 would invent
#   ~4.5 years of spurious "zero hospitalization" months for every municipality
#   and bias the NCO. The fill is therefore bounded below by coverage_start; the
#   analysis script restricts the outcome window to the coverage period.
#
# DATA-QUALITY GATE (why this script may refuse your CSV):
#   A clean TabNet CSV download is a strict rectangle: one header row of month
#   columns + one row per municipality, "-" for zero. If the file was instead
#   produced by COPYING the rendered TabNet results page (or a translated
#   browser view), it arrives word-wrapped and truncated: long rows are elided
#   with a literal "..." marker, numbers get split by spaces ("7 286" = 7286),
#   and rows have inconsistent column counts. Such a file CANNOT be parsed into
#   reliable monthly counts, so read_appendicitis_tabnet() validates structure
#   up front and STOPS with guidance rather than silently producing garbage.
#   Fix: re-export with TabNet's "Copia como .CSV" / file-download link (keep
#   the page in Portuguese; do not copy the on-screen table).
# ==============================================================================

remove(list = ls())

# ==============================================================================
# 0. SETUP
# ==============================================================================

PM25_SOURCE <- Sys.getenv("PM25_SOURCE", unset = "GFED_fire")
Sys.setenv(PM25_SOURCE = PM25_SOURCE)

source(here::here("00_config/init.R"))

library(data.table)

# ==============================================================================
# USER CONFIGURATION
# ==============================================================================

# Wide TabNet export (municipality x month counts of appendicitis admissions).
RAW_CSV <- file.path(DATA_RAW, "Appendicitis_SUS", "appendicitis_SUS.csv")

# Maximum tolerated fraction of municipalities whose monthly values do not sum
# to the export's own "Total" column. A clean export is internally consistent
# (fraction ~ 0); a larger fraction signals corruption and aborts the build.
MAX_TOTAL_MISMATCH_FRAC <- 0.005

processed_dir <- file.path(DATA_PROCESSED, "SIH_RD")
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)

cat("==============================================================\n")
cat("CREATE APPENDICITIS NCO PANEL DATA (CSV / TabNet route)\n")
cat("  PM2.5 source: ", PM25_SOURCE, "\n")
cat("  Raw CSV:      ", RAW_CSV, "\n")
cat("  Started:      ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. HELPERS
# ==============================================================================

# Portuguese (TabNet default) + English month abbreviations -> month number.
# Keyed on the lower-cased first three letters of the month token, so both
# "2007/Jul" and a translated "2007/Jul"/"2010/Mai"/"2010/May" resolve.
.MONTH_LUT <- c(
    jan = 1L, fev = 2L, mar = 3L, abr = 4L, mai = 5L, jun = 6L,
    jul = 7L, ago = 8L, set = 9L, out = 10L, nov = 11L, dez = 12L,  # Portuguese
    feb = 2L, apr = 4L, may = 5L, aug = 8L, sep = 9L, oct = 10L, dec = 12L  # English
)

# Parse a "YYYY/Mon" header token to the first-of-month Date (NA if unrecognised).
parse_year_month <- function(tok) {
    tok <- gsub("\\s+", "", tok)                      # drop any wrap spaces
    yr  <- suppressWarnings(as.integer(substr(tok, 1, 4)))
    mab <- tolower(substr(sub("^[0-9]{4}/", "", tok), 1, 3))
    mo  <- .MONTH_LUT[mab]
    if (is.na(yr) || is.na(mo)) return(as.Date(NA))
    as.Date(sprintf("%04d-%02d-01", yr, mo[[1]]))
}

# Read a DataSUS TabNet appendicitis CSV into a clean rectangular data.table of
# character cells (header + municipality rows only; the column-totals row and
# any source-note footer lines are dropped). Aborts on the corruption signatures
# of a copied rendered page (see DATA-QUALITY GATE above).
read_appendicitis_tabnet <- function(path) {
    if (!file.exists(path)) stop(sprintf("Appendicitis CSV not found: %s", path))
    lines <- readLines(path, encoding = "latin1", warn = FALSE)
    lines <- lines[nzchar(trimws(lines))]             # drop blank lines

    # GATE 1 — literal "..." == a copied/truncated rendered page, not a download.
    ell <- grep("...", lines, fixed = TRUE)
    if (length(ell) > 0L) {
        stop(sprintf(paste0(
            "Appendicitis CSV looks like a COPY of the rendered TabNet page, not a CSV download.\n",
            "  %d line(s) contain a literal '...' truncation marker (first at line %d).\n",
            "  Truncated rows have lost an unknown number of monthly values and cannot be\n",
            "  realigned. Re-export from DataSUS TabNet via the 'Copia como .CSV' /\n",
            "  file-download link (keep the page in Portuguese; do NOT copy the on-screen\n",
            "  table), then re-run this script."),
            length(ell), ell[1]))
    }

    # Locate the header (first line carrying YYYY/Mon month columns) and the
    # municipality data rows (lines whose first field is a 6+ digit code).
    hdr_idx <- which(grepl("[0-9]{4}/[A-Za-z]", lines))[1]
    if (is.na(hdr_idx)) stop("No header row with 'YYYY/Mon' month columns found in the CSV.")
    is_data    <- grepl('^"?\\s*[0-9]{6}', lines) & (seq_along(lines) > hdr_idx)
    data_lines <- lines[is_data]
    if (length(data_lines) == 0L)
        stop("No municipality data rows (lines starting with a 6-digit code) found in the CSV.")

    # GATE 2 — strict rectangle: every data row must match the header field count.
    semis     <- function(s) lengths(gregexpr(";", s, fixed = TRUE))
    hdr_semis <- semis(lines[hdr_idx])
    bad       <- which(semis(data_lines) != hdr_semis)
    if (length(bad) > 0L) {
        stop(sprintf(paste0(
            "Appendicitis CSV is ragged: %d of %d municipality rows have a different column\n",
            "  count than the header (header = %d fields). This is the signature of a\n",
            "  word-wrapped / truncated export. Example offending row: '%s'.\n",
            "  Re-export via TabNet's 'Copia como .CSV' link, then re-run this script."),
            length(bad), length(data_lines), hdr_semis + 1L,
            substr(trimws(data_lines[bad[1]]), 1, 60)))
    }

    # Safe to parse the reconstructed clean rectangle.
    data.table::fread(
        text = c(lines[hdr_idx], data_lines),
        sep = ";", header = TRUE, colClasses = "character",
        encoding = "Latin-1", na.strings = character(0), showProgress = FALSE
    )
}


# ==============================================================================
# 2. STAGE 1 — PARSE THE WIDE CSV INTO A LONG MONTHLY SERIES
# ==============================================================================

cat("Reading and validating the TabNet CSV...\n")
wide <- read_appendicitis_tabnet(RAW_CSV)

# --- Municipality code from the first (label) column ------------------------ #
# Cells look like "110001 ALTA FLORESTA D'OESTE"; take the leading digit run and
# its first 6 characters (= 7-digit IBGE code minus its check digit). Drops any
# non-municipality label row (e.g. an "Ignorado"/blank summary line).
label_col <- names(wide)[1]
code_raw  <- sub('^\\D*([0-9]+).*$', "\\1", wide[[label_col]])
wide[, code_municip := suppressWarnings(as.integer(substr(code_raw, 1, 6)))]
n_dropped_code <- sum(is.na(wide$code_municip))
if (n_dropped_code > 0L)
    cat(sprintf("  Dropped %d row(s) without a parseable 6-digit municipality code.\n",
                n_dropped_code))
wide <- wide[!is.na(code_municip)]

# --- Month columns ---------------------------------------------------------- #
month_cols <- grep("^[0-9]{4}/", names(wide), value = TRUE)
if (length(month_cols) == 0L) stop("No 'YYYY/Mon' month columns detected after parsing.")
if (anyDuplicated(month_cols) > 0L)
    stop("Duplicate month columns in the header (appended/garbage blocks?). Re-export cleanly.")

month_dates <- as.Date(vapply(month_cols, parse_year_month, as.Date(NA)),
                       origin = "1970-01-01")
if (any(is.na(month_dates))) {
    stop(sprintf("Unrecognised month label(s): %s",
                 paste(month_cols[is.na(month_dates)], collapse = ", ")))
}
names(month_dates) <- month_cols
coverage_start <- min(month_dates)
coverage_end   <- max(month_dates)
cat(sprintf("  Parsed %d month columns spanning %s .. %s.\n",
            length(month_cols), coverage_start, coverage_end))

# --- Cell parser: "-"/"" -> 0; integers -> integer; else -> NA (flagged) ---- #
parse_count <- function(x) {
    v <- trimws(x)
    v[v %in% c("-", "")] <- "0"
    suppressWarnings(as.integer(v))
}

# --- Optional internal-consistency check against the export's Total column -- #
total_col <- grep("^total$", names(wide), ignore.case = TRUE, value = TRUE)
if (length(total_col) >= 1L) {
    total_col <- total_col[1]
    row_sum   <- rowSums(
        vapply(month_cols, function(cc) parse_count(wide[[cc]]), numeric(nrow(wide))),
        na.rm = TRUE
    )
    total_val <- parse_count(wide[[total_col]])
    cmp       <- !is.na(total_val)
    mismatch  <- sum(row_sum[cmp] != total_val[cmp])
    frac      <- if (sum(cmp) > 0L) mismatch / sum(cmp) else 0
    cat(sprintf("  Total-column check: %d / %d municipalities mismatch sum(months) (%.2f%%).\n",
                mismatch, sum(cmp), 100 * frac))
    if (frac > MAX_TOTAL_MISMATCH_FRAC) {
        stop(sprintf(paste0(
            "Internal-consistency check failed: %.1f%% of municipalities have monthly values\n",
            "  that do not sum to their own 'Total' column (tolerance %.1f%%). The export's\n",
            "  numbers are corrupted (e.g. word-wrap split a count like '7 286' = 7286).\n",
            "  Re-export via TabNet's 'Copia como .CSV' link, then re-run this script."),
            100 * frac, 100 * MAX_TOTAL_MISMATCH_FRAC))
    }
}

# --- Melt to long ----------------------------------------------------------- #
long <- data.table::melt(
    wide[, c("code_municip", month_cols), with = FALSE],
    id.vars = "code_municip", measure.vars = month_cols,
    variable.name = "month_col", value.name = "raw_val", variable.factor = FALSE
)
long[, appendicitis_cases := parse_count(raw_val)]

# Any cell that is neither "-"/"" nor a clean integer is corruption.
n_bad_cell <- sum(is.na(long$appendicitis_cases))
if (n_bad_cell > 0L) {
    examples <- unique(long$raw_val[is.na(long$appendicitis_cases)])
    stop(sprintf(paste0(
        "%d cell(s) are neither '-' nor an integer (e.g. %s). The export's numbers are\n",
        "  corrupted (word-wrap likely split a count). Re-export via 'Copia como .CSV'."),
        n_bad_cell, paste(utils::head(examples, 5), collapse = ", ")))
}

long[, date_month := month_dates[month_col]]

# Collapse to (code_municip, date_month) and keep positive counts only; absence
# is restored as 0 at the join (coverage-bounded), matching dengue/leprosy.
appendicitis_municip_monthly <- long[
    , .(appendicitis_cases = sum(appendicitis_cases, na.rm = TRUE)),
    by = .(code_municip, date_month)
][appendicitis_cases > 0L]
setorder(appendicitis_municip_monthly, code_municip, date_month)

attr(appendicitis_municip_monthly, "outcome")        <- "appendicitis_cases"
attr(appendicitis_municip_monthly, "source")         <- "DataSUS TabNet CSV (SIH-RD hospitalizations)"
attr(appendicitis_municip_monthly, "coverage_start") <- coverage_start
attr(appendicitis_municip_monthly, "coverage_end")   <- coverage_end

monthly_file <- file.path(processed_dir, "appendicitis_municip_monthly.rds")
saveRDS(appendicitis_municip_monthly, monthly_file)

cat("\n--- Appendicitis municipality-month series ---\n")
cat(sprintf("  Rows (positive):  %s\n", format(nrow(appendicitis_municip_monthly), big.mark = ",")))
cat(sprintf("  Municipalities:   %d\n", length(unique(appendicitis_municip_monthly$code_municip))))
cat(sprintf("  Coverage:         %s .. %s\n", coverage_start, coverage_end))
cat(sprintf("  Total cases:      %s\n",
            format(sum(appendicitis_municip_monthly$appendicitis_cases), big.mark = ",")))
cat(sprintf("  Saved:            %s\n", monthly_file))


# ==============================================================================
# 3. STAGE 2 — MERGE ONTO THE GFED-FIRE PANEL (coverage-aware)
# ==============================================================================

panel_file <- file.path(DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA)
if (!file.exists(panel_file)) {
    cat(sprintf(paste0(
        "\nGFED panel not found (%s).\nStage 1 output (%s) is still saved; the appendicitis NCO ",
        "analysis script joins it at load time.\n"),
        basename(panel_file), basename(monthly_file)))
    cat("\n==============================================================\n")
    cat("APPENDICITIS MUNI-MONTH SERIES READY (panel merge skipped)\n")
    cat("==============================================================\n")
    quit(save = "no", status = 0)
}

cat("\nLoading GFED-fire panel:", REGRESSION_DATA, "\n")
panel_data <- readRDS(panel_file)
cat(sprintf("  Panel: %s rows x %d cols\n",
            format(nrow(panel_data), big.mark = ","), ncol(panel_data)))

# Match join-key types (6-digit integer code_municip, Date month).
panel_data$code_municip <- as.integer(as.character(panel_data$code_municip))
appx_join <- copy(appendicitis_municip_monthly)
appx_join[, code_municip := as.integer(code_municip)]

# Coverage-aware fill: NA -> 0 only within [coverage_start, coverage_end];
# outside coverage the outcome is unknown (NA), never an invented zero.
panel_data <- panel_data |>
    dplyr::left_join(appx_join, by = c("code_municip", "date_month")) |>
    dplyr::mutate(appendicitis_cases = dplyr::if_else(
        date_month >= coverage_start & date_month <= coverage_end,
        tidyr::replace_na(as.integer(appendicitis_cases), 0L),
        NA_integer_
    ))

n_cov     <- sum(panel_data$date_month >= coverage_start & panel_data$date_month <= coverage_end)
n_nonzero <- sum(panel_data$appendicitis_cases > 0, na.rm = TRUE)
cat(sprintf("  In-coverage rows: %s of %s; non-zero outcome rows: %s\n",
            format(n_cov, big.mark = ","), format(nrow(panel_data), big.mark = ","),
            format(n_nonzero, big.mark = ",")))

output_file <- file.path(
    DATA_PROCESSED, "panel_regression_data",
    sprintf("brazil_appendicitis_pm25_%s_collapsed_analysis_data.rds", PM25_SOURCE)
)
attr(panel_data, "outcome")        <- "appendicitis_cases"
attr(panel_data, "coverage_start") <- coverage_start
attr(panel_data, "coverage_end")   <- coverage_end
saveRDS(panel_data, output_file)

cat(sprintf("\n  Saved: %s rows x %d cols to %s\n",
            format(nrow(panel_data), big.mark = ","), ncol(panel_data),
            basename(output_file)))

cat("\n==============================================================\n")
cat("APPENDICITIS NCO PANEL DATA READY\n")
cat(sprintf("  Outcome panel:  %s\n", basename(output_file)))
cat(sprintf("  Monthly series: %s\n", basename(monthly_file)))
cat("==============================================================\n")
