# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fetch leprosy (hanseniase) notifications from SINAN-HANS for the
#        negative-control / mechanism-corroboration sensitivity analysis
# ---------------------------------------------------------------------------- #
# Description:
# Pulls SINAN-HANS national year-files (HANSBR<YY>.dbc) directly from the
# DataSUS FTP via curl, parses them with read.dbc, and aggregates to
# municipality-of-residence (ID_MN_RESI, 6-digit IBGE) x month for 2003-2023.
#
# SINAN-HANS holds only leprosy, so no ICD filter is needed. Cases are dated
# by DT_DIAG (diagnosis), or DT_NOTIFIC (notification) when DT_DIAG is
# missing, as for the TB outcome (00_tb_incidence_dt_diag.R).
#
# Per-year shards are cached as data/raw/SINAN_HANS/hans_<year>.parquet and
# skipped on re-runs. Files come from FINAIS/, or PRELIM/ for recent years
# that are not yet final.
#
# Final processed monthly file (used by the leprosy NCO analysis):
#   data/processed/SINAN_HANS/leprosy_municip_monthly.rds
# Schema: code_municip (integer, 6-digit IBGE) | date_month (Date) |
#         leprosy_cases (integer)
# ============================================================================ #

source(here::here("00_config/init.R"))

library(read.dbc)
library(curl)
library(data.table)
library(arrow)

# ---------------------------------------------------------------------------- #
# 1. SETUP
# ---------------------------------------------------------------------------- #

YEARS <- 2003:2023

raw_dir       <- file.path(DATA_RAW, "SINAN_HANS")
processed_dir <- file.path(DATA_PROCESSED, "SINAN_HANS")
fail_log      <- file.path(raw_dir, "fetch_failures.txt")

dir.create(raw_dir,       recursive = TRUE, showWarnings = FALSE)
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)

FTP_FINAIS <- "ftp://ftp.datasus.gov.br/dissemin/publicos/SINAN/DADOS/FINAIS"
FTP_PRELIM <- "ftp://ftp.datasus.gov.br/dissemin/publicos/SINAN/DADOS/PRELIM"


# ---------------------------------------------------------------------------- #
# 2. FETCH ONE YEAR
# ---------------------------------------------------------------------------- #
# Returns counts by (code_municip, date_month), or NULL when the year is empty.

pull_leprosy_year <- function(year) {
    yy <- sprintf("%02d", year %% 100)
    fname <- sprintf("HANSBR%s.dbc", yy)
    tmp <- tempfile(fileext = ".dbc")
    on.exit(unlink(tmp), add = TRUE)

    source_label <- NA_character_
    for (base in c(FTP_FINAIS, FTP_PRELIM)) {
        url <- sprintf("%s/%s", base, fname)
        ok <- tryCatch({
            curl_download(url, tmp, mode = "wb", quiet = TRUE)
            TRUE
        }, error = function(e) FALSE)
        if (ok && file.info(tmp)$size > 0) {
            source_label <- if (identical(base, FTP_FINAIS)) "FINAIS" else "PRELIM"
            break
        }
    }
    if (is.na(source_label)) {
        stop(sprintf("HANSBR%s.dbc not found on FINAIS or PRELIM", yy))
    }
    message(sprintf("  -> served from %s", source_label))

    raw <- read.dbc::read.dbc(tmp)
    dt <- as.data.table(raw)

    # Some years omit DT_DIAG.
    keep <- intersect(c("DT_DIAG", "DT_NOTIFIC", "ID_MN_RESI"), names(dt))
    dt <- dt[, ..keep]

    dt[, dt_diag_chr   := if ("DT_DIAG"   %in% names(dt)) as.character(DT_DIAG)   else NA_character_]
    dt[, dt_notif_chr  := if ("DT_NOTIFIC" %in% names(dt)) as.character(DT_NOTIFIC) else NA_character_]
    dt[, date_field    := fifelse(!is.na(dt_diag_chr) & nzchar(dt_diag_chr),
                                  dt_diag_chr, dt_notif_chr)]

    # Dates are YYYY-MM-DD, but some older years use YYYYMMDD.
    parsed <- suppressWarnings(as.Date(dt$date_field))
    needs_alt <- is.na(parsed) & !is.na(dt$date_field) & nzchar(dt$date_field)
    if (any(needs_alt)) {
        parsed[needs_alt] <- suppressWarnings(
            as.Date(dt$date_field[needs_alt], format = "%Y%m%d")
        )
    }
    dt[, date_parsed := parsed]
    dt[, date_month := as.IDate(
        paste0(format(date_parsed, "%Y-%m"), "-01")
    )]

    dt[, code_municip := suppressWarnings(as.integer(as.character(ID_MN_RESI)))]
    dt <- dt[!is.na(code_municip) & !is.na(date_month)]
    if (nrow(dt) == 0) return(NULL)

    # Restrict to the analysis calendar year so a stray off-year row from
    # a corrupted DT_DIAG cannot end up in the wrong shard.
    dt <- dt[year(date_month) == year]
    if (nrow(dt) == 0) return(NULL)

    agg <- dt[, .(leprosy_cases = .N), by = .(code_municip, date_month)]

    # ID_MN_RESI is the 6-digit IBGE code. 7-digit codes would break the join
    # with the TB panel.
    stopifnot(
        max(nchar(as.character(agg$code_municip)), na.rm = TRUE) == 6
    )

    agg
}


# ---------------------------------------------------------------------------- #
# 3. LOOP OVER YEARS, CACHE EACH TO PARQUET
# ---------------------------------------------------------------------------- #

failures <- character()
for (yr in YEARS) {
    shard <- file.path(raw_dir, sprintf("hans_%d.parquet", yr))
    if (file.exists(shard)) next

    message(sprintf("[%d] fetching HANSBR%02d.dbc ...", yr, yr %% 100))
    res <- tryCatch(
        pull_leprosy_year(yr),
        error = function(e) {
            msg <- sprintf("%d: %s", yr, conditionMessage(e))
            message(msg)
            failures <<- c(failures, msg)
            NULL
        }
    )
    if (!is.null(res) && nrow(res) > 0) {
        write_parquet(res, shard)
    } else {
        # Empty marker so subsequent runs skip this year.
        write_parquet(
            data.table(code_municip  = integer(0),
                       date_month    = as.IDate(character(0)),
                       leprosy_cases = integer(0)),
            shard
        )
    }
}

if (length(failures) > 0) {
    writeLines(failures, fail_log)
    message(sprintf("Wrote %d failure entries to %s", length(failures), fail_log))
}


# ---------------------------------------------------------------------------- #
# 4. COMBINE SHARDS -> MUNI-MONTH PANEL
# ---------------------------------------------------------------------------- #
# Shards are disjoint by year, so the sum below should not change any count.

leprosy_municip_monthly <- open_dataset(raw_dir) |>
    collect() |>
    as.data.table()

if (nrow(leprosy_municip_monthly) == 0) {
    stop("No data fetched. Check FTP connectivity and the failure log.")
}

leprosy_municip_monthly <- leprosy_municip_monthly[
    , .(leprosy_cases = sum(leprosy_cases, na.rm = TRUE)),
    by = .(code_municip, date_month)
]

leprosy_municip_monthly[, date_month := as.Date(date_month)]
setorder(leprosy_municip_monthly, code_municip, date_month)

out_file <- file.path(processed_dir, "leprosy_municip_monthly.rds")
saveRDS(leprosy_municip_monthly, out_file)

cat("\n==============================================================\n")
cat("Leprosy (hanseniase) SINAN-HANS pull complete.\n")
cat(sprintf("  Rows:           %s\n",
            format(nrow(leprosy_municip_monthly), big.mark = ",")))
cat(sprintf("  Municipalities: %d\n",
            length(unique(leprosy_municip_monthly$code_municip))))
cat(sprintf("  Date range:     %s .. %s\n",
            min(leprosy_municip_monthly$date_month),
            max(leprosy_municip_monthly$date_month)))
cat(sprintf("  Total cases:    %s\n",
            format(sum(leprosy_municip_monthly$leprosy_cases),
                   big.mark = ",")))
cat(sprintf("  Saved to:       %s\n", out_file))
cat("==============================================================\n")
