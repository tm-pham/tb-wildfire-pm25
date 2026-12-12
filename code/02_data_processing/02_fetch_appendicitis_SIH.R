# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fetch appendicitis hospitalizations (SIH-RD, ICD-10 K35.x) for the
#        negative-control-outcome (NCO) sensitivity analysis
# ---------------------------------------------------------------------------- #
# Description:
# Pulls SIH-RD admissions from DataSUS with microdatasus, keeps primary
# diagnosis (DIAG_PRINC) acute appendicitis (ICD-10 K35, stored without the
# decimal), and aggregates to municipality of residence x month for 2003-2023,
# all 27 UFs.
#
# Fetches one UF x month at a time from the raw files (process_sih() is
# skipped, see section 3). Each UF x month is cached as parquet at
#   data/raw/SIH_RD/{uf}_{year}_{mm}.parquet
# A re-run skips cached shards. Failed or empty fetches are not written, so a
# re-run retries them.
#
# Output (used by the NCO analysis script):
#   data/processed/SIH_RD/appendicitis_municip_monthly.rds
# Schema: code_municip (integer, 6-digit IBGE) | date_month (Date) |
#         appendicitis_cases (integer)
# ============================================================================ #

source(here::here("00_config/init.R"))

library(microdatasus)
library(data.table)
library(arrow)

# ---------------------------------------------------------------------------- #
# 1. SETUP
# ---------------------------------------------------------------------------- #

ufs <- c("AC","AL","AM","AP","BA","CE","DF","ES","GO","MA","MG",
         "MS","MT","PA","PB","PE","PI","PR","RJ","RN","RO","RR",
         "RS","SC","SE","SP","TO")

# 2024 files are fetched only for late-2023 admissions processed in 2024.
# Output is clipped to <= 2023-12.
YEARS <- 2003:2024

raw_dir       <- file.path(DATA_RAW, "SIH_RD")
processed_dir <- file.path(DATA_PROCESSED, "SIH_RD")
fail_log      <- file.path(raw_dir, "fetch_failures.txt")

dir.create(raw_dir,       recursive = TRUE, showWarnings = FALSE)
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)

# The DataSUS FTP drops or truncates downloads under load, so each fetch is
# retried with linear backoff.
MAX_TRIES   <- 3
RETRY_SLEEP <- 30   # base seconds, multiplied by the attempt number
FETCH_SLEEP <- 1    # pause between month fetches (seconds)

# The default 60 s timeout is too short for the largest state files on a slow FTP.
options(timeout = max(300, getOption("timeout")))

# Remove *.tmp files left by an interrupted write.
invisible(file.remove(list.files(raw_dir, pattern = "\\.parquet\\.tmp$",
                                 full.names = TRUE)))

# The script can be stopped and re-run at any time. Completed months are skipped.
n_have <- length(list.files(raw_dir, pattern = "\\.parquet$"))
if (n_have > 0) {
    message(sprintf("Resuming: %d of %d UF-month shards already on disk.",
                    n_have, length(ufs) * length(YEARS) * 12L))
}


# ---------------------------------------------------------------------------- #
# 2. ROBUSTNESS HELPERS
# ---------------------------------------------------------------------------- #

# Retry a thunk with linear backoff. Re-raises the last error after MAX_TRIES.
with_retries <- function(thunk, label) {
    for (attempt in seq_len(MAX_TRIES)) {
        res <- tryCatch(thunk(), error = function(e) e)
        if (!inherits(res, "error")) return(res)
        if (attempt < MAX_TRIES) {
            wait <- RETRY_SLEEP * attempt
            message(sprintf("  [%s] attempt %d/%d failed: %s; retrying in %ds",
                            label, attempt, MAX_TRIES, conditionMessage(res), wait))
            Sys.sleep(wait)
        } else {
            stop(res)   # exhausted -> propagate to the loop's tryCatch
        }
    }
}

# Write to a temp file then rename, so an interrupted write leaves no partial shard.
write_parquet_atomic <- function(x, path) {
    tmp <- paste0(path, ".tmp")
    write_parquet(x, tmp)
    if (!file.rename(tmp, path)) {
        file.remove(tmp)
        stop(sprintf("could not rename %s -> %s", tmp, path))
    }
}

# Sentinel for a failed fetch. Failed shards are not written.
FETCH_FAILED <- structure(list(), class = "fetch_failed")


# ---------------------------------------------------------------------------- #
# 3. FETCH ONE UF x MONTH -> (code_municip, date_month, appendicitis_cases)
# ---------------------------------------------------------------------------- #
#   * One month per call. A full-year fetch binds 12 monthly files, and SIH-RD
#     column types change between months in some years (INSC_PN in 2004/2006,
#     NUM_PROC in 2009), which gives a vctrs "Can't combine" error.
#   * process_sih() is skipped. It fails on an invalid multibyte string in
#     GESTOR_CPF in some files (e.g. ES 2003). Only three raw fields are needed.
#
# A real UF-month has tens of thousands of admissions, so an empty raw fetch is
# a dropped download and triggers a retry. A valid fetch with no K35 cases
# returns a 0-row table, which is cached.

pull_appendicitis_uf_month <- function(uf, year, mo) {
    raw <- fetch_datasus(
        year_start = year, month_start = mo,
        year_end   = year, month_end   = mo,
        uf                 = uf,
        information_system = "SIH-RD"
    )
    if (is.null(raw) || nrow(raw) == 0) {
        stop("empty fetch (dropped/truncated download)")
    }
    dt <- as.data.table(raw)

    # Coerce to character in case fields come back as factors.
    diag  <- as.character(dt$DIAG_PRINC)   # ICD-10, decimal stripped
    inter <- as.character(dt$DT_INTER)     # admission date, YYYYMMDD
    munic <- as.character(dt$MUNIC_RES)    # 6-digit IBGE residence code; matches
                                           # code_municip in the TB panel

    keep <- grepl("^K35", diag)            # ICD-10 K35.x = acute appendicitis

    # Collapse admission date to first of month.
    out <- data.table(
        code_municip = suppressWarnings(as.integer(munic[keep])),
        date_month   = as.IDate(paste0(substr(inter[keep], 1, 6), "01"),
                                format = "%Y%m%d")
    )
    out <- out[!is.na(code_municip) & !is.na(date_month)]

    # Returns a 0-row table (correct schema) for an appendicitis-free month.
    out[, .(appendicitis_cases = .N), by = .(code_municip, date_month)]
}


# ---------------------------------------------------------------------------- #
# 4. LOOP: CACHE PER UF x MONTH TO PARQUET (RESUMABLE)
# ---------------------------------------------------------------------------- #

failures <- character()
for (uf in ufs) {
    for (yr in YEARS) {
        for (mo in 1:12) {
            shard <- file.path(raw_dir, sprintf("%s_%d_%02d.parquet", uf, yr, mo))
            if (file.exists(shard)) next

            label <- sprintf("%s %d-%02d", uf, yr, mo)
            message(sprintf("[%s] fetching...", label))

            res <- tryCatch(
                with_retries(function() pull_appendicitis_uf_month(uf, yr, mo),
                             label),
                error = function(e) {
                    msg <- sprintf("%s: %s", label, conditionMessage(e))
                    message(msg)
                    failures <<- c(failures, msg)
                    FETCH_FAILED
                }
            )

            # Failed fetches are not cached, so a re-run retries them.
            if (inherits(res, "fetch_failed")) next

            # A write error on one shard is logged and does not stop the loop.
            tryCatch(
                write_parquet_atomic(res, shard),
                error = function(e) {
                    msg <- sprintf("%s (write): %s", label, conditionMessage(e))
                    message(msg)
                    failures <<- c(failures, msg)
                }
            )

            if (FETCH_SLEEP > 0) Sys.sleep(FETCH_SLEEP)
        }
    }
}

if (length(failures) > 0) {
    writeLines(failures, fail_log)
    message(sprintf("Wrote %d failure entries to %s", length(failures), fail_log))
}


# ---------------------------------------------------------------------------- #
# 5. COMBINE SHARDS -> MUNI-MONTH PANEL
# ---------------------------------------------------------------------------- #
# Each shard is one processing-month file, but rows are keyed by admission
# month (DT_INTER), so one admission month can appear in several shards.
# Summing by (code_municip, date_month) combines them. Each AIH appears once.
#
# Shards are read one by one rather than with open_dataset(), so a corrupt
# shard is skipped instead of failing the whole combine.

shard_files <- list.files(raw_dir, pattern = "\\.parquet$", full.names = TRUE)

n_expected <- length(ufs) * length(YEARS) * 12L
message(sprintf("Shards present: %d / %d UF-months (%d missing -- re-run to fill).",
                length(shard_files), n_expected, n_expected - length(shard_files)))

parts      <- vector("list", length(shard_files))
bad_shards <- character()
for (i in seq_along(shard_files)) {
    f <- shard_files[[i]]
    parts[[i]] <- tryCatch(
        as.data.table(read_parquet(f)),
        error = function(e) {
            bad_shards <<- c(bad_shards,
                             sprintf("%s: %s", basename(f), conditionMessage(e)))
            NULL
        }
    )
}

if (length(bad_shards) > 0) {
    message(sprintf("WARNING: %d unreadable shard(s) skipped:", length(bad_shards)))
    message(paste0("  ", bad_shards, collapse = "\n"))
    message("Delete them and re-run this script to re-fetch.")
}

appendicitis_municip_monthly <- rbindlist(parts, use.names = TRUE, fill = TRUE)

if (nrow(appendicitis_municip_monthly) == 0) {
    stop("No data fetched. Check microdatasus connectivity and the failure log.")
}

appendicitis_municip_monthly <- appendicitis_municip_monthly[
    , .(appendicitis_cases = sum(appendicitis_cases, na.rm = TRUE)),
    by = .(code_municip, date_month)
]

appendicitis_municip_monthly[, date_month := as.Date(date_month)]

# Clip to 2003-01 to 2023-12. The 2003 processing files include some earlier
# admissions (~4.6k cases dated 2000-2002), which are incomplete and dropped.
# The upper bound drops 2024 admissions from the 2024 files. Late-2023
# admissions processed after 2024 are not fetched.
appendicitis_municip_monthly <- appendicitis_municip_monthly[
    date_month >= as.Date("2003-01-01") & date_month <= as.Date("2023-12-01")
]

setorder(appendicitis_municip_monthly, code_municip, date_month)

out_file <- file.path(processed_dir, "appendicitis_municip_monthly.rds")
saveRDS(appendicitis_municip_monthly, out_file)

cat("\n==============================================================\n")
cat("Appendicitis (K35) SIH-RD pull complete.\n")
cat(sprintf("  Rows:           %s\n",
            format(nrow(appendicitis_municip_monthly), big.mark = ",")))
cat(sprintf("  Municipalities: %d\n",
            length(unique(appendicitis_municip_monthly$code_municip))))
cat(sprintf("  Date range:     %s .. %s\n",
            min(appendicitis_municip_monthly$date_month),
            max(appendicitis_municip_monthly$date_month)))
cat(sprintf("  Total cases:    %s\n",
            format(sum(appendicitis_municip_monthly$appendicitis_cases),
                   big.mark = ",")))
cat(sprintf("  Saved to:       %s\n", out_file))
cat("==============================================================\n")
