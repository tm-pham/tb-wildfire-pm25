# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fetch malnutrition hospitalizations (SIH-RD, ICD-10 E40-E46) for the
#        fire -> nutrition pathway analysis (Reviewer 3, comment 1)
# ---------------------------------------------------------------------------- #
# Description:
# Pulls SIH-RD admissions from DataSUS via the microdatasus R package, keeps
# admissions with protein-energy malnutrition (ICD-10 E40-E46: kwashiorkor,
# marasmus, unspecified/other protein-energy malnutrition, sequelae; stored
# without the decimal so the filter is on strings matching "^E4[0-6]"), and
# aggregates to municipality-of-residence x month for 2003-2023, all 27 UFs.
#
# Three counts per municipality-month:
#   malnutrition_cases        principal diagnosis E40-E46 (primary outcome)
#   malnutrition_cases_adult  principal diagnosis E40-E46, age >= 15 years
#                             (the age range of the TB outcome)
#   malnutrition_cases_anydx  E40-E46 as principal OR secondary diagnosis.
#                             CAUTION: secondary fields change in ~2015
#                             (DIAG_SECUN only -> + DIAGSEC1..9), so this
#                             series has a coding break; state x year FE absorb
#                             it only partly.
#
# Mirrors 02_fetch_appendicitis_SIH.R (same retry / resume / atomic-write
# machinery and the same two hard-won choices: per-MONTH fetch, no
# process_sih()); only the diagnosis filter and the output columns differ.
#
# Fetching is per UF x MONTH on the RAW fetch (process_sih() is skipped on
# purpose -- see section 2). Resumable: each UF x month is cached as parquet at
#   data/raw/SIH_RD_malnutrition/{uf}_{year}_{mm}.parquet
# Re-running skips shards already on disk; failed/empty fetches are left
# UNWRITTEN so a re-run retries them (never cached as a bogus zero).
#
# Final processed monthly file:
#   data/processed/SIH_RD/malnutrition_municip_monthly.rds
# Schema: code_municip (integer, 6-digit IBGE) | date_month (Date) |
#         malnutrition_cases | malnutrition_cases_adult | malnutrition_cases_anydx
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

# 2024 is fetched only to backfill late-2023 admissions: SIH-RD is keyed by
# admission date, so the 2024 processing files still carry 2023 admissions. The
# combine clips the output to <= 2023-12, so 2024-dated rows are dropped.
YEARS <- 2003:2024

raw_dir       <- file.path(DATA_RAW, "SIH_RD_malnutrition")
processed_dir <- file.path(DATA_PROCESSED, "SIH_RD")
fail_log      <- file.path(raw_dir, "fetch_failures.txt")

dir.create(raw_dir,       recursive = TRUE, showWarnings = FALSE)
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)

# The DataSUS FTP drops/truncates downloads under sustained load; retry each
# fetch a few times with linear backoff before giving up on it.
MAX_TRIES   <- 3
RETRY_SLEEP <- 30   # base seconds, multiplied by the attempt number
FETCH_SLEEP <- 1    # pause between month fetches (seconds) -- be kind to the FTP

# Default R download timeout is 60s, which a slow weekend FTP can exceed on the
# largest state files (SP already ~47s) or right after a laptop wakes; raise it
# so a slow-but-live download isn't aborted as a spurious failure.
options(timeout = max(300, getOption("timeout")))

# Drop any *.tmp left behind by a write interrupted in a previous run (e.g. the
# script was killed mid-write). Atomic writes below keep partial files out of
# the cache.
invisible(file.remove(list.files(raw_dir, pattern = "\\.parquet\\.tmp$",
                                 full.names = TRUE)))

# Resume feedback. Safe to stop (Ctrl-C / kill) and re-run at any time:
# completed months are skipped and an interrupted in-flight month is re-fetched.
n_have <- length(list.files(raw_dir, pattern = "\\.parquet$"))
if (n_have > 0) {
    message(sprintf("Resuming: %d of %d UF-month shards already on disk.",
                    n_have, length(ufs) * length(YEARS) * 12L))
}


# ---------------------------------------------------------------------------- #
# 2. ROBUSTNESS HELPERS
# ---------------------------------------------------------------------------- #

# Retry a thunk with linear backoff. Returns the value on success; re-raises the
# last error after MAX_TRIES so the caller's tryCatch can log it and move on.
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

# Write to a temp file then rename, so an interrupted write never leaves a
# half-written shard that a resume would treat as complete.
write_parquet_atomic <- function(x, path) {
    tmp <- paste0(path, ".tmp")
    write_parquet(x, tmp)
    if (!file.rename(tmp, path)) {
        file.remove(tmp)
        stop(sprintf("could not rename %s -> %s", tmp, path))
    }
}

# Distinct sentinel returned by the loop's tryCatch on a caught fetch error, so
# a failed shard is never written -- a re-run retries it.
FETCH_FAILED <- structure(list(), class = "fetch_failed")


# ---------------------------------------------------------------------------- #
# 3. FETCH ONE UF x MONTH -> (code_municip, date_month, malnutrition counts)
# ---------------------------------------------------------------------------- #
# Two deliberate choices, both learned the hard way on this dataset:
#   * Fetch ONE month per call. A full-year fetch makes microdatasus bind 12
#     monthly files internally, and SIH-RD column types drift across months in
#     some years (INSC_PN char/double in 2004/2006, NUM_PROC in 2009) -> a vctrs
#     "Can't combine" error that kills the whole year. One month never binds.
#   * Skip process_sih(). It coerces GESTOR_CPF with as.numeric(), which dies on
#     an invalid multibyte string in some files (e.g. ES 2003). We only need
#     three raw .dbf fields, so we read them straight off the raw fetch.
#
# Validity signal = the RAW row count. A real SIH-RD UF-month holds tens of
# thousands of admissions, so an empty fetch is a dropped/truncated download,
# never a real result -- we stop() so with_retries() re-downloads instead of
# caching a zero. A valid fetch with no E40-E46 returns an empty (0-row) table,
# which IS legitimate and safe to cache.

MALNUTRITION_ICD <- "^E4[0-6]"   # ICD-10 E40-E46 = protein-energy malnutrition

pull_malnutrition_uf_month <- function(uf, year, mo) {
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

    # Coerce to character so factor levels can never leak into the parse.
    diag  <- as.character(dt$DIAG_PRINC)   # ICD-10, decimal stripped
    inter <- as.character(dt$DT_INTER)     # admission date, YYYYMMDD
    munic <- as.character(dt$MUNIC_RES)    # 6-digit IBGE residence code; matches
                                           # code_municip in the TB panel

    # Secondary diagnoses: DIAG_SECUN in all years, DIAGSEC1..9 from ~2015.
    sec_cols <- intersect(c("DIAG_SECUN", paste0("DIAGSEC", 1:9)), names(dt))
    princ <- grepl(MALNUTRITION_ICD, diag)
    anydx <- Reduce(`|`, lapply(sec_cols, function(v)
                 grepl(MALNUTRITION_ICD, as.character(dt[[v]]))), princ)

    # Age in years: COD_IDADE 4 = years, 5 = 100+ years (IDADE = years - 100);
    # 0-3 = hours / days / months (all < 15).
    cod_idade <- as.character(dt$COD_IDADE)
    idade     <- suppressWarnings(as.integer(as.character(dt$IDADE)))
    adult     <- (cod_idade == "4" & !is.na(idade) & idade >= 15) | cod_idade == "5"

    keep <- anydx
    # SIH stores admission date as YYYYMMDD; collapse to first-of-month.
    out <- data.table(
        code_municip = suppressWarnings(as.integer(munic[keep])),
        date_month   = as.IDate(paste0(substr(inter[keep], 1, 6), "01"),
                                format = "%Y%m%d"),
        princ        = princ[keep],
        adult        = adult[keep]
    )
    out <- out[!is.na(code_municip) & !is.na(date_month)]

    # Returns a 0-row table (correct schema) for a malnutrition-free month.
    out[, .(malnutrition_cases       = sum(princ),
            malnutrition_cases_adult = sum(princ & adult),
            malnutrition_cases_anydx = .N),
        by = .(code_municip, date_month)]
}


# ---------------------------------------------------------------------------- #
# 4. LOOP — CACHE PER UF x MONTH TO PARQUET (RESUMABLE)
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
                with_retries(function() pull_malnutrition_uf_month(uf, yr, mo),
                             label),
                error = function(e) {
                    msg <- sprintf("%s: %s", label, conditionMessage(e))
                    message(msg)
                    failures <<- c(failures, msg)
                    FETCH_FAILED
                }
            )

            # Failure (caught error or exhausted retries): leave the shard
            # UNWRITTEN so a re-run retries it -- never cache a failed fetch.
            if (inherits(res, "fetch_failed")) next

            # res is a valid month (possibly an empty malnutrition-free table).
            # Guard the write too: a disk error on one shard must not halt the
            # remaining thousands.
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
# 5. COMBINE SHARDS → MUNI-MONTH PANEL
# ---------------------------------------------------------------------------- #
# Each shard is one processing-month file but is keyed by ADMISSION month
# (DT_INTER), which can pre-date the processing month -- so a given admission
# month receives contributions from several shards. Summing by
# (code_municip, date_month) collapses them correctly; each AIH appears once.
#
# Read shard-by-shard rather than open_dataset(raw_dir): a single corrupt /
# partial parquet must not fail the whole combine after a long pull, and
# globbing *.parquet skips the fetch_failures.txt log sitting in the same dir.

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

malnutrition_municip_monthly <- rbindlist(parts, use.names = TRUE, fill = TRUE)

if (nrow(malnutrition_municip_monthly) == 0) {
    stop("No data fetched. Check microdatasus connectivity and the failure log.")
}

malnutrition_municip_monthly <- malnutrition_municip_monthly[
    , .(malnutrition_cases       = sum(malnutrition_cases,       na.rm = TRUE),
        malnutrition_cases_adult = sum(malnutrition_cases_adult, na.rm = TRUE),
        malnutrition_cases_anydx = sum(malnutrition_cases_anydx, na.rm = TRUE)),
    by = .(code_municip, date_month)
]

malnutrition_municip_monthly[, date_month := as.Date(date_month)]

# Clip to the intended analysis window. Shards are keyed by ADMISSION month
# (DT_INTER), so the 2003 processing files carry a tail of pre-2003 admissions
# that are incomplete by construction; drop them. 2024 files are fetched to
# backfill late-2023 admissions; 2024-dated admissions are dropped here.
malnutrition_municip_monthly <- malnutrition_municip_monthly[
    date_month >= as.Date("2003-01-01") & date_month <= as.Date("2023-12-01")
]

setorder(malnutrition_municip_monthly, code_municip, date_month)

out_file <- file.path(processed_dir, "malnutrition_municip_monthly.rds")
saveRDS(malnutrition_municip_monthly, out_file)

cat("\n==============================================================\n")
cat("Malnutrition (E40-E46) SIH-RD pull complete.\n")
cat(sprintf("  Rows:           %s\n",
            format(nrow(malnutrition_municip_monthly), big.mark = ",")))
cat(sprintf("  Municipalities: %d\n",
            length(unique(malnutrition_municip_monthly$code_municip))))
cat(sprintf("  Date range:     %s .. %s\n",
            min(malnutrition_municip_monthly$date_month),
            max(malnutrition_municip_monthly$date_month)))
cat(sprintf("  Total cases:    %s principal (%s adult, %s any diagnosis)\n",
            format(sum(malnutrition_municip_monthly$malnutrition_cases), big.mark = ","),
            format(sum(malnutrition_municip_monthly$malnutrition_cases_adult), big.mark = ","),
            format(sum(malnutrition_municip_monthly$malnutrition_cases_anydx), big.mark = ",")))
cat(sprintf("  Saved to:       %s\n", out_file))
cat("==============================================================\n")
