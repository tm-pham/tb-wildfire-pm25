# ============================================================================ #
# cached_geobr_layer(): load a geobr layer with disk cache + GitHub fallback.
# ---------------------------------------------------------------------------- #
# Tries, in order:
#   1. project RDS cache at <DATA_PROCESSED>/georeference/geobr_cache/<name>.rds
#   2. geobr::read_*(cache = TRUE)
#   3. geobr::read_*(cache = FALSE) after clearing stale .gpkg files in tempdir
#   4. direct curl from GitHub release URLs (the final offline fallback)
# On success, saves the result to the RDS cache so subsequent runs short-circuit.
# ============================================================================ #

GEOBR_RELEASE_BASE <-
    "https://github.com/ipeaGIT/geobr/releases/download/v1.7.0"

# IBGE state codes — used as filename prefixes for geobr's per-state assets
# (microregions, municipalities). 27 codes total (26 states + DF).
GEOBR_STATE_CODES <- c(11, 12, 13, 14, 15, 16, 17,
                       21, 22, 23, 24, 25, 26, 27, 28, 29,
                       31, 32, 33, 35,
                       41, 42, 43,
                       50, 51, 52, 53)

cached_geobr_layer <- function(name, geobr_call, urls_fallback,
                               max_retries = 3,
                               cache_dir = NULL) {
    if (is.null(cache_dir)) {
        cache_dir <- file.path(DATA_PROCESSED, "georeference", "geobr_cache")
    }
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

    cache_path <- file.path(cache_dir, paste0(name, ".rds"))
    if (file.exists(cache_path)) {
        message("geobr cache hit: ", basename(cache_path))
        return(readRDS(cache_path))
    }

    out <- tryCatch(geobr_call(cache = TRUE), error = function(e) NULL)
    if (is.null(out)) {
        stale <- list.files(tempdir(), pattern = "\\.gpkg$", full.names = TRUE)
        if (length(stale) > 0) unlink(stale, force = TRUE)
        out <- tryCatch(geobr_call(cache = FALSE), error = function(e) NULL)
    }

    if (is.null(out)) {
        message("geobr unreachable - falling back to GitHub release URLs.")
        dest_dir <- file.path(tempdir(), paste0("geobr_fallback_", name))
        dir.create(dest_dir, showWarnings = FALSE, recursive = TRUE)
        dests <- file.path(dest_dir, basename(urls_fallback))
        for (i in seq_along(urls_fallback)) {
            ok <- FALSE
            for (attempt in seq_len(max_retries)) {
                ok <- tryCatch({
                    curl::curl_download(urls_fallback[i],
                        destfile = dests[i], quiet = TRUE, mode = "wb")
                    file.exists(dests[i]) && file.info(dests[i])$size > 0
                }, error = function(e) FALSE)
                if (ok) break
                Sys.sleep(1.5)
            }
            if (!ok) {
                stop("Failed to download ", basename(urls_fallback[i]),
                     " after ", max_retries, " attempts.")
            }
        }
        out <- if (length(dests) > 1) {
            do.call(rbind, lapply(dests, sf::st_read, quiet = TRUE))
        } else {
            sf::st_read(dests, quiet = TRUE)
        }
    }

    saveRDS(out, cache_path)
    message("geobr cache written: ", cache_path)
    out
}

# ---------------------------------------------------------------------------- #
# cached_muni_microregion_lookup(): municipality -> IBGE microregion table
# (code_municip [6-digit], code_micro, name_micro) from geobr::lookup_muni(),
# cached as <DATA_PROCESSED>/georeference/geobr_cache/muni_microregion_lookup.rds.
# CHPC compute nodes have no reliable internet, so batch jobs must hit the
# cache; geobr is only called when the cache file is missing.
# ---------------------------------------------------------------------------- #
cached_muni_microregion_lookup <- function(cache_dir = NULL) {
    if (is.null(cache_dir)) {
        cache_dir <- file.path(DATA_PROCESSED, "georeference", "geobr_cache")
    }
    cache_path <- file.path(cache_dir, "muni_microregion_lookup.rds")
    if (file.exists(cache_path)) {
        message("geobr cache hit: ", basename(cache_path))
        return(readRDS(cache_path))
    }

    out <- geobr::lookup_muni(name_muni = "all") %>%
        as.data.frame() %>%
        dplyr::transmute(
            code_municip = as.numeric(floor(as.numeric(code_muni) / 10)),
            code_micro   = as.numeric(code_micro),
            name_micro   = as.character(name_micro)
        ) %>%
        dplyr::distinct(code_municip, .keep_all = TRUE)

    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(out, cache_path)
    message("geobr cache written: ", cache_path)
    out
}
