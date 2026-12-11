# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fetch age-stratified municipal populations from the Brazilian census
# ------------------------------------------------------------------------------
# Description:
# Queries SIDRA (via healthbR::censo_populacao) for the 2010 and 2022
# Brazilian censuses at the municipality level, breakdown by age, and
# aggregates the 5-year bands into the three age groups used by the
# age-stratified TB analysis:
#
#   Pediatric (0-14)
#   Working-age (15-59)
#   Elderly (60+)
#
# Output: a long-format RDS keyed by (code_municip, census_year, age_group):
#   {DATA_PROCESSED}/age_populations/age_populations_census2010_2022.rds
#
# Run once. The downstream script
# 02_prepare_age_stratified_panel_data.R reads this file and interpolates
# yearly populations between the two censuses.
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================

source(here::here("00_config/init.R"))

suppressPackageStartupMessages({
    library(sidrar)   # the underlying SIDRA client (healthbR wraps this,
                       # but its censo_populacao() doesn't expose the
                       # geo.filter syntax we need for per-state queries)
    library(dplyr)
})

cat("==============================================================\n")
cat("FETCH AGE-STRATIFIED MUNICIPAL POPULATIONS (CENSO 2010 + 2022)\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. CONFIGURATION
# ==============================================================================

CENSUS_YEARS <- c(2010, 2022)

# Map IBGE 5-year band labels to our three analysis age groups. Bands not
# listed here (e.g. "Total", "Menos de 1 ano", individual ages) are dropped
# to avoid double-counting.
PEDIATRIC_BANDS <- c("0 a 4 anos", "5 a 9 anos", "10 a 14 anos")
WORKING_BANDS <- c(
    "15 a 19 anos", "20 a 24 anos", "25 a 29 anos",
    "30 a 34 anos", "35 a 39 anos", "40 a 44 anos",
    "45 a 49 anos", "50 a 54 anos", "55 a 59 anos"
)
ELDERLY_BANDS <- c(
    "60 a 64 anos", "65 a 69 anos", "70 a 74 anos",
    "75 a 79 anos", "80 a 84 anos", "85 a 89 anos",
    "90 a 94 anos", "95 a 99 anos", "100 anos ou mais"
)

band_to_group <- function(band) {
    dplyr::case_when(
        band %in% PEDIATRIC_BANDS ~ "pediatric_0_14",
        band %in% WORKING_BANDS   ~ "working_age_15_59",
        band %in% ELDERLY_BANDS   ~ "elderly_60_plus",
        TRUE                       ~ NA_character_
    )
}

# IBGE category codes for the 5-year age bands. They differ between the
# 2010 and 2022 census tables (different SIDRA classifications). Verified
# via sidrar::info_sidra(200) and info_sidra(9514) on 2026-04-08.
AGE_BAND_CODES_2010 <- c(
    1140, 1141, 1142,                          # 0-14
    1143, 1144, 1145, 1146, 1147,              # 15-39
    1148, 1149, 1150, 1151,                    # 40-59
    1152, 1153, 1154, 1155,                    # 60-79
    6802, 6803,                                # 80-89
    92963, 92964,                              # 90-99
    92965                                      # 100+
)
AGE_BAND_CODES_2022 <- c(
    93070, 93084, 93085,                       # 0-14
    93086, 93087, 93088, 93089, 93090,         # 15-39
    93091, 93092, 93093, 93094,                # 40-59
    93095, 93096, 93097, 93098,                # 60-79
    49108, 49109,                              # 80-89
    60040, 60041,                              # 90-99
    6653                                       # 100+
)

# Per-census table & classification metadata
CENSUS_META <- list(
    `2010` = list(
        table         = 200,
        classific     = "c58",
        category_code = AGE_BAND_CODES_2010
    ),
    `2022` = list(
        table         = 9514,
        classific     = "c287",
        category_code = AGE_BAND_CODES_2022
    )
)

# Brazil's 26 states + Federal District (IBGE 2-digit codes).
STATE_CODES <- c(
    11, 12, 13, 14, 15, 16, 17,                  # North
    21, 22, 23, 24, 25, 26, 27, 28, 29,          # Northeast
    31, 32, 33, 35,                              # Southeast
    41, 42, 43,                                  # South
    50, 51, 52, 53                               # Centre-West
)

out_dir <- file.path(DATA_PROCESSED, "age_populations")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, "age_populations_census2010_2022.rds")

# Skip the entire fetch if the output already exists (one-shot script).
# Delete the file manually if you need to regenerate.
if (file.exists(out_file)) {
    cat(sprintf("Output already exists: %s\nDelete it to regenerate. Exiting.\n",
        out_file))
    q(save = "no")
}


# ==============================================================================
# 2. FETCH FROM SIDRA
# ==============================================================================

# SIDRA accepts multiple state codes in a single geo.filter call. Batching
# states into regional chunks (5 calls instead of 27) cuts network round-
# trips by ~5x. Each chunk is ~2000-5000 munis × 21 age bands ≈ ~40k-100k
# rows, still well within the SIDRA response limit.
STATE_CHUNKS <- list(
    North     = c(11, 12, 13, 14, 15, 16, 17),
    Northeast = c(21, 22, 23, 24, 25, 26, 27, 28, 29),
    Southeast = c(31, 32, 33, 35),
    South     = c(41, 42, 43),
    CentreW   = c(50, 51, 52, 53)
)

fetch_one_census <- function(year) {
    meta <- CENSUS_META[[as.character(year)]]
    if (is.null(meta)) stop("No metadata for census year ", year)

    cat(sprintf("Querying SIDRA table %d for census %d (%d regional chunks)...\n",
        meta$table, year, length(STATE_CHUNKS)))
    t0 <- Sys.time()

    raw_list <- vector("list", length(STATE_CHUNKS))
    for (i in seq_along(STATE_CHUNKS)) {
        chunk_name  <- names(STATE_CHUNKS)[i]
        chunk_codes <- STATE_CHUNKS[[i]]
        raw_list[[i]] <- tryCatch(
            sidrar::get_sidra(
                x          = meta$table,
                variable   = 93,                       # População residente
                period     = as.character(year),
                geo        = "City",
                geo.filter = list("State" = chunk_codes),
                classific  = meta$classific,
                category   = list(meta$category_code)
            ),
            error = function(e) {
                message(sprintf("  chunk %s failed: %s", chunk_name, conditionMessage(e)))
                NULL
            }
        )
        nr <- if (is.null(raw_list[[i]])) 0L else nrow(raw_list[[i]])
        cat(sprintf("  %-10s (%d states): %s rows\n",
            chunk_name, length(chunk_codes), format(nr, big.mark = ",")))
    }
    raw <- bind_rows(raw_list)

    cat(sprintf("  retrieved %s rows in %.1f s\n",
        format(nrow(raw), big.mark = ","),
        as.numeric(difftime(Sys.time(), t0, units = "secs"))))

    if (nrow(raw) == 0) {
        stop("No rows returned for census ", year, " — check API and codes.")
    }

    # sidrar::get_sidra() column names depend on the table; the age band
    # label is in "Grupo de idade" (table 200) or "Idade" (table 9514).
    age_col <- intersect(c("Grupo de idade", "Idade"), names(raw))[1]
    if (is.na(age_col)) {
        stop("Could not find age-band column in SIDRA response. Columns: ",
             paste(names(raw), collapse = ", "))
    }
    val_col <- "Valor"
    muni_col <- "Município (Código)"
    stopifnot(all(c(age_col, val_col, muni_col) %in% names(raw)))

    df <- tibble(
        # SIDRA returns 7-digit IBGE codes (with check digit). The panel uses
        # 6-digit codes (no check digit). Truncate by floor-dividing by 10.
        code_municip = floor(suppressWarnings(as.numeric(raw[[muni_col]])) / 10),
        band         = raw[[age_col]],
        population   = suppressWarnings(as.numeric(raw[[val_col]]))
    ) %>%
        mutate(age_group = band_to_group(band)) %>%
        filter(!is.na(age_group), !is.na(code_municip)) %>%
        group_by(code_municip, age_group) %>%
        summarise(population = sum(population, na.rm = TRUE), .groups = "drop") %>%
        mutate(census_year = year)

    cat(sprintf("  -> %d (muni x age_group) rows after aggregation\n", nrow(df)))
    df
}

age_pop <- lapply(CENSUS_YEARS, fetch_one_census) %>% bind_rows()


# ==============================================================================
# 3. SANITY CHECKS
# ==============================================================================

cat("\n--- Per-census, per-age-group totals (Brazil) ---\n")
totals <- age_pop %>%
    group_by(census_year, age_group) %>%
    summarise(total = sum(population, na.rm = TRUE), .groups = "drop") %>%
    arrange(census_year, age_group)
print(totals)

n_munis_per_year <- age_pop %>%
    group_by(census_year) %>%
    summarise(n_muni = n_distinct(code_municip), .groups = "drop")
cat("\nMunicipalities returned per census:\n")
print(n_munis_per_year)

# Spot check: São Paulo (code 3550308)
sp <- age_pop %>% filter(code_municip == 3550308)
if (nrow(sp) > 0) {
    cat("\nSão Paulo (3550308) by age group / census:\n")
    print(sp %>% arrange(census_year, age_group))
}


# ==============================================================================
# 4. SAVE
# ==============================================================================

cat(sprintf("\nSaving: %s\n", basename(out_file)))
saveRDS(age_pop, out_file)
cat(sprintf("  %s rows x %d cols\n",
    format(nrow(age_pop), big.mark = ","), ncol(age_pop)))

cat("\n==============================================================\n")
cat("DONE: age-population table cached.\n")
cat("==============================================================\n")
