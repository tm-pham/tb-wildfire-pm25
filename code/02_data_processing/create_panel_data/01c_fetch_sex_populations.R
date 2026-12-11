# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fetch sex-stratified municipal populations from the Brazilian census
# ------------------------------------------------------------------------------
# Description:
# Queries SIDRA for the 2010 and 2022 Brazilian censuses at the municipality
# level, broken down by sex (Homens / Mulheres). Output is a small long-format
# table keyed by (code_municip, census_year, sex), used by
# run_sex_stratified_penalized.R as a per-group population offset (linearly
# interpolated between 2010 and 2022 at runtime — no on-disk yearly expansion,
# to save space).
#
# Output:
#   {DATA_PROCESSED}/sex_populations/sex_populations_census2010_2022.rds
#
# Disk footprint: ~5,570 municipalities x 2 sexes x 2 census years
#                 ~ 22k rows (<1 MB). One-shot script — exits early if the
#                 cached file already exists. Delete to regenerate.
# ==============================================================================


# ==============================================================================
# 0. SETUP
# ==============================================================================

source(here::here("00_config/init.R"))

suppressPackageStartupMessages({
    library(sidrar)
    library(dplyr)
})

cat("==============================================================\n")
cat("FETCH SEX-STRATIFIED MUNICIPAL POPULATIONS (CENSO 2010 + 2022)\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. CONFIGURATION
# ==============================================================================

CENSUS_YEARS <- c(2010, 2022)

# IBGE classification "c2" (Sexo) category codes:
#   0 = Total   (we don't need this, it's already in the panel as `population`)
#   4 = Homens  (Male)
#   5 = Mulheres (Female)
SEX_CATEGORY_CODES <- c(4, 5)

# Map SIDRA Portuguese labels back to our analysis labels.
sex_label_to_group <- function(label) {
    dplyr::case_when(
        grepl("^Homens?$",   label, ignore.case = TRUE) ~ "male",
        grepl("^Mulheres?$", label, ignore.case = TRUE) ~ "female",
        TRUE                                            ~ NA_character_
    )
}

# Per-census table metadata. Tables and classifications match those used by
# 01b_fetch_age_populations.R for consistency (both use c2 = Sexo).
CENSUS_META <- list(
    `2010` = list(table = 200,  classific = "c2"),
    `2022` = list(table = 9514, classific = "c2")
)

# Brazil's 26 states + Federal District grouped into regional chunks to cut
# SIDRA round-trips. Same chunking as 01b_fetch_age_populations.R.
STATE_CHUNKS <- list(
    North     = c(11, 12, 13, 14, 15, 16, 17),
    Northeast = c(21, 22, 23, 24, 25, 26, 27, 28, 29),
    Southeast = c(31, 32, 33, 35),
    South     = c(41, 42, 43),
    CentreW   = c(50, 51, 52, 53)
)

out_dir <- file.path(DATA_PROCESSED, "sex_populations")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
out_file <- file.path(out_dir, "sex_populations_census2010_2022.rds")

if (file.exists(out_file)) {
    cat(sprintf("Output already exists: %s\nDelete it to regenerate. Exiting.\n",
        out_file))
    q(save = "no")
}


# ==============================================================================
# 2. FETCH FROM SIDRA
# ==============================================================================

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
                variable   = 93,                     # Populacao residente
                period     = as.character(year),
                geo        = "City",
                geo.filter = list("State" = chunk_codes),
                classific  = meta$classific,
                category   = list(SEX_CATEGORY_CODES)
            ),
            error = function(e) {
                message(sprintf("  chunk %s failed: %s",
                    chunk_name, conditionMessage(e)))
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
        stop("No rows returned for census ", year, " - check API and codes.")
    }

    # Locate the sex-label column. SIDRA names it "Sexo" for both tables we
    # use, but be defensive against minor schema drift.
    sex_col  <- intersect(c("Sexo"), names(raw))[1]
    val_col  <- "Valor"
    muni_col <- "Municipio (Codigo)"
    # Older sidrar versions returned "Município (Código)" with diacritics.
    if (!muni_col %in% names(raw)) {
        muni_col <- intersect(
            c("Município (Código)", "Municipio (Codigo)", "Municipio (Código)"),
            names(raw)
        )[1]
    }
    if (is.na(sex_col) || is.na(muni_col)) {
        stop("Could not find expected columns in SIDRA response. Got: ",
             paste(names(raw), collapse = ", "))
    }

    df <- tibble(
        # SIDRA returns 7-digit IBGE codes (with check digit). The panel uses
        # 6-digit codes (no check digit). Truncate by floor-dividing by 10.
        code_municip = floor(suppressWarnings(as.numeric(raw[[muni_col]])) / 10),
        sex_label    = raw[[sex_col]],
        population   = suppressWarnings(as.numeric(raw[[val_col]]))
    ) %>%
        mutate(sex = sex_label_to_group(sex_label)) %>%
        filter(!is.na(sex), !is.na(code_municip)) %>%
        group_by(code_municip, sex) %>%
        summarise(population = sum(population, na.rm = TRUE), .groups = "drop") %>%
        mutate(census_year = year)

    cat(sprintf("  -> %d (muni x sex) rows after aggregation\n", nrow(df)))
    df
}

sex_pop <- lapply(CENSUS_YEARS, fetch_one_census) %>% bind_rows()


# ==============================================================================
# 3. SANITY CHECKS
# ==============================================================================

cat("\n--- Per-census, per-sex totals (Brazil) ---\n")
totals <- sex_pop %>%
    group_by(census_year, sex) %>%
    summarise(total = sum(population, na.rm = TRUE), .groups = "drop") %>%
    arrange(census_year, sex)
print(totals)

n_munis_per_year <- sex_pop %>%
    group_by(census_year) %>%
    summarise(n_muni = n_distinct(code_municip), .groups = "drop")
cat("\nMunicipalities returned per census:\n")
print(n_munis_per_year)

# Spot check: Sao Paulo (3550308)
sp <- sex_pop %>% filter(code_municip == 3550308)
if (nrow(sp) > 0) {
    cat("\nSao Paulo (3550308) by sex / census:\n")
    print(sp %>% arrange(census_year, sex))
}


# ==============================================================================
# 4. SAVE
# ==============================================================================

cat(sprintf("\nSaving: %s\n", basename(out_file)))
saveRDS(sex_pop, out_file)
cat(sprintf("  %s rows x %d cols\n",
    format(nrow(sex_pop), big.mark = ","), ncol(sex_pop)))

cat("\n==============================================================\n")
cat("DONE: sex-population table cached.\n")
cat("==============================================================\n")
