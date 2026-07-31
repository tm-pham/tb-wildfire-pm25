# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Municipality and state population denominators, 2001-2025
# ---------------------------------------------------------------------------- #
# Description:
# Reshapes the IBGE municipal population estimates to long format and linearly
# interpolates the years IBGE does not publish an estimate for (2007, 2010,
# 2022 and 2023 are census or count years reported separately).
#
# Data source: IBGE, https://sidra.ibge.gov.br/tabela/6579
#
# Input:  {DATA_RAW}/population_data/
#           brazil_population_estimates_municip_2001_2025.xlsx
#         Columns: code_municip, name_municip ("Name (UF)"), one per year.
#
# Output: {DATA_PROCESSED}/population_data/
#           brazil_municip_population_2001_2025.rds   (committed)
#           brazil_states_population_2001_2025.rds    (committed)
#
# NOTE: roughly 11 municipalities created mid-period have NA population in the
# years before they existed. Keep that NA rather than filling it: those
# municipality-years are genuinely outside the panel. When rolling up to a
# state or national denominator always use sum(population, na.rm = TRUE), or a
# single NA voids the whole group.
# ============================================================================ #

source(here::here("code", "config", "init.R"))

OUT_DIR <- file.path(DATA_PROCESSED, "population_data")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

IN_FILE <- file.path(DATA_RAW, "population_data",
                     "brazil_population_estimates_municip_2001_2025.xlsx")
stopifnot(file.exists(IN_FILE))

YEARS <- 2001:2025
INTERPOLATED_YEARS <- c(2007, 2010, 2022, 2023)

pop_municip <- readxl::read_excel(IN_FILE)

# name_municip arrives as "Municipality (UF)".
pop_municip$abbrev_state <- sub(".*\\((.*)\\).*", "\\1", pop_municip$name_municip)
pop_municip$name_municip <- sub("\\s*\\(.*\\)$", "", pop_municip$name_municip)

for (yr in YEARS) {
    col <- as.character(yr)
    if (!col %in% names(pop_municip)) pop_municip[[col]] <- NA_real_
    pop_municip[[col]] <- as.numeric(pop_municip[[col]])
}
# Census / count years are not estimate years: blank them, then interpolate.
for (yr in INTERPOLATED_YEARS) pop_municip[[as.character(yr)]] <- NA_real_

# Linear interpolation between the nearest available years on each side.
pop_matrix <- as.matrix(pop_municip[, as.character(YEARS)])
for (i in seq_len(nrow(pop_matrix))) {
    row_i <- pop_matrix[i, ]
    known <- which(!is.na(row_i))
    if (length(known) < 2) next
    missing <- which(is.na(row_i))
    # Only interpolate interior gaps; do not extrapolate past the observed ends.
    interior <- missing[missing > min(known) & missing < max(known)]
    if (length(interior) == 0) next
    row_i[interior] <- round(stats::approx(x = known, y = row_i[known],
                                           xout = interior)$y)
    pop_matrix[i, ] <- row_i
}
pop_municip[, as.character(YEARS)] <- as.data.frame(pop_matrix)

pop_municip_long <- pop_municip %>%
    rename(code_municip7 = code_municip) %>%
    mutate(code_municip = as.numeric(stringr::str_sub(code_municip7, 1, 6))) %>%
    tidyr::pivot_longer(
        cols = -c("code_municip7", "code_municip", "name_municip", "abbrev_state"),
        names_to = "year", values_to = "population"
    ) %>%
    mutate(
        year          = as.numeric(year),
        code_municip7 = as.numeric(code_municip7),
        population    = as.numeric(population)
    ) %>%
    arrange(abbrev_state, name_municip, year)

saveRDS(pop_municip_long,
        file.path(OUT_DIR, "brazil_municip_population_2001_2025.rds"))

# State denominators. na.rm is load-bearing here (see header note).
state_lookup <- geobr::read_state(year = 2020, showProgress = FALSE) %>%
    sf::st_drop_geometry() %>%
    dplyr::select(code_state, name_state, abbrev_state)

pop_state <- pop_municip_long %>%
    group_by(abbrev_state, year) %>%
    summarise(population = sum(population, na.rm = TRUE), .groups = "drop") %>%
    left_join(state_lookup, by = "abbrev_state") %>%
    dplyr::select(code_state, name_state, abbrev_state, year, population) %>%
    arrange(code_state, year)

saveRDS(pop_state, file.path(OUT_DIR, "brazil_states_population_2001_2025.rds"))

cat(sprintf("Municipality-years: %s | NA population: %d\n",
            format(nrow(pop_municip_long), big.mark = ","),
            sum(is.na(pop_municip_long$population))))
cat(sprintf("State-years:        %s\n", format(nrow(pop_state), big.mark = ",")))
