# ==============================================================================
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Prepare migration sensitivity inputs (immigrant cases + border strip)
# ------------------------------------------------------------------------------
# Description:
# Builds the two small sidecars used by the migration sensitivity analyses
# (Reviewer 3, comment 3: migration from Venezuela / Bolivia, people seeking
# care in Brazil while already symptomatic, mobile populations not present
# during the exposure window).
#
#   1. Immigrant-case counts per municipality-month, from the SINAN TB field
#      POP_IMIG ("populacao imigrante": 1 = yes, 2 = no, 9 = unknown). The run
#      script subtracts them from total_cases, so the immigrant-excluded
#      outcome is consistent with the headline outcome by construction.
#      Same case definition as the panel: TRATAMENTO in TB_ENTRY_TYPES (new +
#      relapse), DT_DIAG anchor, coalesce_municip(ID_MN_RESI, ID_MUNIC_2, ID_MUNICIP).
#      POP_IMIG is only populated from ~2014 (93% filled 2015-2023), so the
#      exclusion is effectively 2014+; the Venezuelan inflow starts 2017-2018.
#      Unknown / blank POP_IMIG is kept as non-immigrant.
#
#   2. Municipality flags from the IBGE 2022 border-strip list (Faixa de
#      Fronteira, 150 km from the land border; 590 municipalities incl. all of
#      Roraima) and its twin cities (cidades gemeas, 33 border crossings), plus
#      each municipality's immigrant share of cases 2015-2023 (descriptive).
#      Source: https://geoftp.ibge.gov.br/organizacao_do_territorio/estrutura_territorial/municipios_da_faixa_de_fronteira/2022/
#
# Outputs:
#   {DATA_PROCESSED}/panel_regression_data/
#     brazil_tb_immigrant_cases_municip_monthly.rds  (code_municip, date_month, cases_immigrant)
#     brazil_municip_border_migration_flags.rds      (one row per municipality)
#   {TABLES}/migration/
#     immigrant_cases_by_state_2015_2023.csv, immigrant_cases_top_municip_2015_2023.csv
#
# Run order:
#   1. This script
#   2. code/04_analysis/threshold/26_migration/run_migration_sensitivity.R
#      (or code/run_migration.sh)
# ==============================================================================

remove(list = ls())

# ==============================================================================
# 0. SETUP
# ==============================================================================

PM25_SOURCE <- Sys.getenv("PM25_SOURCE", unset = "GFED_fire")
Sys.setenv(PM25_SOURCE = PM25_SOURCE)

source(here::here("00_config/init.R"))

BORDER_XLSX <- file.path(DATA_RAW, "georeference", "IBGE_faixa_de_fronteira",
                         "Mun_Faixa_de_Fronteira_Cidades_Gemeas_2022.xlsx")
BORDER_URL  <- paste0("https://geoftp.ibge.gov.br/organizacao_do_territorio/",
                      "estrutura_territorial/municipios_da_faixa_de_fronteira/2022/",
                      "Mun_Faixa_de_Fronteira_Cidades_Gemeas_2022.xlsx")
SHARE_YEARS <- 2015:2023   # years with POP_IMIG reliably filled (descriptive share)

out_dir_data   <- file.path(DATA_PROCESSED, "panel_regression_data")
out_dir_tables <- file.path(TABLES, "migration")
dir.create(out_dir_tables, recursive = TRUE, showWarnings = FALSE)

cat("==============================================================\n")
cat("PREPARE MIGRATION SENSITIVITY INPUTS\n")
cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("==============================================================\n\n")


# ==============================================================================
# 1. IMMIGRANT CASES PER MUNICIPALITY-MONTH
# ==============================================================================

cat("Loading raw TB data...\n")
tb_raw <- readRDS(TB_DATA)
tb_raw <- tb_raw[as.character(tb_raw$TRATAMENTO) %in% TB_ENTRY_TYPES, ]

tb_raw <- tb_raw %>%
    mutate(
        diag_date    = as.Date(DT_DIAG, format = "%Y-%m-%d"),
        year         = as.integer(format(diag_date, "%Y")),
        date_month   = as.Date(format(diag_date, "%Y-%m-01")),
        code_municip = coalesce_municip(ID_MN_RESI, ID_MUNIC_2, ID_MUNICIP),
        immigrant    = as.character(POP_IMIG) %in% "1"
    ) %>%
    filter(!is.na(diag_date), !is.na(code_municip))

cat(sprintf("  New + relapse records with valid date and municipality: %s\n",
            format(nrow(tb_raw), big.mark = ",")))

# POP_IMIG completeness by year (documents when the field starts)
fill_by_year <- tb_raw %>%
    group_by(year) %>%
    summarise(n = n(),
              pct_filled = 100 * mean(as.character(POP_IMIG) %in% c("1", "2")),
              n_immigrant = sum(immigrant), .groups = "drop")
cat("\n  POP_IMIG completeness by year:\n")
print(as.data.frame(fill_by_year), row.names = FALSE)

imm_counts <- tb_raw %>%
    filter(immigrant) %>%
    group_by(code_municip, date_month) %>%
    summarise(cases_immigrant = n(), .groups = "drop")

# Consistency check: the recomputed all-case total must match the counts the
# panel's total_cases comes from (same case definition, same municipality key).
tb_monthly <- readRDS(file.path(DATA_PROCESSED, "TB_data",
                                "Brazil_TB_diagnoses_municip_monthly_2001_2024.rds")) %>%
    filter(!is.na(code_municip), !is.na(date_month))   # never reach the panel
n_recomputed <- nrow(tb_raw)
n_panel_src  <- sum(tb_monthly$total_cases)
cat(sprintf("\n  Recomputed total: %s | panel source total: %s\n",
            format(n_recomputed, big.mark = ","), format(n_panel_src, big.mark = ",")))
if (n_recomputed != n_panel_src) {
    stop("Case totals differ from Brazil_TB_diagnoses_municip_monthly_2001_2024.rds; ",
         "the case definition has drifted (check TB_ENTRY_TYPES / TB_DATA).")
}
over <- imm_counts %>%
    left_join(tb_monthly, by = c("code_municip", "date_month")) %>%
    filter(is.na(total_cases) | cases_immigrant > total_cases)
stopifnot(nrow(over) == 0)
cat("  Check passed: cases_immigrant <= total_cases on every municipality-month.\n")
rm(tb_monthly)


# ==============================================================================
# 2. MUNICIPALITY FLAGS: BORDER STRIP, TWIN CITIES, IMMIGRANT SHARE
# ==============================================================================

if (!file.exists(BORDER_XLSX)) {
    cat("\nDownloading IBGE border-strip list...\n")
    dir.create(dirname(BORDER_XLSX), recursive = TRUE, showWarnings = FALSE)
    utils::download.file(BORDER_URL, BORDER_XLSX, mode = "wb", quiet = TRUE)
}
border <- readxl::read_excel(BORDER_XLSX) %>%
    filter(grepl("^[0-9]{7}$", CD_MUN)) %>%           # drops the footnote row
    transmute(
        code_municip    = as.numeric(CD_MUN) %/% 10,   # 7 -> 6 digit (SINAN key)
        border_uf       = SIGLA_UF,
        border_name     = NM_MUN,
        in_border_strip = TRUE,
        twin_city       = !is.na(CIDADES_GEMEAS)
    )
cat(sprintf("\n  IBGE border strip: %d municipalities (%d twin cities)\n",
            nrow(border), sum(border$twin_city)))

imm_share <- tb_raw %>%
    filter(year %in% SHARE_YEARS) %>%
    group_by(code_municip) %>%
    summarise(cases_2015_2023     = n(),
              immigrant_2015_2023 = sum(immigrant), .groups = "drop") %>%
    mutate(immigrant_share_2015_2023 = immigrant_2015_2023 / cases_2015_2023)

muni_flags <- tibble(code_municip = sort(unique(tb_raw$code_municip))) %>%
    full_join(select(border, code_municip, in_border_strip, twin_city),
              by = "code_municip") %>%
    left_join(imm_share, by = "code_municip") %>%
    mutate(
        uf_code         = code_municip %/% 10000,
        roraima         = uf_code == 14,
        in_border_strip = coalesce(in_border_strip, FALSE),
        twin_city       = coalesce(twin_city, FALSE)
    )

unmatched <- setdiff(border$code_municip, tb_raw$code_municip)
if (length(unmatched) > 0) {
    cat(sprintf("  Note: %d border-strip municipalities have no TB record in SINAN: %s\n",
                length(unmatched), paste(unmatched, collapse = ", ")))
}
# Every real Roraima municipality lies in the strip (UF0000 = SINAN's
# "municipality unknown" placeholder, which has no population in the panel).
stopifnot(all(muni_flags$in_border_strip[muni_flags$roraima &
                                         muni_flags$code_municip %% 10000 != 0]))


# ==============================================================================
# 3. DESCRIPTIVE TABLES (for the response letter)
# ==============================================================================

tb_recent <- tb_raw %>%
    filter(year %in% SHARE_YEARS) %>%
    mutate(uf_code = code_municip %/% 10000)

by_state <- tb_recent %>%
    group_by(uf_code) %>%
    summarise(cases = n(), immigrant_cases = sum(immigrant), .groups = "drop") %>%
    mutate(immigrant_pct = round(100 * immigrant_cases / cases, 2)) %>%
    arrange(desc(immigrant_cases))

top_muni <- muni_flags %>%
    filter(immigrant_2015_2023 > 0) %>%
    arrange(desc(immigrant_2015_2023)) %>%
    mutate(cum_pct_of_immigrant_cases =
               round(100 * cumsum(immigrant_2015_2023) / sum(immigrant_2015_2023), 1),
           immigrant_share_2015_2023 = round(immigrant_share_2015_2023, 4)) %>%
    left_join(select(border, code_municip, border_name), by = "code_municip") %>%
    slice_head(n = 30)

write.csv(by_state, file.path(out_dir_tables, "immigrant_cases_by_state_2015_2023.csv"),
          row.names = FALSE)
write.csv(top_muni, file.path(out_dir_tables, "immigrant_cases_top_municip_2015_2023.csv"),
          row.names = FALSE)

cat(sprintf("\n  Immigrant cases %d-%d: %s of %s (%.2f%%)\n",
            min(SHARE_YEARS), max(SHARE_YEARS),
            format(sum(tb_recent$immigrant), big.mark = ","),
            format(nrow(tb_recent), big.mark = ","),
            100 * mean(tb_recent$immigrant)))
cat(sprintf("  Cases %d-%d in border strip: %.1f%% | in Roraima: %.2f%%\n",
            min(SHARE_YEARS), max(SHARE_YEARS),
            100 * mean(tb_recent$code_municip %in% border$code_municip),
            100 * mean(tb_recent$uf_code == 14)))


# ==============================================================================
# 4. SAVE
# ==============================================================================

imm_file   <- file.path(out_dir_data, "brazil_tb_immigrant_cases_municip_monthly.rds")
flags_file <- file.path(out_dir_data, "brazil_municip_border_migration_flags.rds")
attr(imm_counts, "case_definition") <- sprintf(
    "TRATAMENTO in {%s}; POP_IMIG == 1; DT_DIAG; coalesce_municip(ID_MN_RESI, ID_MUNIC_2, ID_MUNICIP)",
    paste(TB_ENTRY_TYPES, collapse = ","))
saveRDS(imm_counts, imm_file)
saveRDS(muni_flags, flags_file)

cat(sprintf("\nSaved: %s (%s rows, %s immigrant cases)\n", basename(imm_file),
            format(nrow(imm_counts), big.mark = ","),
            format(sum(imm_counts$cases_immigrant), big.mark = ",")))
cat(sprintf("Saved: %s (%d municipalities; %d border strip, %d twin cities, %d Roraima)\n",
            basename(flags_file), nrow(muni_flags), sum(muni_flags$in_border_strip),
            sum(muni_flags$twin_city), sum(muni_flags$roraima)))
cat(sprintf("Tables: %s\n", out_dir_tables))

cat("\n==============================================================\n")
cat("MIGRATION SENSITIVITY INPUTS READY\n")
cat("==============================================================\n")
