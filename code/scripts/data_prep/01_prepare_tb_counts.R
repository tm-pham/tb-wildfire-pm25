# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Aggregate SINAN notifications to municipality-month TB counts
# ---------------------------------------------------------------------------- #
# Description:
# Reads the SINAN tuberculosis notification records and aggregates them to the
# two count tables the analysis needs:
#
#   Brazil_TB_diagnoses_municip_monthly_2001_2024.rds  (panel outcome)
#   Brazil_TB_diagnoses_state_monthly_2001_2024.rds    (Figure 1)
#
# A case is dated by date of diagnosis (DT_DIAG).
#
# Input:  {DATA_RAW}/TB_data/TB_2001_2024.rds
#         SINAN TUBE records, downloaded per year from
#         https://datasus.saude.gov.br/transferencia-de-arquivos/
#         (SINAN -> Dados -> TUBE - Tuberculose), read with read.dbc and
#         row-bound into a single file.
#
# Output: {DATA_PROCESSED}/TB_data/
# ============================================================================ #

source(here::here("code", "config", "init.R"))

OUT_DIR <- file.path(DATA_PROCESSED, "TB_data")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

tb_data <- readRDS(TB_DATA)

tb_data$date_month <- as.Date(format(as.Date(tb_data$DT_DIAG, format = "%Y-%m-%d"),
                                     "%Y-%m-01"))

# Municipality of RESIDENCE (ID_MUNIC_2) where valid, else municipality of
# NOTIFICATION (ID_MUNICIP). Sao Paulo stops populating ID_MUNIC_2 from 2013
# (0, then blank) because it notifies through TBWeb; without this fallback
# roughly 20% of national cases vanish for 2013-2023. Fallback rows are
# place-of-notification rather than residence - see coalesce_municip.R.
tb_data$code_municip <- coalesce_municip(tb_data$ID_MUNIC_2, tb_data$ID_MUNICIP)

# --- Municipality-month counts (panel outcome) -------------------------------
# group_by() + n() emits a row only for municipality-months with >= 1
# notification, silently dropping the zeros. complete() restores a rectangular
# grid, which the Poisson panel needs: y = 0 is an observation, not a gap.
tb_cases_municip_monthly <- tb_data %>%
    filter(!is.na(code_municip), !is.na(date_month)) %>%
    group_by(code_municip, date_month) %>%
    summarise(total_cases = n(), .groups = "drop") %>%
    tidyr::complete(
        code_municip,
        date_month = seq(min(date_month), max(date_month), by = "month"),
        fill = list(total_cases = 0L)
    ) %>%
    arrange(code_municip, date_month)

saveRDS(tb_cases_municip_monthly,
        file.path(OUT_DIR, "Brazil_TB_diagnoses_municip_monthly_2001_2024.rds"))

# --- State-month counts (Figure 1) -------------------------------------------
tb_cases_state_monthly <- tb_data %>%
    filter(!is.na(date_month)) %>%
    group_by(SG_UF_NOT, date_month) %>%
    summarise(total_cases = n(), .groups = "drop") %>%
    rename(code_state = SG_UF_NOT) %>%
    mutate(code_state = as.numeric(as.character(code_state))) %>%
    arrange(code_state, date_month)

saveRDS(tb_cases_state_monthly,
        file.path(OUT_DIR, "Brazil_TB_diagnoses_state_monthly_2001_2024.rds"))

cat(sprintf("Municipality-months: %s (%d municipalities)\n",
            format(nrow(tb_cases_municip_monthly), big.mark = ","),
            dplyr::n_distinct(tb_cases_municip_monthly$code_municip)))
cat(sprintf("State-months:        %s\n",
            format(nrow(tb_cases_state_monthly), big.mark = ",")))
