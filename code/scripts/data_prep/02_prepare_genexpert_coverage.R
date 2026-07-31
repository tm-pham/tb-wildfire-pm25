# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: GeneXpert (rapid molecular test) coverage per municipality-year
# ---------------------------------------------------------------------------- #
# Description:
# Derives prop_geneXpert, the share of notifications in a municipality-year
# with a recorded rapid molecular test (TMR-TB) result. The panel adjusts for
# this because GeneXpert rollout from 2014 raised case ascertainment, which
# would otherwise be confounded with the exposure trend.
#
# SINAN TEST_MOLEC coding: 1/2 detectable (rifampicin sensitive / resistant),
# 3 not detectable, 4 inconclusive, 5 not performed, 0 and 9 -> NA.
# The numerator counts categories 1-4 (a test was performed and returned a
# result); the denominator is all notifications in that municipality-year,
# including those with a missing TEST_MOLEC.
#
# Input:  {DATA_RAW}/TB_data/TB_2001_2024.rds
# Output: {DATA_PROCESSED}/diagnostic_test/
#           TB_data_prop_geneXpert_per_muni_year.rds
# ============================================================================ #

source(here::here("code", "config", "init.R"))

OUT_DIR <- file.path(DATA_PROCESSED, "diagnostic_test")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

tb_data <- readRDS(TB_DATA)

tb_data$year <- as.numeric(format(as.Date(tb_data$DT_DIAG, format = "%Y-%m-%d"),
                                  "%Y"))
tb_data$code_municip <- coalesce_municip(tb_data$ID_MUNIC_2, tb_data$ID_MUNICIP)

# Categories 0 and 9 collapse to NA.
tb_data$TEST_MOLEC <- factor(
    tb_data$TEST_MOLEC,
    levels = c(1, 2, 3, 4, 5, 0, 9),
    labels = c("Detectable - sensitive to rifampicin",
               "Detectable - resistant to rifampicin",
               "Not detectable",
               "Inconclusive",
               "Not performed",
               NA, NA)
)

tb_data <- tb_data %>% filter(!is.na(code_municip), !is.na(year))

# table() over the three factors keeps municipality-years with zero tests,
# which a group_by() on the filtered rows would drop.
counts_municip <- as.data.frame(
    table(tb_data[, c("TEST_MOLEC", "code_municip", "year")])
) %>%
    group_by(code_municip, year) %>%
    mutate(total_counts = sum(Freq)) %>%
    ungroup() %>%
    rename(count = Freq)

TESTED <- c("Detectable - sensitive to rifampicin",
            "Detectable - resistant to rifampicin",
            "Not detectable",
            "Inconclusive")

prop_genexpert <- counts_municip %>%
    filter(TEST_MOLEC %in% TESTED) %>%
    group_by(code_municip, year) %>%
    summarise(count_geneXpert = sum(count, na.rm = TRUE),
              total_counts    = dplyr::first(total_counts),
              .groups = "drop") %>%
    mutate(
        prop_geneXpert = count_geneXpert / total_counts,
        # A municipality-year with no notifications has no denominator; treat
        # coverage as 0 rather than NA so the covariate is never missing.
        prop_geneXpert = ifelse(is.na(prop_geneXpert) | is.nan(prop_geneXpert),
                                0, prop_geneXpert),
        code_municip = as.numeric(as.character(code_municip)),
        year         = as.numeric(as.character(year))
    )

saveRDS(prop_genexpert,
        file.path(OUT_DIR, "TB_data_prop_geneXpert_per_muni_year.rds"))

cat(sprintf("Municipality-years: %s | mean coverage %.3f\n",
            format(nrow(prop_genexpert), big.mark = ","),
            mean(prop_genexpert$prop_geneXpert)))
