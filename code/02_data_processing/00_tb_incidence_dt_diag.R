# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Date: October 2025
# Title: Plot number of TB cases over time
# Description:
# This script reads TB case data and plots the number of cases over time.
# A case is defined based on the date of diagnosis (DT_DIAG).
# ============================================================================ #
# Set up
source(here::here("00_config/init.R"))

# Data preparation -------------------------------------------------------------
tb_data <- readRDS(TB_DATA)

# Case definition: new and relapse cases (TB_ENTRY_TYPES, config.R). Drops
# transfers, re-entries after loss to follow-up, post-mortem diagnoses and
# invalid entry codes.
n_all <- nrow(tb_data)
tb_data <- tb_data[as.character(tb_data$TRATAMENTO) %in% TB_ENTRY_TYPES, ]
cat(sprintf("Case definition (TRATAMENTO in %s): kept %s of %s notifications (%.1f%%)\n",
            paste(TB_ENTRY_TYPES, collapse = ","),
            format(nrow(tb_data), big.mark = ","), format(n_all, big.mark = ","),
            100 * nrow(tb_data) / n_all))
# Add year and month columns
tb_data$year <- as.numeric(format(as.Date(tb_data$DT_DIAG, format = "%Y-%m-%d"), "%Y"))
tb_data$month <- as.numeric(format(as.Date(tb_data$DT_DIAG, format = "%Y-%m-%d"), "%m"))
tb_data$date_month <- as.Date(format(as.Date(tb_data$DT_DIAG, format = "%Y-%m-%d"), "%Y-%m-01"))
# Municipality of RESIDENCE at notification (ID_MN_RESI), else current residence
# (ID_MUNIC_2), else municipality of NOTIFICATION (ID_MUNICIP). ID_MN_RESI is used
# rather than ID_MUNIC_2 because Sao Paulo leaves ID_MUNIC_2 empty from 2013 (it
# notifies via TBWeb) and ID_MUNIC_2 is updated after transfers; see
# coalesce_municip.R.
tb_data$code_municip <- coalesce_municip(tb_data$ID_MN_RESI, tb_data$ID_MUNIC_2, tb_data$ID_MUNICIP)

# Create data frame that contains the number of cases per date
tb_cases <- as.data.frame(table(tb_data$DT_DIAG))
colnames(tb_cases) <- c("date", "cases")
tb_cases$date <- as.Date(tb_cases$date, format = "%Y-%m-%d")
# Add year and month columns
tb_cases$year <- as.numeric(format(tb_cases$date, "%Y"))
tb_cases$month <- as.numeric(format(tb_cases$date, "%m"))
tb_cases$date_month <- as.Date(format(tb_cases$date, "%Y-%m-01"))

# ------------------------------------------------------------------------------
# Create data frames that summarize case counts
# YEARLY SUMMARIES -------------------------------------------------------------
# Overall case counts per year -------------------------------------------------
tb_cases_yearly <- tb_cases %>%
  group_by(year) %>%
  summarise(total_cases = sum(cases)) %>%
  arrange(year)
saveRDS(tb_cases_yearly,
  file = paste0(DATA_PROCESSED, "/TB_data/Brazil_TB_diagnoses_yearly_", TB_suffix, ".rds")
)

# Case counts per municipality per year ----------------------------------------
tb_cases_muni_yearly <- tb_data %>%
  group_by(code_municip, year) %>%
  summarise(total_cases = n()) %>%
  arrange(code_municip, year)
saveRDS(tb_cases_muni_yearly,
  file = paste0(DATA_PROCESSED, "/TB_data/Brazil_TB_diagnoses_muni_yearly_", TB_suffix, ".rds")
)

# Case counts per state per year -----------------------------------------------
tb_cases_state_yearly <- tb_data %>%
  group_by(SG_UF_NOT, year) %>%
  summarise(total_cases = n()) %>%
  arrange(SG_UF_NOT, year) %>%
  rename(code_state = SG_UF_NOT) %>%
  mutate(code_state = as.numeric(as.character(code_state)))
saveRDS(tb_cases_state_yearly,
  file = paste0(DATA_PROCESSED, "/TB_data/Brazil_TB_diagnoses_state_yearly_", TB_suffix, ".rds")
)

# MONTHLY SUMMARIES ------------------------------------------------------------
# Overall case counts per month ------------------------------------------------
tb_cases_monthly <- tb_cases %>%
  group_by(year, date_month) %>%
  summarise(total_cases = sum(cases)) %>%
  arrange(year, date_month)
saveRDS(tb_cases_monthly,
  file = paste0(DATA_PROCESSED, "/TB_data/Brazil_TB_diagnoses_monthly_", TB_suffix, ".rds")
)

# Case counts per municipality per month -----------------------------------------------
# group_by() + n() emits one row per (muni, month) that had >=1 notification,
# silently dropping zero-case muni-months. Complete the grid afterwards so
# every (muni, month) in the observed range appears with an explicit zero —
# the Poisson regression panel needs a rectangular support including y = 0.
tb_cases_municip_monthly <- tb_data %>%
  group_by(code_municip, date_month) %>%
  summarise(total_cases = n(), .groups = "drop") %>%
  tidyr::complete(
    code_municip,
    date_month = seq(min(date_month), max(date_month), by = "month"),
    fill = list(total_cases = 0L)
  ) %>%
  arrange(code_municip, date_month)
saveRDS(tb_cases_municip_monthly,
  file = paste0(DATA_PROCESSED, "/TB_data/Brazil_TB_diagnoses_municip_monthly_", TB_suffix, ".rds")
)

# Case counts per state per month -----------------------------------------------
tb_cases_state_monthly <- tb_data %>%
  group_by(SG_UF_NOT, date_month) %>%
  summarise(total_cases = n()) %>%
  arrange(SG_UF_NOT, date_month) %>%
  rename(code_state = SG_UF_NOT) %>%
  mutate(code_state = as.numeric(as.character(code_state)))
saveRDS(tb_cases_state_monthly,
  file = paste0(DATA_PROCESSED, "/TB_data/Brazil_TB_diagnoses_state_monthly_", TB_suffix, ".rds")
)

# ------------------------------------------------------------------------------
# VISUALIZATION ----------------------------------------------------------------
# Plot over all case counts per year
(yearly_plot <- ggplot(tb_cases_yearly %>% filter(year >= 2000), aes(x = year, y = total_cases)) +
  geom_bar(stat = "identity", fill = "skyblue3", color = "black") +
  labs(title = "Number of TB diagnoses per year", x = "Calendar year", y = "Number of diagnosed cases") +
  # y-axis: 100000 to 100,000
  scale_y_continuous(limits = c(0, NA), labels = scales::comma) +
  scale_x_continuous(breaks = seq(2000, 2025, by = 2)) +
  theme_template())
ggsave(yearly_plot,
  filename = paste0(FIGURES, "/TB_incidence/Brazil_TB_diagnoses_per_year_", TB_suffix, ".pdf"),
  width = 10, height = 6
)

# Plot over all case counts per month
(monthly_plot <- ggplot(
  tb_cases_monthly,
  aes(x = ymd(date_month, truncated = 2), y = total_cases)
) +
  geom_line(linewidth = 1.5) +
  # geom_smooth(method = "loess", color="darkred", se=TRUE, linewidth=1) +
  labs(title = "Number of diagnosed TB cases per month", x = "Calendar time", y = "Number of diagnosed cases") +
  scale_x_date(breaks = "2 years", date_labels = "%Y") +
  scale_y_continuous(limits = c(0, NA), labels = scales::comma) +
  theme_template())
ggsave(monthly_plot,
  filename = paste0(FIGURES, "/TB_incidence/Brazil_TB_diagnoses_per_month_", TB_suffix, ".pdf"),
  width = 11, height = 6
)

# Plot over all case counts per month for 2001-2005
(monthly_plot <- ggplot(
  tb_cases_monthly %>% filter(year <= 2005),
  aes(x = ymd(date_month, truncated = 2), y = total_cases)
) +
  geom_line(linewidth = 1.5) +
  # geom_smooth(method = "loess", color="darkred", se=TRUE, linewidth=1) +
  labs(title = "Number of diagnosed TB cases per month", x = "Calendar time", y = "Number of diagnosed cases") +
  scale_y_continuous(limits = c(0, NA), labels = scales::comma) +
  scale_x_date(breaks = "6 months", date_labels = "%b %Y") +
  theme_template())
ggsave(monthly_plot,
  filename = paste0(FIGURES, "/TB_incidence/Brazil_TB_diagnoses_per_month_2001_2005.pdf"),
  width = 11, height = 6
)


# ==============================================================================
# BACTERIOLOGICAL CONFIRMATION STRATIFICATION
# ==============================================================================
# A case is bacteriologically confirmed if ANY of the following holds at
# diagnosis:
#   BACILOSC_E == 1  (positive sputum smear, 1st sample)
#   BACILOSC_O == 1  (positive smear microscopy of other material)
#   CULTURA_ES == 1  (positive sputum culture)
#   CULTURA_OU == 1  (positive other-specimen culture)
#   TEST_MOLEC == 1 or TEST_MOLEC == 2  (positive rapid molecular test:
#                                        detectable - sensitive/resistant
#                                        to rifampicin)
# BACILOS_E2 (sputum smear, 2nd sample) is deliberately excluded: it is a
# v4-only SINAN field that drops to ~0 from 2015 onward and creates a
# 2007-2014 inflation artefact in the bac-confirmed share. The 1st sputum
# sample (BACILOSC_E) already covers the same diagnostic pathway and is
# recorded across the full study period.
# Monthly follow-up smears BACILOSC_1..6 (during treatment) and HISTOPATOL
# (histopathology) are also excluded — the first reflect treatment
# response rather than initial confirmation, and the second is tissue-based
# pathology, not bacteriology.

tb_data <- tb_data %>%
  mutate(
    bac_confirmed = as.integer(
      BACILOSC_E == 1 |
        BACILOSC_O == 1 |
        CULTURA_ES == 1 |
        CULTURA_OU == 1 |
        TEST_MOLEC %in% c(1, 2)
    ),
    # Treat NA as "not confirmed"
    bac_confirmed = ifelse(is.na(bac_confirmed), 0L, bac_confirmed)
  )

# YEARLY — by bacteriological confirmation ------------------------------------
# Overall
tb_cases_bac_yearly <- tb_data %>%
  group_by(year, bac_confirmed) %>%
  summarise(total_cases = n(), .groups = "drop") %>%
  arrange(year, bac_confirmed)
saveRDS(tb_cases_bac_yearly,
  file = paste0(DATA_PROCESSED, "/TB_data/Brazil_TB_diagnoses_bac_yearly_", TB_suffix, ".rds")
)

# Per municipality
tb_cases_bac_muni_yearly <- tb_data %>%
  group_by(code_municip, year, bac_confirmed) %>%
  summarise(total_cases = n(), .groups = "drop") %>%
  arrange(code_municip, year, bac_confirmed)
saveRDS(tb_cases_bac_muni_yearly,
  file = paste0(DATA_PROCESSED, "/TB_data/Brazil_TB_diagnoses_bac_muni_yearly_", TB_suffix, ".rds")
)

# Per state
tb_cases_bac_state_yearly <- tb_data %>%
  group_by(SG_UF_NOT, year, bac_confirmed) %>%
  summarise(total_cases = n(), .groups = "drop") %>%
  arrange(SG_UF_NOT, year, bac_confirmed) %>%
  rename(code_state = SG_UF_NOT) %>%
  mutate(code_state = as.numeric(as.character(code_state)))
saveRDS(tb_cases_bac_state_yearly,
  file = paste0(DATA_PROCESSED, "/TB_data/Brazil_TB_diagnoses_bac_state_yearly_", TB_suffix, ".rds")
)

# MONTHLY — by bacteriological confirmation ------------------------------------
# Overall
tb_cases_bac_monthly <- tb_data %>%
  group_by(year, date_month, bac_confirmed) %>%
  summarise(total_cases = n(), .groups = "drop") %>%
  arrange(year, date_month, bac_confirmed)
saveRDS(tb_cases_bac_monthly,
  file = paste0(DATA_PROCESSED, "/TB_data/Brazil_TB_diagnoses_bac_monthly_", TB_suffix, ".rds")
)

# Per municipality
tb_cases_bac_municip_monthly <- tb_data %>%
  group_by(code_municip, date_month, bac_confirmed) %>%
  summarise(total_cases = n(), .groups = "drop") %>%
  arrange(code_municip, date_month, bac_confirmed)
saveRDS(tb_cases_bac_municip_monthly,
  file = paste0(DATA_PROCESSED, "/TB_data/Brazil_TB_diagnoses_bac_municip_monthly_", TB_suffix, ".rds")
)

# Per state
tb_cases_bac_state_monthly <- tb_data %>%
  group_by(SG_UF_NOT, date_month, bac_confirmed) %>%
  summarise(total_cases = n(), .groups = "drop") %>%
  arrange(SG_UF_NOT, date_month, bac_confirmed) %>%
  rename(code_state = SG_UF_NOT) %>%
  mutate(code_state = as.numeric(as.character(code_state)))
saveRDS(tb_cases_bac_state_monthly,
  file = paste0(DATA_PROCESSED, "/TB_data/Brazil_TB_diagnoses_bac_state_monthly_", TB_suffix, ".rds")
)


# ==============================================================================
# VISUALIZATION — YEARLY CASES PER STATE BY BAC. CONFIRMATION
# ==============================================================================

# Yearly TB diagnoses per state — by bacteriological confirmation --------------
tb_cases_bac_state_yearly <- tb_cases_bac_state_yearly %>%
  left_join(state_table, by = "code_state") %>%
  mutate(
    name_state = factor(name_state, levels = name_states),
    bac_label = ifelse(bac_confirmed == 1,
      "Bacteriologically confirmed", "Not confirmed"
    )
  )

(yearly_state_bac_plot <- ggplot(
  tb_cases_bac_state_yearly %>% filter(year >= 2000),
  aes(x = year, y = total_cases, fill = bac_label)
) +
  geom_bar(stat = "identity", position = "stack", color = "black", linewidth = 0.2) +
  facet_wrap(~name_state, scales = "free_y") +
  labs(
    title = "Yearly TB diagnoses by state - bacteriological confirmation",
    x = "Calendar year", y = "Number of diagnosed cases",
    fill = NULL
  ) +
  scale_fill_manual(values = c(
    "Bacteriologically confirmed" = "steelblue",
    "Not confirmed" = "gray70"
  )) +
  scale_y_continuous(limits = c(0, NA), labels = scales::comma) +
  scale_x_continuous(breaks = seq(2000, 2025, by = 5)) +
  theme_template() +
  theme(
    strip.text = element_text(face = "bold", size = 9),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
    legend.position = "bottom"
  ))
ggsave(yearly_state_bac_plot,
  filename = paste0(FIGURES, "/TB_incidence/Brazil_TB_diagnoses_per_year_by_state_bac_", TB_suffix, ".pdf"),
  width = 16, height = 8
)
