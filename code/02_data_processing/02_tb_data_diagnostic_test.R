# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Date: October 2025
# Title: Overview of variables related to diagnostics
# ---------------------------------------------------------------------------- #
# Description: Explore the TEST_MOLEC and TESTE_TUBE variables in the TB data
# and build the municipality-year prop_geneXpert covariate.
# TEST_MOLEC: result of the rapid molecular test for TB (TMR-TB)
# 1. Detectable – sensitive to rifampicin
# 2. Detectable – resistant to rifampicin
# 3. Not detectable
# 4. Inconclusive
# 5. Not performed
# TESTE_TUBE: Result of Tuberculosis Culture test?
# ============================================================================ #
remove(list = ls())

# Initial setup ----------------------------------------------------------------
source(here::here("00_config/init.R"))

# Data preparation -------------------------------------------------------------
tb_data <- readRDS(TB_DATA)
# Same case definition as the outcome (new and relapse, TB_ENTRY_TYPES in
# config.R), so prop_geneXpert is the tested share of the analysed cases.
tb_data <- tb_data[as.character(tb_data$TRATAMENTO) %in% TB_ENTRY_TYPES, ]
# Add year and month columns
tb_data$year <- as.numeric(format(as.Date(tb_data$DT_DIAG, format="%Y-%m-%d"), "%Y"))
tb_data$month <- as.numeric(format(as.Date(tb_data$DT_DIAG, format="%Y-%m-%d"), "%m"))
tb_data$date_month <- as.Date(format(as.Date(tb_data$DT_DIAG, format="%Y-%m-%d"), "%Y-%m-01"))
tb_data$code_state <- as.numeric(as.character(tb_data$SG_UF_NOT))
# Residence at notification (ID_MN_RESI), else current residence (ID_MUNIC_2),
# else notification municipality (ID_MUNICIP). See coalesce_municip.R.
tb_data$code_municip <- coalesce_municip(tb_data$ID_MN_RESI, tb_data$ID_MUNIC_2, tb_data$ID_MUNICIP)

# Create output directories
dir.create(file.path(TABLES, "diagnostic_test"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(DATA_PROCESSED, "diagnostic_test"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(FIGURES, "diagnostic_test"), recursive = TRUE, showWarnings = FALSE)

# Overview of TEST_MOLEC and TESTE_TUBE variables ------------------------------
# Merge categories 0 and 9 to NA
tb_data$TEST_MOLEC <- factor(tb_data$TEST_MOLEC, 
                              levels = c(1, 2, 3, 4, 5, 0, 9),
                              labels = c("Detectable - sensitive to rifampicin",
                                         "Detectable - resistant to rifampicin",
                                         "Not detectable", 
                                         "Inconclusive", 
                                         "Not performed", 
                                         NA, NA))

# Merge categories 0 and 9 to NA
tb_data$TESTE_TUBE <- factor(tb_data$TESTE_TUBE, 
                             levels = c(1, 2, 3, 4, 5, 0, 9), 
                             labels = c(1,2,3,4,5, 
                                        NA, NA))

# ------------------------------------------------------------------------------
# Percentages of each category per year
# ------------------------------------------------------------------------------
prop_molec <- prop.table(table(tb_data[, c("TEST_MOLEC", "year")]), margin = 2) * 100 
# Wide format, one column per year
df_prop_molec <- as.data.frame(prop_molec) %>%
  tidyr::pivot_wider(names_from = year, values_from = Freq)
# Round to 4 decimals
df_prop_molec[,-1] <- round(df_prop_molec[,-1], 4)

# Save as CSV
write.csv(df_prop_molec, paste0(TABLES, "/diagnostic_test/TB_data_prop_test_molec_per_year.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# Percentage of NA in TEST_MOLEC per state per year
# ------------------------------------------------------------------------------
na_test_molec_state <- tb_data %>%
  mutate(TEST_MOLEC_NA = ifelse(is.na(TEST_MOLEC),
                                "NA", "Not NA")) %>%
  group_by(SG_UF_NOT, year, TEST_MOLEC_NA) %>%
  summarise(count = n()) %>%
  mutate(total = sum(count)) %>%
  mutate(prop = count / total)
write.csv(na_test_molec_state, paste0(TABLES, "/diagnostic_test/TB_data_prop_na_test_molec_per_state_year.csv"), row.names = FALSE)
saveRDS(na_test_molec_state, paste0(DATA_PROCESSED, "/diagnostic_test/TB_data_prop_na_test_molec_per_state_year.rds"))

# ------------------------------------------------------------------------------
# Percentage of NA in TEST_MOLEC per municipality per year
# ------------------------------------------------------------------------------
na_test_molec_municip <- tb_data %>%
  mutate(TEST_MOLEC_NA = ifelse(is.na(TEST_MOLEC),
                                "NA", "Not NA")) %>%
  group_by(code_municip, year, TEST_MOLEC_NA) %>%
  summarise(count = n()) %>%
  mutate(total = sum(count)) %>%
  mutate(prop = count / total)
write.csv(na_test_molec_municip, paste0(TABLES, "/diagnostic_test/TB_data_prop_na_test_molec_per_muni_year.csv"), row.names = FALSE)
saveRDS(na_test_molec_municip, paste0(DATA_PROCESSED, "/diagnostic_test/TB_data_prop_na_test_molec_per_muni_year.rds"))

# ------------------------------------------------------------------------------
# Percentages of each category per municipality per year
# ------------------------------------------------------------------------------
# Absolute number of each category for TEST_MOLEC per municipality per year
tb_data_counts_municip <- as.data.frame(table(tb_data[, c("TEST_MOLEC", "code_municip", "year")])) %>%
  group_by(code_municip, year) %>%
  mutate(total_counts = sum(Freq)) %>%
  ungroup() %>%
  group_by(TEST_MOLEC, code_municip, year) %>%
  mutate(prop = Freq / total_counts * 100) %>%
  rename(count = Freq)
write.csv(tb_data_counts_municip, paste0(TABLES, "/diagnostic_test/TB_data_counts_test_molec_per_muni_year.csv"), row.names = FALSE)
saveRDS(tb_data_counts_municip, paste0(DATA_PROCESSED, "/diagnostic_test/TB_data_counts_test_molec_per_muni_year.rds"))

# prop_geneXpert: share of cases per municipality-year with a rapid molecular
# result (detectable, not detectable or inconclusive). Used in the panel
# regression.
df_prop_geneXpert_municip <- tb_data_counts_municip %>%
  filter(TEST_MOLEC %in% c("Detectable - sensitive to rifampicin",
                           "Detectable - resistant to rifampicin",
                           "Not detectable", 
                           "Inconclusive")) %>%
  group_by(code_municip, year) %>%
  reframe(count_geneXpert = sum(count, na.rm = T), 
            total_counts = total_counts, 
            prop_geneXpert = count_geneXpert/total_counts) %>% 
  unique() %>% 
  mutate(prop_geneXpert = ifelse(is.na(prop_geneXpert), 0, prop_geneXpert),
         code_municip = as.numeric(as.character(code_municip)), 
         year = as.numeric(as.character(year)))
write.csv(df_prop_geneXpert_municip, paste0(TABLES, "/diagnostic_test/TB_data_prop_geneXpert_per_muni_year.csv"), row.names = FALSE)
saveRDS(df_prop_geneXpert_municip, paste0(DATA_PROCESSED, "/diagnostic_test/TB_data_prop_geneXpert_per_muni_year.rds"))


# # Percentages of each category for TEST_MOLEC per municipality per year
# prop_molec_municip <- prop.table(table(tb_data[, c("TEST_MOLEC", "ID_MUNIC_2", "year")]), margin = c(2,3)) * 100 
# # Make dataframe and preserve year as column, round to 4 decimals
# df_prop_molec_municip <- as.data.frame(prop_molec_municip) %>%
#   tidyr::pivot_wider(names_from = year, values_from = Freq) %>% 
#   rename(code_municip = ID_MUNIC_2)
# # Round to 4 decimals
# df_prop_molec_municip[,-c(1,2)] <- round(df_prop_molec_municip[,-c(1,2)], 4)
# # Convert to long
# df_prop_molec_municip <- df_prop_molec_municip %>%
#   tidyr::pivot_longer(cols = -c(TEST_MOLEC, code_municip), 
#                       names_to = "year", 
#                       values_to = "value") %>%
#   mutate(year = as.numeric(year))
# # Save as CSV
# write.csv(df_prop_molec_municip, paste0(TABLES, "/diagnostic_test/TB_data_prop_test_molec_per_muni_year.csv"), row.names = FALSE)
# saveRDS(df_prop_molec_municip, paste0(DATA_PROCESSED, "/diagnostic_test/TB_data_prop_test_molec_per_muni_year.rds"))
# 
# # Make dataframe with variable to be included in panel regression
# df_prop_geneXpert_municip <- df_prop_molec_municip %>%
#   filter(TEST_MOLEC %in% c("Detectable – sensitive to rifampicin", 
#                            "Detectable – resistant to rifampicin", 
#                            "Not detectable", 
#                            "Inconclusive")) %>%
#   group_by(code_municip, year) %>%
#   summarise(prop_geneXpert = sum(value, na.rm = T)) %>% 
#   mutate(code_municip = as.numeric(as.character(code_municip)))
# 
# write.csv(df_prop_geneXpert_municip, paste0(TABLES, "/diagnostic_test/TB_data_prop_geneXpert_per_muni_year.csv"), row.names = FALSE)
# saveRDS(df_prop_geneXpert_municip, paste0(DATA_PROCESSED, "/diagnostic_test/TB_data_prop_geneXpert_per_muni_year.rds"))


# ------------------------------------------------------------------------------
# Percentages of each category per state per year
# ------------------------------------------------------------------------------
prop_molec_state <- prop.table(table(tb_data[, c("TEST_MOLEC", "code_state", "year")]), margin = c(2,3)) * 100 
# Wide format, one column per year
df_prop_molec_state_wide <- as.data.frame(prop_molec_state) %>%
  tidyr::pivot_wider(names_from = year, values_from = Freq)
# Round to 4 decimals
df_prop_molec_state_wide[,-c(1,2)] <- round(df_prop_molec_state_wide[,-c(1,2)], 4)

# Convert to long
df_prop_molec_state <- df_prop_molec_state_wide %>%
  tidyr::pivot_longer(cols = -c(TEST_MOLEC, code_state), 
                      names_to = "year", 
                      values_to = "value") %>%
  mutate(year = as.numeric(year), 
         code_state = as.numeric(as.character(code_state))) %>% 
  left_join(state_table, by = c("code_state"))
# Save as CSV
write.csv(df_prop_molec_state, paste0(TABLES, "/diagnostic_test/TB_data_prop_test_molec_per_state_year.csv"), row.names = FALSE)
saveRDS(df_prop_molec_state, paste0(DATA_PROCESSED, "/diagnostic_test/TB_data_prop_test_molec_per_state_year.rds"))


# ------------------------------------------------------------------------------
# VISUALIZATIONS
# ------------------------------------------------------------------------------
colors <- c("#FED789FF", "#023743FF", "#72874EFF", "#476F84FF", "#A4BED5FF", "#453947FF")

# Bar plot of TEST_MOLEC per year ----------------------------------------------
library(ggplot2)
(test_molec_plot <- ggplot(tb_data, aes(x = factor(year), fill = TEST_MOLEC)) +
    geom_bar(position = "fill", color = "black") +
    scale_y_continuous(labels = scales::percent) +
    labs(x = "Year", y = "Proportion", fill = "TEST_MOLEC") +
    scale_fill_manual(values = colors) +
    theme_template() +
    theme(legend.position = "bottom"))
# Save plot
ggsave(plot = test_molec_plot, filename = paste0(FIGURES, "/diagnostic_test/tb_data_test_molec_plot.pdf"), width = 12, height = 8)

# Bar plot TESTE_TUBE per year -------------------------------------------------
(test_tube_plot <- ggplot(tb_data, aes(x = factor(year), fill = TESTE_TUBE)) +
   geom_bar(position = "fill", color = "black") +
   scale_y_continuous(labels = scales::percent) +
   labs(x = "Year", y = "Proportion", fill = "TESTE_TUBE") +
   scale_fill_manual(values = colors) +
   theme_template() +
   theme(legend.position = "bottom"))
# Save plot
ggsave(plot = test_tube_plot, filename = paste0(FIGURES, "/diagnostic_test/tb_data_test_tube_plot.pdf"), width = 12, height = 8)

# Plot percentage for each category of TEST_MOLEC per year per state -----------
(prop_molec_state_plot <- ggplot(df_prop_molec_state, 
                                 aes(x = ymd(year, truncated=2), y = value, fill = TEST_MOLEC)) +
   facet_wrap(.~name_state) +
   geom_bar(stat = "identity", position = "fill") +
   scale_y_continuous(labels = scales::percent) +
   labs(x = "Year", y = "Proportion", fill = "TEST_MOLEC") +
   scale_fill_manual(values = colors) +
   scale_x_date(date_labels = "%Y", breaks = "4 years") +
   theme_template() + 
   theme(legend.position = "bottom"))
ggsave(plot = prop_molec_state_plot, 
       filename = paste0(FIGURES, "/diagnostic_test/tb_data_prop_test_molec_per_state_year.pdf"), 
       width = 18, height = 10)

# Plot percentage of NA in TEST_MOLEC per state per year -----------------------
(na_test_molec_plot <- ggplot(na_test_molec_state, 
                              aes(x = factor(year), y = prop, group = code_state, color = code_state)) +
    facet_wrap(.~code_state) +
    geom_line() +
    geom_point() +
    scale_y_continuous(labels = scales::percent) +
    labs(x = "Year", y = "Proportion of NA in TEST_MOLEC", color = "State") +
    theme_template() + 
    theme(legend.position = "bottom"))







