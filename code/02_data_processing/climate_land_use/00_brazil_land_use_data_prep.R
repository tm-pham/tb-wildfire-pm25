# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Date: Nov 2025
# Title: Data preparation for land use variables
# Description: Extracts the yearly urban-area proportion per municipality
# from the municipal land use and land cover (LULC) time series and saves it
# in long format.
# ============================================================================ #
remove(list = ls())

library(dplyr)
library(tidyr)
library(stringr)
library(arrow)
library(ggplot2)
source(here::here("00_config", "plotting_template.R"))  # theme_project()

# Load data --------------------------------------------------------------------
land_use_prop <- read_parquet("../data/Brazil_land_use/Municipal_Time_Series_of_LULC_in_Proportion_Complete.parquet")
colnames(land_use_prop)
# Urban area columns (one per lag)
urban_area_cols <- grep("Urban_Area", colnames(land_use_prop), value = TRUE)

urban_area_municip_yearly <- land_use_prop %>%
  select(municipality, state, ano_obito, geocode, all_of(urban_area_cols)) %>%
  pivot_longer(
    cols = all_of(urban_area_cols),
    names_to = "land_use_type",
    values_to = "proportion"
  ) %>% 
  rename(
    CD_MUN = geocode,
    year = ano_obito, 
    name_state = state
  ) %>% 
  mutate(CD_MUN = as.numeric(CD_MUN), 
         code_municip = as.numeric(str_sub(CD_MUN, 1, 6)))
save(urban_area_municip_yearly, file = "../data/Brazil_land_use/Brazil_land_use_urban_area_proportion_municip_yearly.RData") 

# Example plot -----------------------------------------------------------------
# Urban_Area_lag_0 over time
ggplot(urban_area_municip_yearly %>% filter(land_use_type == "Urban_Area_lag_0"), 
       aes(x = year, y = proportion, group = CD_MUN)) +
  geom_line(alpha = 0.1) +
  theme_project() +
  labs(title = "Urban Area Proportion Over Time by Municipality",
       x = "Year",
       y = "Proportion of Urban Area")

# Time trend analysis ----------------------------------------------------------
# Hierarchical regression
library(lme4)
# Random intercept per municipality
model <- lmer(proportion ~ year + (1 | code_municip), data = urban_area_municip_yearly %>% filter(land_use_type == "Urban_Area_lag_0"))
summary(model)
