# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Date: October 2025
# Title: Create data frame with population of Brazilian municipalities
# Data source: Instituto Brasileiro de Geografia e Estatística
# https://sidra.ibge.gov.br/tabela/6579
# ============================================================================ #
# ============================================================================ #
remove(list = ls())

# Intial setup -----------------------------------------------------------------
source(here::here("00_config/init.R"))

# Load population data ---------------------------------------------------------
file_path <- "../data/raw/population_data/brazil_population_estimates_municip_2001_2025.xlsx"
pop_municip <- read_excel(file_path)

# Extract state (everything between parentheses)
pop_municip$abbrev_state <- sub(".*\\((.*)\\).*", "\\1", pop_municip$name_municip)

# Extract municipality (everything before "(")
pop_municip$name_municip <- sub("\\s*\\(.*\\)$", "", pop_municip$name_municip)

# Interpolation for missing years ----------------------------------------------
# Missing years 2007, 2022, 2023
years_all <- 2001:2025
pop_municip[[as.character(2007)]] <- NA
pop_municip[[as.character(2010)]] <- NA
pop_municip[[as.character(2022)]] <- NA
pop_municip[[as.character(2023)]] <- NA


for (yr in years_all){
  pop_municip[[as.character(yr)]] <- as.numeric(pop_municip[[as.character(yr)]])
  if(yr %in%c(2007, 2010, 2022, 2023)){
    for (i in 1:nrow(pop_municip)) {
      # Find previous and next available years
      prev_year <- yr - 1
      next_year <- yr + 1
      while (is.na(pop_municip[[as.character(prev_year)]][i]) && prev_year>= 2001) {
        prev_year <- prev_year - 1
      }
      while (is.na(pop_municip[[as.character(next_year)]][i]) && next_year <= 2025) {
        next_year <- next_year + 1
      }
      # Linear interpolation
      if (prev_year >= 2001 && next_year <= 2025) {
        pop_prev <- as.numeric(pop_municip[[as.character(prev_year)]][i])
        pop_next <- as.numeric(pop_municip[[as.character(next_year)]][i])
        pop_municip[[as.character(yr)]][i] <- round(
          pop_prev + (pop_next - pop_prev) * (yr - prev_year) / (next_year - prev_year)
        )
      }
    }
  }
}

# Reshape to long format -------------------------------------------------------
pop_municip_long <- pop_municip %>%
  rename(code_municip7 = code_municip) %>%
  mutate(code_municip = as.numeric(str_sub(code_municip7, 1, 6))) %>%
  tidyr::pivot_longer(cols = -c("code_municip7", "code_municip", "name_municip", "abbrev_state"),
                      names_to = "year",
                      values_to = "population") %>%
  mutate(year = as.numeric(year),
         code_municip7 = as.numeric(code_municip7),
         population = as.numeric(population),
         abbrev_state = factor(abbrev_state, levels = abbrev_states)) %>% 
  arrange(abbrev_state, name_municip, year)

# Save -------------------------------------------------------------------------
save(pop_municip, file = paste0(DATA_PROCESSED, "/population_data/brazil_municip_population_wide_2001_2025.RData"))
saveRDS(pop_municip, file = paste0(DATA_PROCESSED, "/population_data/brazil_municip_population_wide_2001_2025.rds"))

save(pop_municip_long, file = paste0(DATA_PROCESSED, "/population_data/brazil_municip_population_2001_2025.RData"))
saveRDS(pop_municip_long, file = paste0(DATA_PROCESSED, "/population_data/brazil_municip_population_2001_2025.rds"))

# VISUALIZATION ----------------------------------------------------------------
# Plot population trends for all states 
(p_pop_municip <- ggplot(pop_municip_long[1:100, ], aes(x=year, y=population/1e6)) +
   facet_wrap(.~name_municip, scales = "free_y") +
   geom_bar(stat="identity", fill="skyblue3", color="black") +
   labs(
     title = "Population of Brazilian States (2001-2025)",
     x = "Year",
     y = "Number of residents (millions)",
   ) +
   scale_y_continuous(limits = c(0, NA)) +
   theme_template())
