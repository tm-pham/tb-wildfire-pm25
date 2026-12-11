# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Date: October 2025
# Title: Create data frame with population of Brazilian states 
# Data source: Instituto Brasileiro de Geografia e Estatística
# https://sidra.ibge.gov.br/tabela/6579
# ============================================================================ #
remove(list = ls())

# Intial setup -----------------------------------------------------------------
source(here::here("00_config/init.R"))

# Load population data ---------------------------------------------------------
file_path <- "../data/raw/population_data/brazil_population_SIDRA_IBGE_2001_2025.xlsx"
pop_states <- read_excel(file_path)

# Interpolation for missing years ----------------------------------------------
# Missing years 2007, 2022, 2023
years_all <- 2001:2025
pop_states[[as.character(2007)]] <- NA
pop_states[[as.character(2010)]] <- NA
pop_states[[as.character(2022)]] <- NA
pop_states[[as.character(2023)]] <- NA

for (yr in c(2007, 2010, 2022, 2023)) {
  for (i in 1:nrow(pop_states)) {
    # Find previous and next available years
    prev_year <- yr - 1
    next_year <- yr + 1
    while (is.na(pop_states[[as.character(prev_year)]][i]) && prev_year>= 2001) {
      prev_year <- prev_year - 1
    }
    while (is.na(pop_states[[as.character(next_year)]][i]) && next_year <= 2025) {
      next_year <- next_year + 1
    }
    # Linear interpolation
    if (prev_year >= 2001 && next_year <= 2025) {
      pop_prev <- pop_states[[as.character(prev_year)]][i]
      pop_next <- pop_states[[as.character(next_year)]][i]  
      pop_states[[as.character(yr)]][i] <- round(
        pop_prev + (pop_next - pop_prev) * (yr - prev_year) / (next_year - prev_year)
      )
    }
  }
}
    
# Reshape to long format --------------------------------------------------------
pop_states_long <- pop_states %>%
  tidyr::pivot_longer(cols = -c("code_state", "name_state", "abbrev_state"),
                      names_to = "year",
                      values_to = "population") %>%
  mutate(year = as.numeric(year),
         population = as.numeric(population)) %>% 
  arrange(code_state, year) %>% 
  mutate(
    code_state = as.numeric(code_state),
    name_state = factor(name_state, levels = name_states),
    abbrev_state = factor(abbrev_state, levels = abbrev_states)
  ) %>% 
  arrange(name_state, year)

# Save -------------------------------------------------------------------------
save(pop_states, file = paste0(DATA_PROCESSED, "/population_data/brazil_states_population_wide_2001_2025.RData"))
saveRDS(pop_states, file = paste0(DATA_PROCESSED, "/population_data/brazil_states_population_wide_2001_2025.rds"))

save(pop_states_long, file = paste0(DATA_PROCESSED, "/population_data/brazil_states_population_2001_2025.RData"))
saveRDS(pop_states_long, file = paste0(DATA_PROCESSED, "/population_data/brazil_states_population_2001_2025.rds"))

# VISUALIZATION ----------------------------------------------------------------
# Plot population trends for all states 
(p_pop_states <- ggplot(pop_states_long, aes(x=year, y=population/1e6)) +
   facet_wrap(.~name_state, scales = "free_y") +
   geom_bar(stat="identity", fill="skyblue3", color="black") +
   labs(
     title = "Population of Brazilian States (2001-2025)",
     x = "Year",
     y = "Number of residents (millions)",
   ) +
   scale_y_continuous(limits = c(0, NA)) +
   theme_template())
ggsave(p_pop_states, 
       filename = "../output/figures/population/brazil_states_population_2001_2025.pdf", 
       width = 18, height = 8)
