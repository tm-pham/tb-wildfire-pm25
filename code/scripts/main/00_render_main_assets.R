# ============================================================================ #
# Render main manuscript assets
# ---------------------------------------------------------------------------- #
# Runs Figure 1-4 and Table 1 scripts in manuscript order.
# ============================================================================ #

source(here::here("code", "scripts", "main",
                  "Figure1_TB_state_map_timeseries.R"))
source(here::here("code", "scripts", "main",
                  "Figure2_wildfire_pm25_exceedance_biome.R"))
source(here::here("code", "scripts", "main",
                  "Figure3_threshold_biome_lag_response.R"))
source(here::here("code", "scripts", "main",
                  "Figure4_attributable_fraction.R"))
source(here::here("code", "scripts", "main",
                  "Table1_descriptive_by_biome.R"))
