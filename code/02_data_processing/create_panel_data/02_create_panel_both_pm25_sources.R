# Builds the regression panel for each PM2.5 source (GFED fire, wildfire, total)
cat("========================================\n\n")
cat("Running analysis for both PM2.5 sources\n")
cat("========================================\n\n")

# GFED fire-sourced PM2.5
cat("🔥 GFED wildfire-related PM2.5\n")
Sys.setenv(PM25_SOURCE = "GFED_fire")
source(here::here("02_data_processing/create_panel_data/02_prepare_panel_TB_pm25_data.R"))
cat("\n\n")

# Run for wildfire PM2.5
cat("🔥 WILDFIRE PM2.5\n")
Sys.setenv(PM25_SOURCE = "wildfire")
source(here::here("02_data_processing/create_panel_data/02_prepare_panel_TB_pm25_data.R"))
cat("\n\n")

# Run for total PM2.5
cat("🌍 TOTAL PM2.5\n")
Sys.setenv(PM25_SOURCE = "total")
source(here::here("02_data_processing/create_panel_data/02_prepare_panel_TB_pm25_data.R"))

cat("\n✓ Both analyses complete!\n")


