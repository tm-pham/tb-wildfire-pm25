# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2025-11-14
# Title: Initialization Script
# ---------------------------------------------------------------------------- #
# Description: 
# Source this at the top of any analysis script:
# source(here::here("init.R"))
# ============================================================================ #
# Suppress startup messages
suppressPackageStartupMessages({
  
  # Essential package for paths
  if (!require("here")) install.packages("here")
  library(here)
  
  cat("\n")
  cat("=========================================================================================\n")
  cat("TB-PM2.5 Analysis Environment\n")
  cat("=========================================================================================\n")
  cat("Loading configuration...\n")
  
  # Load configuration
  source(here("00_config", "config.R"))
  cat("✓ Configuration loaded\n")
  
  # Load packages
  source(here("00_config", "packages.R"))
  cat("✓ Packages loaded\n")
  
  # Load all custom functions
  cat("Loading custom functions...\n")
  function_files <- list.files(
    here("01_functions"),
    pattern = "\\.R$",
    full.names = TRUE
  )
  invisible(lapply(function_files, source))
  cat("✓", length(function_files), "function files loaded\n")
  
  # Load model specifications
  cat("Loading model specifications...\n")
  spec_files <- list.files(
    here("00_specs"),
    pattern = "\\.R$",
    full.names = TRUE
  )
  invisible(lapply(spec_files, source))
  cat("✓", length(spec_files), "model specification files loaded\n")
  
  # Load geographical data
  cat("Loading geographical data...\n")
  source(here("00_config", "georeference.R"))
  
  # Load municipality/state code table
  .state_codes_file <- paste0(DATA_RAW, "/population_data/brazil_municip_state_codes.xlsx")
  if (file.exists(.state_codes_file)) state_municip_table <- read_xlsx(.state_codes_file)
  
  
  cat("✓ Geographical data loaded\n")
  
  # Load plotting template
  cat("Loading plotting template...\n")
  source(here("00_config", "plotting_template.R"))
  cat("✓ Plotting template loaded\n")

  # Load canonical biome palette
  source(here("00_config", "biome_palette.R"))
  cat("✓ Biome palette loaded\n")
  
  cat("=========================================================================================\n")
  cat("Environment ready! Date:", as.character(Sys.Date()), "\n")
  cat("Working directory:", here(), "\n")
  cat("=========================================================================================\n\n")
})