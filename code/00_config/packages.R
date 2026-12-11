# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2025-11-14
# Title: Package Loading and Setup
# Description:
# ============================================================================ #

# Baseline packages required for the project
packages <- c(
  # Data manipulation
  "tidyverse",
  "data.table",
  "lubridate",
  "here",
  "readxl",
  "arrow",
  "stringr",
  "readr",

  # Figures
  "ggplot2",
  "patchwork",
  "scales",
  "viridis",
  "ggthemes",
  "magick",
  "ggridges",

  # Geographical data handling
  "geobr",
  "sf",
  "digest",
  "purrr",
  "broom",

  # Parallel processing
  "future",
  "furrr",

  # Regression
  "marginaleffects",
  "fixest",

  # Distributed lag models & GAMs
  "dlnm",
  "mgcv",
  "splines"
)

# Install missing packages
new_packages <- packages[!(packages %in% installed.packages()[, "Package"])]
if (length(new_packages)) install.packages(new_packages)

# Load all packages
suppressPackageStartupMessages({
  invisible(lapply(packages, library, character.only = TRUE))
})

# Print session info for reproducibility
cat("Packages loaded successfully\n")
cat("R version:", R.version.string, "\n")
cat("Date:", Sys.Date(), "\n")
