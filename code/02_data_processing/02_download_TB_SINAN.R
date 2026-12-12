# ==============================================================================
# Title: Read and merge SINAN TB microdata
# Description: Raw .dbc files (one per year) were downloaded on 2025-08-21 from
# https://datasus.saude.gov.br/transferencia-de-arquivos/
# (SINAN -> Dados -> TUBE - Tuberculose -> 2001 to 2025 -> BR). This script
# reads them, merges them and saves one RDS.
# ==============================================================================

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))
# Directories ------------------------------------------------------------------
location_base <- file.path(DATA_RAW, "TB_data") # base directory

# Packages ---------------------------------------------------------------------
#install.packages("remotes")
#library(remotes)  # this is used to download the package below
# remotes::install_github("danicat/read.dbc")
library(read.dbc) # reads the raw .dbc files
library(dplyr)

# Read, merge and export -------------------------------------------------------

all_files <- list.files(location_base, 
                        full.names = TRUE,
                        pattern = ".dbc")

tb_all <- lapply(all_files, read.dbc::read.dbc) %>%
  bind_rows() %>% 
  as_tibble()

# Drop unused factor levels
tb_2001_2024 <- tb_all %>% droplevels()

saveRDS(tb_2001_2024, file = file.path(DATA_RAW, "TB_Data/TB_2001_2024.rds"))
# The RDS takes about 750 MB of RAM when read back. Parquet (arrow) is an
# alternative if memory is a problem.

# Read back to check
tb_data <- readRDS(file.path(normalizePath(file.path(here::here(), "..")), "data/Brazil_TB_2001_2019/data_processed/TB_2001_2019.rds"))
