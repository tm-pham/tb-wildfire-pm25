# ================================ INFOS =======================================
# downloaded from https://datasus.saude.gov.br/transferencia-de-arquivos/
# on 2025-08-21. Steps: SINAN->Dados->TUBE - Tuberculose->2025 to 2001->BR
# then download each .dbc data

# ============================= STEP 0: SETWD ==================================
# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))
# ======================== STEP 1: SET DIRECTORIES ==============================
location_base <- file.path(DATA_RAW, "TB_data") # base directory

# ======================== STEP 2: LOAD PACKAGES ===============================
#install.packages("remotes")
#library(remotes)  # this is used to download the package below
# remotes::install_github("danicat/read.dbc")
library(read.dbc) # this package is used to open the .dbc (the raw TB) files
library(dplyr)    # work with data

# ===================== STEP 3: READ, MERGE AND EXPORT =========================

all_files <- list.files(location_base, 
                        full.names = TRUE,
                        pattern = ".dbc")

tb_all <- lapply(all_files, read.dbc::read.dbc) %>%
  bind_rows() %>% 
  as_tibble()

# this line was only needed because I originally downloaded data up to 2025, 
# but it's not complete so we opted to crop until 2019
tb_2001_2024 <- tb_all %>% droplevels()

# export
saveRDS(tb_2001_2024, file = file.path(DATA_RAW, "TB_Data/TB_2001_2024.rds"))
# note: exported as RDS here but in my tests reading it back occupies around 750MB 
# RAM. If this is a problem, another option is exporting as .parquet (using `arrow` package)

# test: read back and check if everything looks alright
tb_data <- readRDS(file.path(normalizePath(file.path(here::here(), "..")), "data/Brazil_TB_2001_2019/data_processed/TB_2001_2019.rds"))
