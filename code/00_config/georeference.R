# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: October 2025
# Title: Create table of Brazilian states sorted from North to South (West to East)
# ---------------------------------------------------------------------------- #
# Description:
# Data frame of Brazilian state codes, abbreviations and names, ordered from
# North to South (West to East).
# ============================================================================ #

# State codes-------------------------------------------------------------------
code_states = c(
  12, # Acre (AC)
  13, # Amazonas (AM)
  14, # Roraima (RR)
  11, # Rondônia (RO)
  15, # Pará (PA)
  16, # Amapá (AP)
  17, # Tocantins (TO)
  21, # Maranhão (MA)
  22, # Piauí (PI)
  23, # Ceará (CE)
  24, # Rio Grande do Norte (RN)
  25, # Paraíba (PB)
  26, # Pernambuco (PE)
  27, # Alagoas (AL)
  28, # Sergipe (SE)
  29, # Bahia (BA)
  51, # Mato Grosso (MT)
  50, # Mato Grosso do Sul (MS)
  52, # Goiás (GO)
  53, # Distrito Federal (DF)
  31, # Minas Gerais (MG)
  32, # Espírito Santo (ES)
  33, # Rio de Janeiro (RJ)
  35, # São Paulo (SP)
  41, # Paraná (PR)
  42, # Santa Catarina (SC)
  43  # Rio Grande do Sul (RS)
)

# State abbreviations ----------------------------------------------------------
abbrev_states = c(
  "AC","AM","RR","RO","PA","AP","TO",
  "MA","PI","CE","RN","PB","PE","AL","SE","BA",
  "MT","MS","GO","DF",
  "MG","ES","RJ","SP",
  "PR","SC","RS"
)

# State names ------------------------------------------------------------------
name_states = c(
  "Acre","Amazonas","Roraima","Rondônia","Pará","Amapá","Tocantins",
  "Maranhão","Piauí","Ceará","Rio Grande do Norte","Paraíba","Pernambuco",
  "Alagoas","Sergipe","Bahia",
  "Mato Grosso","Mato Grosso do Sul","Goiás","Distrito Federal",
  "Minas Gerais","Espírito Santo","Rio de Janeiro","São Paulo",
  "Paraná","Santa Catarina","Rio Grande do Sul"
)

# Create state geo reference table ---------------------------------------------
state_table <- data.frame(
  code_state = code_states,
  abbrev_state = abbrev_states,
  name_state = name_states
)

# Save only when the data hash changes -----------------------------------------
# source("01_functions/smart_save_hash.R")
smart_save_hash <- function(data, path, csv_path = NULL) {
  # Save under the name of the object passed in (e.g. state_table)
  obj_name <- if (is.name(substitute(data))) deparse(substitute(data)) else "data"
  
  # MD5 hash of the new data
  new_hash <- digest::digest(data, algo = "md5")
  hash_file <- paste0(path, ".md5")
  
  needs_save <- TRUE
  
  if (file.exists(hash_file)) {
    old_hash <- readLines(hash_file, warn = FALSE)
    
    if (new_hash == old_hash) {
      cat("✓", basename(path), "unchanged (hash match) - skipping\n")
      needs_save <- FALSE
    } else {
      cat("📝", basename(path), "changed (hash mismatch) - updating\n")
    }
  } else {
    cat("📝 Creating", basename(path), "\n")
  }
  
  if (needs_save) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    
    save_env <- new.env()
    assign(obj_name, data, envir = save_env)
    save(list = obj_name, envir = save_env, file = path)
    if (!is.null(csv_path)) {
      write.csv(data, file = csv_path, row.names = FALSE)
    }
    
    # Save hash
    writeLines(new_hash, hash_file)
    
    cat("✓ Files updated\n")
  }
  
  invisible(needs_save)
}

# Save state table with smart save function ------------------------------------
smart_save_hash(
  data = state_table,
  path = "../data/data_raw/georeference/brazil_states_table.RData",
  csv_path = "../data/data_raw/georeference/brazil_states_table.csv"
)
