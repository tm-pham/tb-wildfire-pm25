# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2025-11-14
# FUNCTION
# Description: Function to smartly save data based on hash comparison
# ============================================================================ #

smart_save_hash <- function(data, path, csv_path = NULL) {
  
  # Calculate hash of new data
  new_hash <- digest::digest(data, algo = "md5")
  hash_file <- paste0(path, ".md5")
  
  needs_save <- TRUE
  
  # Check if hash file exists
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
  
  # Save if needed
  if (needs_save) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    
    # Save data
    save(state_table, file = path)
    if (!is.null(csv_path)) {
      write.csv(data, file = csv_path, row.names = FALSE)
    }
    
    # Save hash
    writeLines(new_hash, hash_file)
    
    cat("✓ Files updated\n")
  }
  
  invisible(needs_save)
}