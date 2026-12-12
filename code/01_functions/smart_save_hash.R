# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2025-11-14
# FUNCTION
# Description: Saves data only when its MD5 hash differs from the stored hash
# ============================================================================ #

smart_save_hash <- function(data, path, csv_path = NULL) {
  # Save under the name of the object passed in (e.g. state_table)
  obj_name <- if (is.name(substitute(data))) deparse(substitute(data)) else "data"
  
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
    
    writeLines(new_hash, hash_file)
    
    cat("✓ Files updated\n")
  }
  
  invisible(needs_save)
}