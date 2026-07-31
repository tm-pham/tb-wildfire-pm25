# ============================================================================ #
# Project initialization
# ============================================================================ #

suppressPackageStartupMessages({
    if (!requireNamespace("here", quietly = TRUE)) {
        stop("Package 'here' is required before project initialization.",
             call. = FALSE)
    }
})

source(here::here("code", "config", "config.R"))
source(here::here("code", "config", "packages.R"))

function_files <- list.files(
    here::here("code", "functions"),
    pattern = "\\.R$",
    full.names = TRUE
)
invisible(lapply(function_files, source))

source(here::here("code", "config", "georeference.R"))
source(here::here("code", "config", "plotting_template.R"))
source(here::here("code", "config", "biome_palette.R"))

message("TB wildfire PM2.5 manuscript-code environment ready: ", PROJECT_ROOT)
