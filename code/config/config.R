# ============================================================================ #
# Project configuration
# ---------------------------------------------------------------------------- #
# Portable paths and analysis constants for the public manuscript-code repo.
# ============================================================================ #

PROJECT_ROOT <- normalizePath(here::here(), mustWork = TRUE)

DATA_RAW <- file.path(PROJECT_ROOT, "data", "raw")
DATA_PROCESSED <- file.path(PROJECT_ROOT, "data", "processed")

OUTPUT <- file.path(PROJECT_ROOT, "output")
FIGURES <- file.path(OUTPUT, "figures")
TABLES <- file.path(OUTPUT, "tables")
PANEL_RESULTS <- file.path(OUTPUT, "model_summaries")

dir.create(FIGURES, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLES, recursive = TRUE, showWarnings = FALSE)
dir.create(PANEL_RESULTS, recursive = TRUE, showWarnings = FALSE)

# Raw / derived data filenames expected by the manuscript scripts.
TB_DATA <- file.path(DATA_RAW, "TB_data", "TB_2001_2024.rds")
POPULATION_STATE_DATA <- "brazil_states_population_2001_2025.rds"
POPULATION_MUNICIP_DATA <- "brazil_municip_population_2001_2025.rds"

# PM2.5 source selection. The manuscript primary exposure is GFED4.1s
# fire-sourced PM2.5. Sensitivity scripts may override this environment value.
PM25_SOURCE <- Sys.getenv("PM25_SOURCE", unset = "GFED_fire")

REGRESSION_DATA <- switch(
    PM25_SOURCE,
    wildfire = "brazil_tb_pm25_wildfire_collapsed_analysis_data.rds",
    total = "brazil_tb_pm25_total_collapsed_analysis_data.rds",
    GFED_fire = "brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds",
    stop("Invalid PM25_SOURCE. Use 'GFED_fire', 'wildfire', or 'total'.")
)

# Primary manuscript analysis window.
START_DATE <- as.Date("2003-01-01")
END_DATE <- as.Date("2023-12-31")
DATA_START_DATE <- as.Date("2003-01-01")
DATA_END_DATE <- as.Date("2024-12-31")

PRIMARY_PM25_THRESHOLD <- 25
PRIMARY_LAG_MONTHS <- 24
CONLEY_CUTOFF_KM <- 300
SCALE_PER_EXCEEDANCE_DAYS <- 14

OUTCOME_VAR <- "total_cases"
ALPHA <- 0.05
RANDOM_SEED <- 12345

# Figure output defaults. Individual scripts override width/height where a
# composite needs a specific canvas.
FIGURE_DPI <- 300
FIGURE_WIDTH <- 8
FIGURE_HEIGHT <- 6

COLOR_PRIMARY <- "#D12E6CFF"
COLOR_SECONDARY <- "#F4BCB9FF"

`%||%` <- function(x, y) {
    if (is.null(x)) y else x
}
