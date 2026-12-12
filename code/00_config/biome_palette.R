# ============================================================================ #
# Project: TB air pollution
# Title: Biome palette
# ---------------------------------------------------------------------------- #
# Biome colours and factor levels, sourced from 00_config/init.R so that all
# scripts use the same palette.
# ============================================================================ #

BIOME_COLORS_6 <- c(
    "Amazônia"       = "#228B22",
    "Cerrado"        = "#E6C200",
    "Caatinga"       = "#A65E2E",
    "Mata Atlântica" = "#4169E1",
    "Pampa"          = "#9370DB",
    "Pantanal"       = "#20B2AA"
)
BIOME_LEVELS_6 <- names(BIOME_COLORS_6)

BIOME_COLORS <- BIOME_COLORS_6
BIOME_LEVELS <- BIOME_LEVELS_6
