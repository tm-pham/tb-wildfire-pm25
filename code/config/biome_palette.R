# ============================================================================ #
# Project: TB air pollution
# Title: Canonical biome palette
# ---------------------------------------------------------------------------- #
# Single source of truth for biome colours and factor levels. Sourced from
# code/config/init.R so every analysis / figure script that calls init.R picks
# up the same palette. Update colours here only — the change propagates to
# all downstream scripts on next sourcing.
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
