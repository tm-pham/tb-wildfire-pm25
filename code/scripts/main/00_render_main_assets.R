# ============================================================================ #
# Render main manuscript assets
# ---------------------------------------------------------------------------- #
# Runs Figure 1-4 and Table 1 scripts in manuscript order.
#
# Figures 1, 3 and 4 run from a clean clone. Figure 2 and Table 1 additionally
# need the large exposure, land-use and panel files described in
# data/README.md; if those are absent the script reports it and continues.
# ============================================================================ #

render_asset <- function(script, requires_large_inputs = FALSE) {
    message("\n=== ", script, " ===")
    tryCatch(
        source(here::here("code", "scripts", "main", script)),
        error = function(e) {
            if (!requires_large_inputs) stop(e)
            message("SKIPPED: ", conditionMessage(e),
                    "\n  This asset needs the large inputs listed in ",
                    "data/README.md.")
            NULL
        }
    )
    invisible(NULL)
}

render_asset("Figure1_TB_state_map_timeseries.R")
render_asset("Figure2_wildfire_pm25_exceedance_biome.R",
             requires_large_inputs = TRUE)
render_asset("Figure3_threshold_biome_lag_response.R")
render_asset("Figure4_attributable_fraction.R")
render_asset("Table1_descriptive_by_biome.R",
             requires_large_inputs = TRUE)
