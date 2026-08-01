# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Urban land share per municipality-year
# ---------------------------------------------------------------------------- #
# Description:
# Extracts the urban-area proportion series from the MapBiomas land-use file.
# Used for the urban land share row of Table 1; it is a descriptive covariate,
# not an adjustment in the primary model.
#
# The source file is wide, with one column per land-use class and lag. All
# Urban_Area columns are reshaped to long format here and the panel build
# (08_build_analysis_panel.R) selects the contemporaneous one,
# land_use_type == "Urban_Area_lag_0".
#
# Data source: MapBiomas Collection 10.
#
# Input:  {DATA_RAW}/Brazil_land_use/
#           Municipal_Time_Series_of_LULC_in_Proportion_Complete.parquet
# Output: {DATA_PROCESSED}/Brazil_land_use/
#           Brazil_land_use_urban_area_proportion_municip_yearly.rds
# ============================================================================ #

source(here::here("code", "config", "init.R"))

OUT_DIR <- file.path(DATA_PROCESSED, "Brazil_land_use")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

IN_FILE <- file.path(DATA_RAW, "Brazil_land_use",
                     "Municipal_Time_Series_of_LULC_in_Proportion_Complete.parquet")
stopifnot(file.exists(IN_FILE))

land_use_prop <- arrow::read_parquet(IN_FILE)

urban_area_cols <- grep("Urban_Area", colnames(land_use_prop), value = TRUE)
stopifnot(length(urban_area_cols) > 0)

urban_area_municip_yearly <- land_use_prop %>%
    dplyr::select(dplyr::any_of(c("CD_MUN", "year")),
                  dplyr::all_of(urban_area_cols)) %>%
    tidyr::pivot_longer(
        cols      = dplyr::all_of(urban_area_cols),
        names_to  = "land_use_type",
        values_to = "proportion"
    ) %>%
    mutate(
        code_municip  = as.numeric(stringr::str_sub(CD_MUN, 1, 6)),
        code_municip7 = as.numeric(CD_MUN)
    )

saveRDS(urban_area_municip_yearly,
        file.path(OUT_DIR,
                  "Brazil_land_use_urban_area_proportion_municip_yearly.rds"))

cat(sprintf("Rows: %s | land-use series: %s\n",
            format(nrow(urban_area_municip_yearly), big.mark = ","),
            paste(urban_area_cols, collapse = ", ")))
