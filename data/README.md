# Data inputs

Paths are resolved by `code/config/config.R` relative to the repository root.

## Committed here

These are small enough to version, and are what Figure 1 runs on:

| Path | Size | Used by |
| --- | --- | --- |
| `processed/TB_data/Brazil_TB_diagnoses_state_monthly_2001_2024.rds` | 36 KB | Figure 1 |
| `processed/population_data/brazil_states_population_2001_2025.rds` | 4 KB | Figure 1 |
| `processed/population_data/brazil_municip_population_2001_2025.rds` | 508 KB | Table 1 |
| `processed/biomes/municipality_biome_lookup.rds` | 20 KB | Figure 2, Table 1 |

## Obtained on first run

Spatial layers are downloaded by `geobr` and cached under
`processed/georeference/geobr_cache/`. `cached_geobr_layer()` falls back to the
geobr GitHub release assets if the package's own download fails.

- `municipality_2020_simplified.rds` (16 MB) — Table 1
- state, biome and microregion layers — Figures 1, 2 and 4

## Not committed

Too large for version control. These have to be placed by hand before Figure 2
and Table 1 will run:

| Path | Size | Source | Used by |
| --- | --- | --- | --- |
| `raw/TB_data/TB_2001_2024.rds` | 63 MB | SINAN | Table 1 |
| `raw/Brazil_land_use/Municipal_Time_Series_of_LULC_in_Proportion_Complete.parquet` | 233 MB | MapBiomas Collection 10 | Table 1 |
| `processed/GFED_pm25/pm25_gfed_municip_monthly.rds` | 53 MB | GFED4.1s, Hu et al. | Figure 2 |
| `processed/GFED_pm25/fire_pm25_monthly_municipality.rds` | 52 MB | GFED4.1s, Hu et al. | Figure 2 |
| `processed/panel_regression_data/brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds` | 3.1 GB | assembled panel | Table 1 |

The last of these is the municipality-month analysis panel: TB counts,
exposure and its lags, climate covariates, and land use, for 5,444
municipalities over 2003-2023 (1,371,888 observations).

`PM25_SOURCE` selects which panel is read (`GFED_fire`, the manuscript primary
exposure, or `wildfire` / `total`); see `code/config/config.R`.

## Model results

The saved model results that Figures 3 and 4 read are committed under
`output/model_summaries/`. Each run folder keeps the `README.txt` recording the
parameters it was fitted with. The fitted model objects themselves (3-7 GB per
run) are not included, so `code/scripts/analysis/` can be read but not re-run
from a clone alone.
