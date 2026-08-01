# Data inputs

Paths are resolved by `code/config/config.R` relative to the repository root.

## Committed here

These files are the demo dataset. Together with the saved model results under
`output/model_summaries/`, they are what Figures 1, 3 and 4 run on from a clean
clone, with no further downloads. They are real (not simulated) data, small
enough to version:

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

## Raw inputs for the data-preparation pipeline

`code/scripts/data_prep/` rebuilds the panel from these. None are
redistributed here; obtain each from its source and place it as shown.

| Path under `raw/` | Source |
| --- | --- |
| `TB_data/TB_2001_2024.rds` | SINAN TUBE, per-year `.dbc` from [DATASUS](https://datasus.saude.gov.br/transferencia-de-arquivos/), read with `read.dbc` and row-bound |
| `population_data/brazil_population_estimates_municip_2001_2025.xlsx` | IBGE [SIDRA table 6579](https://sidra.ibge.gov.br/tabela/6579) |
| `GFED_fire_sourced_PM2.5/Brazil/brazil_firepm25_{YEAR}.nc` | Hu et al. 2025, [Zenodo](https://doi.org/10.5281/zenodo.15493914), cropped to Brazil |
| `CAMS_MUNICIPALITIES/CAMS_daily_{YEAR}.parquet` | CAMS EAC4, municipality-level daily (temperature, NO2) |
| `ERA5_MUNICIPALITIES/ERA5_daily_{YEAR}.parquet` | ERA5-Land, municipality-level daily (precipitation) |
| `Brazil_land_use/Municipal_Time_Series_of_LULC_in_Proportion_Complete.parquet` | MapBiomas Collection 10 |

Biome assignment needs no raw download: step 7 pulls the geometries from
`geobr`.

## Not committed

Derived products, too large for version control. Each is written by the
data-preparation step shown, and has to exist before Figure 2 and Table 1 will
run:

| Path under `processed/` | Approx. size | Built by | Used by |
| --- | --- | --- | --- |
| `GFED_pm25/pm25_gfed_municip_monthly.rds` | 53 MB | `04_extract_gfed_pm25.R` | Figure 2 |
| `GFED_pm25/fire_pm25_monthly_municipality.rds` | 52 MB | `04_extract_gfed_pm25.R` | Figure 2, panel build |
| `panel_regression_data/brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds` | several GB | `08_build_analysis_panel.R` | Table 1, model fitting |

The raw SINAN file and the MapBiomas parquet listed in the previous section are
also read directly by Table 1.

The last row is the municipality-month analysis panel: TB counts, exposure and
its lags, climate covariates and land use, for 5,444 municipalities over
2003-2023 (1,371,888 observations, about 165 columns).

`PM25_SOURCE` selects which panel is read (`GFED_fire`, the manuscript primary
exposure, or `wildfire` / `total`); see `code/config/config.R`. The lean build
in `code/scripts/data_prep/` covers `GFED_fire`.

## Model results

The saved model results that Figures 3 and 4 read are committed under
`output/model_summaries/`. Each run folder keeps the `README.txt` recording the
parameters it was fitted with. The fitted model objects themselves (3-7 GB per
run) are not included, so `code/scripts/analysis/` can be read but not re-run
from a clone alone.
