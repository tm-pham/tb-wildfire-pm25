# Data inputs

Paths are set in `code/00_config/config.R`: `data/raw/` (`DATA_RAW`) and
`data/processed/` (`DATA_PROCESSED`) under the repository root.

## Committed here

Small aggregated files, enough to run the Figure 1 demo from a clean clone:

| Path under `processed/` | Content | Used by |
| --- | --- | --- |
| `TB_data/Brazil_TB_diagnoses_state_monthly_2001_2024.rds` | TB notifications (new and relapse cases) per state and month | Figure 1 |
| `population_data/brazil_states_population_2001_2025.rds` | IBGE population per state and year | Figure 1 |
| `population_data/brazil_municip_population_2001_2025.rds` | IBGE population per municipality and year | Table 1, panel build |
| `biomes/municipality_biome_lookup.rds` | Majority-overlap biome of each municipality | Figure 2, Table 1 |

The state-month TB file was rebuilt for the revision (new and relapse cases,
residence at notification). It contains no individual records.

Spatial layers are downloaded by `geobr` on first use and cached under
`processed/georeference/geobr_cache/`.

## Raw inputs (not redistributed)

Obtain each input from its source and place it under `data/raw/` as shown. The
scripts in `code/02_data_processing/` read them from there.

| Path under `raw/` | Source | Read by |
| --- | --- | --- |
| `TB_data/TB_2001_2024.rds` | SINAN TUBE notification records, per-year `.dbc` files from [DATASUS](https://datasus.saude.gov.br/transferencia-de-arquivos/), read with `read.dbc` and row-bound | `02_download_TB_SINAN.R` writes it |
| `population_data/` | IBGE population estimates ([SIDRA table 6579](https://sidra.ibge.gov.br/tabela/6579)) | `02_create_brazil_*_population_data.R` |
| `GFED_fire_sourced_PM2.5/` | GFED4.1s wildfire-related PM2.5, Hu et al. 2025, [Zenodo](https://doi.org/10.5281/zenodo.15493914), cropped to Brazil by `extract_brazil_firepm25.sh` | `02_extract_muni_gfed_fire_pm25.R` |
| `QFED_fire_sourced_PM2.5/` | QFED2.5 wildfire-related PM2.5, [Zenodo](https://doi.org/10.5281/zenodo.15496596), cropped by `extract_brazil_qfed_pm25.sh` | `02_extract_muni_qfed_fire_pm25.R` |
| `PM25_WILDFIRE_MUNICIPALITIES/` | Municipality-day wildfire-related PM2.5 prepared by the study team, read as the QFED2.5 exposure (`PM25_SOURCE=wildfire`) of the inventory sensitivity analysis | `create_panel_data/02_create_wildfire_pm25_datasets.R` |
| `CAMS_MUNICIPALITIES/`, `ERA5_MUNICIPALITIES/` | CAMS EAC4 (temperature, relative humidity, NO2, O3) and ERA5 (precipitation), municipality-day values | `climate_land_use/02_brazil_climate_data_prep.R` |
| `Brazil_land_use/` | MapBiomas Collection 10 municipal land-use time series | `climate_land_use/00_brazil_land_use_data_prep.R` |
| `SPEI_drought_index/` | SPEIbase v2.11 NetCDF | `climate_land_use/03_extract_muni_spei_drought.R` |
| `SHP_ignitions/` | Global Fire Atlas ignitions, [Zenodo](https://zenodo.org/records/11400062) | `climate_land_use/04_extract_muni_gfa_fire_activity.R` |

Leprosy notifications (SINAN HANS) and appendicitis and malnutrition hospital
admissions (SIH-SUS) are downloaded from DATASUS by `02_fetch_leprosy_SINAN.R`,
`02_fetch_appendicitis_SIH.R` and `02_fetch_malnutrition_SIH.R`.

The exact file names each script expects are given at the top of the script.

## Derived files (not committed)

The data-preparation scripts write the processed exposure, covariate and
outcome files and the analysis panels under `data/processed/`. The main panel
(`panel_regression_data/brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds`)
holds TB counts, exposure lags, climate covariates and land use for 5,544
municipalities by month and is several GB. These files are too large for
version control and are rebuilt by the scripts.
