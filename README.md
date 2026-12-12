# Wildfire-related PM2.5 and tuberculosis notifications in Brazil

Code for the paper:

**Impact of wildfire-related fine particulate matter on tuberculosis notifications in Brazil: a nationwide panel study**

Thi Mui Pham, PhD; Thiago Mendonça, MSc; Yue Zhang, PhD; Derek Mallia, PhD; Julio Croda, MD, PhD; Ted Cohen, PhD; Jason Andrews, MD; Weeberb J. Réquia\*, PhD; Katharine S. Walter\*, PhD

\* These authors contributed equally and are joint senior authors.

Preprint: https://doi.org/10.64898/2026.07.01.26356762

The models, Conley standard errors and attributable fractions are also
available as an R package, [paneldlm](https://github.com/tm-pham/paneldlm).

## Changes since the first release

This branch has the code for the revised paper. The main changes:

- TB notifications are new and relapse cases only, counted in the
  municipality of residence at notification (`01_functions/coalesce_municip.R`).
  This adds back São Paulo notifications from 2013. The fitted sample is
  1,504,346 notifications in 5,544 municipalities, 2005 to 2023.
- The Conley standard errors now partial out the fixed effects and covariates
  (`vcov_conley_bam()` in `01_functions/spline_DLM_bam.R`), and a C-SCPC
  interval is added as a check (`03_diagnostics/scpc_stageB.R`).
- Attributable fractions use the fitted municipality-months only.
- New sensitivity, negative-control and effect-modification analyses (listed
  in step 2 below).
- All saved results are from the November 2026 refits. The main estimate is
  an average monthly increase of 2.7% (95% CI 1.4 to 4.1) in the TB
  notification rate per 14 additional high-exposure days, peaking at a lag of
  11 months.
- The folders follow the layout of the analysis code, so scripts run unchanged.

## Repository layout

```text
code/                         here::here() root (code/code.Rproj)
  00_config/                  Paths, packages, map layers, plotting constants
  01_functions/               Model fitting, Conley SEs, C-SCPC, attributable
                              fractions, lag construction, helpers
  02_data_processing/         Raw sources to the municipality-month panels
    climate_land_use/         Climate, land use, SPEI drought, Global Fire Atlas
    create_panel_data/        Main panel and the panels of the sensitivity analyses
  03_diagnostics/             Model diagnostics and C-SCPC intervals
  04_analysis/                Model fits and attributable fractions
    threshold/                Threshold (high-exposure-day) models
    continuous/DLNM/          Concentration-based DLNM (Supplementary S2.8)
  05_visualization/
    manuscript_figures/       Figures 1-4, Table 1, Source Data workbook,
                              Supplementary Tables 1-2
      supplement/             Supplementary figures
  00_chpc_scripts/            SLURM job template for the long fits
  00_release/                 summarise_run.R (builds output/models summaries)

data/                         Inputs (see data/README.md). Only small derived
                              files are committed.

output/
  models/panel_regression/    Saved results of every model in the paper, one
                              folder per run (CSV and text only)
  figures/manuscript/         Plotted values and captions of Figures 1-4
  tables/manuscript/          Table 1 and Supplementary Tables 1-2 (CSV)
```

Run scripts from inside `code/`, where `here::here()` finds `code.Rproj`.
From the repository root the scripts cannot find `00_config/init.R`. Each
script first sources `00_config/init.R`, which reads `config.R` and loads the
packages and the functions in `01_functions/`.

Three environment variables change the defaults: `TB_PROJECT_ROOT` (where the
data are, default the repository root), `TB_OUTPUT_ROOT` (where results go,
default the repository root) and `PM25_SOURCE` (`GFED_fire`, the main
exposure and the default, or `wildfire` for the QFED2.5 analysis in S3.2).

## 1. System requirements

The analysis was run with R 4.5.2 on macOS and on the University of Utah
CHPC cluster (Linux, mgcv 1.9.3), which gave the same result for the main
model. Package versions on the laptop:

| Package | Version | Package | Version |
| --- | --- | --- | --- |
| mgcv | 1.9.4 | dlnm | 2.4.10 |
| fixest | 0.13.2 | data.table | 1.18.6.1 |
| dplyr | 1.2.1 | tidyr | 1.3.1 |
| tidyverse | 2.0.0 | purrr | 1.1.0 |
| ggplot2 | 4.0.3 | patchwork | 1.3.2 |
| cowplot | 1.2.0 | scales | 1.4.0 |
| ggthemes | 5.1.0 | ggridges | 0.5.7 |
| viridis | 0.6.5 | colorspace | 2.1.2 |
| magick | 2.9.0 | sf | 1.1.1 |
| geobr | 1.9.1 | terra | 1.9.11 |
| exactextractr | 0.10.1 | spdep | 1.4.2 |
| arrow | 22.0.0 | readxl | 1.5.0 |
| readr | 2.1.5 | lubridate | 1.9.5 |
| stringr | 1.5.2 | here | 1.0.2 |
| digest | 0.6.39 | broom | 1.0.10 |
| future | 1.67.0 | furrr | 0.3.1 |
| marginaleffects | 0.30.0 | MASS | 7.3.65 |
| matrixStats | 1.5.0 | Rcpp | 1.1.2 |
| zoo | 1.8.14 | DHARMa | 0.4.7 |
| openxlsx | 4.2.8.1 | flextable | 0.9.11 |
| officer | 0.7.4 | rnaturalearth | 1.2.0 |
| read.dbc | 1.2.0 | microdatasus | 3.0.0 |
| sidrar | 0.2.9 | healthbR | 0.2.0 |
| foreign | 0.8.90 | curl | 8.1.0 |

`read.dbc`, `microdatasus`, `sidrar` and `healthbR` are only needed to
download the raw data, and `terra` and `exactextractr` (with GDAL and PROJ)
only to extract the gridded exposures.

### Hardware

A national municipality-level fit needs 40 to 110 GB of memory and took about
6 h on an Apple M4 Pro laptop with 48 GB of RAM (about 35 h on older cluster
nodes). Data preparation, microregion fits and figures run on a desktop.

## 2. Installation

There is no build step. Clone the repository and source
`code/00_config/packages.R` once to install missing packages.

## 3. Demo

Figures 1, 3 and 4 run from a clean clone:

```sh
cd code
Rscript -e 'source("05_visualization/manuscript_figures/Fig1_TB_state_map_timeseries.R")'
Rscript -e 'source("05_visualization/manuscript_figures/Fig3v2_threshold_biome_composite.R")'
Rscript -e 'source("05_visualization/manuscript_figures/Fig5c_PAF_microregion_year_biome.R")'
```

Figure 1 uses the committed state-level data. Figures 3 and 4 use small
aggregated result files (`.rds`) in the run folders under
`output/models/panel_regression/`. Each script writes the figure, its plotted
values and caption to `output/figures/manuscript/`, and the plotted values
match the committed CSV files. Each takes under a minute. The first run needs
a network connection to download map boundaries with `geobr`.

Figure 2 needs the daily exposure data (step 1), and the supplementary figures
need the fitted models, which are too large to include.

## 4. How to run the analysis

Each analysis script writes a time-stamped folder under
`output/models/panel_regression/<analysis>/` with its settings (`README.txt`),
a log and the results.

### Step 1. Raw data and the municipality-month panel

| Order | Script (under `code/02_data_processing/`) | Produces |
| --- | --- | --- |
| 1 | `02_download_TB_SINAN.R` | SINAN TB notification records, 2001-2024 |
| 2 | `00_tb_incidence_dt_diag.R` | Municipality-month and state-month TB counts (new and relapse cases, by date of diagnosis) |
| 3 | `02_tb_data_diagnostic_test.R` | GeneXpert coverage per municipality-year |
| 4 | `02_create_brazil_municip_population_data.R`, `02_create_brazil_states_population_data.R` | IBGE population denominators |
| 5 | `extract_brazil_firepm25.sh`, `02_extract_muni_gfed_fire_pm25.R` | GFED4.1s wildfire-related PM2.5 per municipality-day and month |
| 6 | `extract_brazil_qfed_pm25.sh`, `02_extract_muni_qfed_fire_pm25.R`, `create_panel_data/02_create_qfed_pm25_datasets.R` | QFED2.5 aggregates used in the inventory comparison |
| 7 | `create_panel_data/02_create_gfed_pm25_datasets.R`, `create_panel_data/02_create_wildfire_pm25_datasets.R` | State and municipality exposure aggregates |
| 8 | `climate_land_use/02_brazil_climate_data_prep.R` | Temperature, precipitation, relative humidity, NO2 and O3 |
| 9 | `climate_land_use/00_brazil_land_use_data_prep.R` | MapBiomas land use |
| 10 | `create_panel_data/04_assign_municipality_biomes.R` | Biome of each municipality |
| 11 | `create_panel_data/02_create_panel_both_pm25_sources.R` (runs `02_prepare_panel_TB_pm25_data.R`) | The analysis panels, with the exposure and climate lags |

The panels for the other analyses are built from the main panel by the
scripts listed with each analysis below.

### Step 2. Model fits

Each fit is one script, run from `code/` with its settings as environment
variables:

```sh
cd code
PM25_SOURCE=GFED_fire THRESHOLD=15 Rscript -e 'source("04_analysis/threshold/01_spline_DLM/run_spline_threshold_penalized.R")'
```

On a SLURM cluster, `code/00_chpc_scripts/run_fit.slurm` runs one fit per job
(`sbatch --export=ALL,RSCRIPT=<script>,<settings> run_fit.slurm`, after setting
the partition and account).

`TH` stands for `04_analysis/threshold`. All fits use `PM25_SOURCE=GFED_fire`
unless stated.

| Paper section | Script | Settings | Extra inputs (build first) |
| --- | --- | --- | --- |
| Main model (Fig. 3A-B), S3.14 Conley cutoff | `TH/01_spline_DLM/run_spline_threshold_penalized.R` | none | |
| S3.1 thresholds (Fig. 3A) | same | `THRESHOLD=15` or `35` | |
| S3.2 QFED2.5 inventory | same | `PM25_SOURCE=wildfire` | |
| S3.3 NO2 adjustment | same | `RUN_STAGE_C=TRUE STAGE_B_REF_RUN=<main run folder>` | |
| S3.11 without GeneXpert | same | `DROP_GENEXPERT=TRUE` | |
| S3.19 never-exposed municipalities excluded | same | `EXCLUDE_NEVER_EXPOSED=TRUE` | |
| Attributable fractions (Fig. 4A-B) | `TH/01_spline_DLM/04_compute_PAF_spline_DLM.R` | run folder set at the top | main fit |
| Biome groups (Fig. 3C-D), S4.4 | `TH/12_biome/01_fit_biome.R` | none | |
| Biome attributable fractions (Fig. 4C-D) | `TH/12_biome/03_compute_PAF_biome.R` | run folder set at the top | biome fit |
| S2.5, S3.14 C-SCPC interval | `03_diagnostics/scpc_stageB.R` | `STAGE_B_RUN=<main run folder>` | main fit |
| S2.8 concentration-based DLNM (monthly 90th percentile) | `04_analysis/continuous/DLNM/run_penalized_DLNM_pm25.R`, then `recompute_conley_partial_out_dlnm.R` | `DLNM_RUN=<run folder>` for the second | |
| S2.8 concentration-based DLNM (monthly mean) | `04_analysis/continuous/DLNM/run_penalized_DLNM_pm25_mean.R` | none (runs the script above with the monthly mean) | |
| S3.4 O3 adjustment | `TH/04_go3/run_spline_threshold_penalized_go3.R` | `STAGE_B_REF_RUN=<main run folder>` | |
| S3.5 drought (SPEI-12) | `TH/20_drought_spei/run_spei_sensitivity.R` | none | `climate_land_use/03_extract_muni_spei_drought.R`, `create_panel_data/13_prepare_spei_sensitivity_panel.R` |
| S3.6 relative humidity | `TH/22_relative_humidity/run_humidity_sensitivity.R` | none | `create_panel_data/15_prepare_humidity_sensitivity_panel.R` |
| S3.7 agricultural expansion | `TH/09_farming_proportion/run_farming_sensitivity_lagged_penalized.R` | none | |
| S3.8 burning season | `TH/27_burning_season/run_burning_season.R` | `SEASON_SPLIT=outcome` | |
| S3.9 microregions | `TH/16_microregion/01_run_spline_threshold_microregion.R` | `THRESHOLD=15`, `25` or `35` | `create_panel_data/06_aggregate_to_microregion.R` |
| S3.10 bacteriologically confirmed cases | `TH/18_bacteriological_confirmation/run_bac_confirmed_penalized.R` | `BAC_RULE=culture_xpert` or `smear_inclusive` | `create_panel_data/09_prepare_bac_confirmed_panel_data.R` |
| S3.12 lag window 1-36 months | `TH/21_lag36/run_spline_threshold_penalized_lag36.R` | none | `TH/21_lag36/build_lag36_minimal_panel.R` |
| S3.13 de-seasonalized exposure | `TH/25_deseasonalized_exposure/run_deseasonalized_exposure.R` | none | |
| S3.15 distant-exposure placebo | `TH/11_distant_PM25/penalized/run_distant_penalized_nce.R` | `DISTANT_SEED=<seed>`, one fit per donor pairing. The Supplement reports 30 pairings: seeds 1-21, 24, 26-29 and 36-39 | `create_panel_data/03_create_distant_pairs.R` |
| S3.15 collapsed-lag permutation | `TH/11_distant_PM25/run_distant_substitution_perm.R` | none | `create_panel_data/03_create_distant_pairs.R` |
| S3.16.1 leprosy (negative-control outcome) | `TH/negative_control_outcome/leprosy/run_spline_threshold_penalized_leprosy.R` | none | `02_fetch_leprosy_SINAN.R` |
| S3.16.2 appendicitis (negative-control outcome) | `TH/negative_control_outcome/appendicitis/run_spline_threshold_penalized_appendicitis.R` | none | `02_fetch_appendicitis_SIH.R`, `create_panel_data/12_prepare_appendicitis_nco_panel_data.R` |
| S3.17.1 local fire activity | `TH/23_local_fire_activity/run_local_fire_sensitivity.R` | none | `climate_land_use/04_extract_muni_gfa_fire_activity.R`, `create_panel_data/16_prepare_fire_activity_sensitivity_panel.R` |
| S3.17.1 transported smoke | `TH/23_local_fire_activity/run_transported_smoke.R` | `LOCAL_FIRE_SCALE=muni` or `micro` | as above |
| S3.17.2 malnutrition admissions | `TH/24_malnutrition/run_malnutrition_outcome.R` | none | `02_fetch_malnutrition_SIH.R` |
| S3.18 migration | `TH/26_migration/run_migration_sensitivity.R` | `MIGRATION_SPEC=no_immigrant_cases`, `no_roraima` or `no_twin_cities` | `create_panel_data/17_prepare_migration_sensitivity_panel.R` |
| S4.1 age | `TH/16_microregion/05_run_age_interaction_microregion.R` | none | `create_panel_data/01b_fetch_age_populations.R`, `create_panel_data/02_prepare_age_stratified_panel_data.R` |
| S4.2 HIV status (Supplementary Figs. 51-52) | `TH/14_hiv_stratification/run_hiv_interaction.R` | none | `create_panel_data/05_prepare_hiv_stratified_panel_data.R` |
| S4.3 sex | `TH/17_sex_stratification/run_sex_stratified_penalized.R` | `MAX_LAG=36 SEX_FIT_ORDER=male` and `female` | `create_panel_data/01c_fetch_sex_populations.R`, `create_panel_data/07_prepare_sex_stratified_counts.R` |
| S5 model diagnostics | `03_diagnostics/run_penalized_DLM_diagnostics.R` | main run folder set at the top | main fit |

The 14-day contrast (S2.4) is the difference between the 95th and 25th
percentiles of fire-event duration in the Global Fire Atlas (15 days and 1
day, Brazil and 300 km around it). `05_visualization/exploratory/brazil_fire_duration.R`
computes these durations for Brazil only (2003-2022), so its percentiles can
differ slightly.

### Step 3. Figures and tables

The scripts are in `code/05_visualization/manuscript_figures/` and name the
run folders they read near the top.

| Item | Script |
| --- | --- |
| Figure 1 | `Fig1_TB_state_map_timeseries.R` |
| Figure 2 | `Fig2v4_GFED_map_season_episodes.R` (with `SHOW_ARC=1`) |
| Figure 3 | `Fig3v2_threshold_biome_composite.R` |
| Figure 4 | `Fig5c_PAF_microregion_year_biome.R` |
| Table 1 | `Table1_descriptive_by_biome.R` |
| Source Data workbook | `SourceData_workbook.R` (run after the figure scripts; writes `output/Source_Data.xlsx`) |
| Supplementary Table 1 | `TableS_state_abbreviations.R` |
| Supplementary Table 2 | `TableS1_PM25_summary_by_state.R` |

| Supplementary Fig. | Script (in `supplement/`) |
| --- | --- |
| 1 | `FigS_spatial_units.R` |
| 2 | `FigS_ever_high_exposure_municipalities_map.R` |
| 3 | `FigS_GFED_composite_map_timeseries_exceedance.R` |
| 4 | `FigS_pm25_exceedance_days_incl_zero_months.R` |
| 5 | `FigS_GFED_smoke_duration_by_year.R` |
| 6 | `FigS_temperature_precipitation_timeseries.R` |
| 7 | `FigS_NO2_timeseries.R` |
| 8 | `FigS_go3_timeseries.R` |
| 9 | `FigS_land_use_farming.R` |
| 10 | `FigS_biome_fire_regime_context.R` |
| 11 | `FigS_drought_index_spei.R` |
| 12 | `FigS_leprosy_notifications_timeseries.R` |
| 13 | `FigS_appendicitis_admissions_timeseries.R` |
| 14 | `FigS_malnutrition_admissions_timeseries.R` |
| 15 | `FigS_geneXpert_coverage.R` |
| 16 | Directed acyclic graph, drawn by hand (no script) |
| 17 | `FigS_PM25_variance_decomposition.R` |
| 18 | `FigS_pm25_step_contrasts_avg_monthly.R` (after `FigS_pm25_exposure_response_recentered.R` for both DLNM runs) |
| 19-20 | `FigS_pm25_exposure_response_recentered.R` (`DLNM_RUN=<run folder>`; the default is the 90th-percentile run) |
| 21 | `FigS_threshold_lag_response_curves.R` |
| 22 | `FigS_threshold_peak_lag_distribution.R` |
| 23 | `FigS_wildfire_composite_map_timeseries_exceedance.R` |
| 24 | `FigS_GFED_QFED_concentration_comparison.R` |
| 25 | `FigS_GFED_QFED_exceedance_comparison.R` |
| 26 | `FigS_wildfire_GFED_inventory_comparison.R` |
| 27 | `FigS_PM25_lagresponse_NO2_copollutant.R` |
| 28 | `FigS_PM25_lagresponse_O3_copollutant.R` |
| 29 | `FigS_spei_drought_sensitivity.R` |
| 30 | `FigS_humidity_sensitivity.R` |
| 31 | `FigS_farming_lagged_sensitivity.R` |
| 32 | `FigS_burning_season_sensitivity.R` |
| 33 | `FigS_microregion_vs_main_lag_response.R` |
| 34 | `FigS_bac_confirmed_proportion.R` |
| 35-36 | `FigS_bac_confirmed_sensitivity.R` |
| 37 | `FigS_geneXpert_adjustment_sensitivity.R` |
| 38 | `FigS_lag_window_sensitivity.R` |
| 39 | `FigS_deseasonalized_exposure_sensitivity.R` |
| 40 | `FigS_conley_cutoff_sensitivity.R` |
| 41 | `FigS_distant_penalized_permutation.R` (the 30 pairings reported in S3.15) |
| 42 | `FigS_leprosy_negative_control.R` |
| 43 | `FigS_appendicitis_negative_control.R` |
| 44 | `FigS_local_fire_sensitivity.R` |
| 45 | `FigS_malnutrition_outcome.R` |
| 46 | `FigS_migration_border_map.R` |
| 47 | `FigS_migration_sensitivity.R` |
| 48 | `FigS_never_exposed_sensitivity.R` |
| 49 | `FigS_age_distribution_by_biome.R` |
| 50 | `FigS_age_microregion_effect_modification.R` |
| 51-52 | `FigS_hiv_effect_modification.R` |
| 53 | `FigS_sex_stratified_effect_modification.R` |
| 54 | `FigS_biome_specific_contrast.R` |
| 55-59 | `FigS_model_diagnostics.R` |

## 5. Data sources

| Data | Source | Access |
| --- | --- | --- |
| TB notifications | SINAN, Brazilian Ministry of Health, via [DATASUS](https://datasus.saude.gov.br/transferencia-de-arquivos/) | Public (de-identified records), not redistributed |
| Leprosy notifications | SINAN (HANS), DATASUS | Public, not redistributed |
| Appendicitis and malnutrition admissions | SIH-SUS, DATASUS | Public, not redistributed |
| Population | IBGE estimates and census ([SIDRA](https://sidra.ibge.gov.br)) | Public |
| Boundaries, microregions, biomes | IBGE via the `geobr` package | Public |
| Wildfire-related PM2.5 | Hu et al. 2025, [ESSD](https://doi.org/10.5194/essd-17-3741-2025): GFED4.1s ([Zenodo](https://doi.org/10.5281/zenodo.15493914)), QFED2.5 ([Zenodo](https://doi.org/10.5281/zenodo.15496596)) | Public |
| Temperature, relative humidity, NO2, O3 | CAMS EAC4 reanalysis, Copernicus Atmosphere Data Store | Public (registration) |
| Precipitation | ERA5, Copernicus Climate Data Store | Public (registration) |
| Land use | MapBiomas Collection 10 | Public |
| Drought | SPEIbase v2.11 (CSIC) | Public |
| Fire activity | Global Fire Atlas, Andela et al. 2019 ([ESSD](https://doi.org/10.5194/essd-11-529-2019), [Zenodo](https://zenodo.org/records/11400062)) | Public |

No individual health records are included. The committed data are aggregated
(state-month TB counts, population, the biome lookup), and `data/README.md`
says where each input goes.

## 6. Saved model results

`output/models/panel_regression/` has one folder per model run in the paper,
with the run settings and sample size (`README.txt`), the log (`log/`), the
results as CSV (`results/`) and a list of what was exported
(`SUMMARY_CONTENTS.txt`). The main run is
`spline_dlm_threshold_penalized/20261122_210802_GFED_fire_penalized_poisson_exceed25_k8_lag1_24_feSY_SM_phaseFE`.

In `lag_response_*.csv`, `pct_change` and its 95% CI are the percent change in
the TB notification rate per 14 additional high-exposure days. The lag basis
(`*_lag_basis.csv`) and the basis coefficients with their Conley covariance
(`*_coef_vcov.csv`) are enough to recompute the curves and the average monthly
effect. In `paf_*.csv`, `paf_exposed` is the attributable fraction in the
exposed. Model objects and panels are not included, apart from the small
result files used by the demo.

`output/figures/manuscript/` and `output/tables/manuscript/` have the plotted
values of Figures 1-4 and the values of Table 1 and Supplementary Tables 1-2.

## Licence

Released under the GNU General Public License v3.0. See `LICENSE`.
