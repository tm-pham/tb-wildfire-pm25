# Wildfire-Related PM2.5 and Tuberculosis Notifications in Brazil

This repository contains the code accompanying the manuscript:

**Impact of wildfire-related fine particulate matter on tuberculosis notifications in Brazil: a nationwide panel study, Jan 1, 2003 – Dec 1, 2023**

Thi Mui Pham, PhD; Thiago Mendonça, MSc; Yue Zhang, PhD; Derek Mallia, PhD; Julio Croda, MD, PhD; Ted Cohen, PhD; Jason Andrews, MD; Weeberb J. Réquia\*, PhD; Katharine S. Walter\*, PhD

\* These authors contributed equally to this work and are senior co-authors.

## Scope

The scripts here reproduce the main-text figures and table:

- Figure 1: TB notification rates across Brazil
- Figure 2: wildfire-related PM2.5 exceedance patterns by municipality and biome
- Figure 3: threshold and biome-specific lag-response estimates
- Figure 4: attributable fraction in the exposed and attributable cases
- Table 1: descriptive statistics by biome

## Repository layout

```text
code/
  config/                 Paths, packages, georeference and plotting constants
  functions/              DLM fitting, Conley SEs, PAF, lag construction,
                          diagnostics
  scripts/data_prep/      Raw sources to the municipality-month panel
  scripts/analysis/       Model fitting and attributable-fraction scripts
  scripts/main/           Figure 1-4 and Table 1 entry scripts

data/
  raw/                    Raw inputs, not committed
  processed/              Derived inputs; the small ones are committed

output/
  figures/                Rendered figures, not committed
  tables/                 Rendered tables, not committed
  model_summaries/        Saved model results read by the figure scripts
```

`code/functions/` contains only code reachable from these scripts. Earlier
modelling tracks that did not produce the reported results are not included.

## Requirements

R (>= 4.2) with the packages listed in `code/config/packages.R`. Sourcing
`code/config/init.R` checks for them and names any that are missing. Spatial
layers are pulled with `geobr` on first use and cached under
`data/processed/georeference/geobr_cache/`, so the first run needs a network
connection.

## Running the scripts

Run from the repository root, so that `here::here()` resolves correctly:

```r
source("code/scripts/main/00_render_main_assets.R")
```

Individual assets can also be rendered on their own:

```r
source("code/scripts/main/Figure3_threshold_biome_lag_response.R")
```

Figures 1, 3 and 4 run against the inputs committed here. Figure 2 and Table 1
additionally need the large exposure, land-use and panel files described in
`data/README.md`.

Figures and tables are written to `output/figures/manuscript/` and
`output/tables/manuscript/`, each alongside the CSV of the plotted values and a
caption text file.

## Building the analysis panel

`code/scripts/data_prep/` takes the raw sources to the municipality-month panel
the models are fitted on. Run in order:

| Script | Produces |
| --- | --- |
| `01_prepare_tb_counts.R` | Municipality-month and state-month TB counts from SINAN |
| `02_prepare_genexpert_coverage.R` | Rapid molecular test coverage per municipality-year |
| `03_prepare_population.R` | IBGE population denominators, interpolated |
| `04_extract_gfed_pm25.R` | Area-weighted GFED4.1s PM2.5 and exceedance days per municipality |
| `05_prepare_climate.R` | Monthly temperature, precipitation and NO2 |
| `06_prepare_land_use.R` | Urban land share from MapBiomas |
| `07_assign_municipality_biomes.R` | Majority-overlap biome per municipality |
| `08_build_analysis_panel.R` | Joins the above and builds the distributed lags |

This is a lean build: the panel carries only the ~165 columns the manuscript
analyses read. The co-pollutant (CO, O3), humidity, AIDS-rate, exposure-lead,
dose-metric and collapsed-lag families that the wider project panel also holds
are omitted, as are the age-, sex- and HIV-stratified variants.

The exposure columns are `pm25_exceed{15,25,35}_dist_lag{1..24}mo`, the
individual lag-*k* exceedance-day counts that the penalized spline DLM projects
onto its lag basis. The climate columns `avg_temp_mean_lag{k}mo` and
`avg_precip_mean_lag{k}mo` are rolling means over lags 1 to *k*.

Raw inputs are not redistributed here. SINAN notifications, the GFED4.1s grids,
ERA5-Land, CAMS EAC4, MapBiomas and the IBGE population workbook must be
obtained from the sources listed below and placed under `data/raw/` as
described in `data/README.md`. Step 4 in particular is slow: area-weighted
extraction over 5,570 polygons for every day from 2000 to 2023.

## Fitting the models

The figure scripts read saved results rather than refitting. The scripts that
produced those results are in `code/scripts/analysis/`:

| Script | Produces |
| --- | --- |
| `01_fit_threshold_dlm.R` | Penalized P-spline DLM at one exceedance threshold (Figure 3A/3B) |
| `02_compute_paf_threshold.R` | Attributable fraction by year and microregion (Figure 4A/4B) |
| `03_fit_biome_stratified.R` | Biome interaction model (Figure 3C/3D) |
| `04_compute_paf_biome.R` | Attributable fraction by biome (Figure 4C/4D) |

The four run folders under `output/model_summaries/` came from these scripts;
each folder's `README.txt` records the exact parameters used.

Refitting is not possible from a clone alone: it needs the municipality-month
panel built by `code/scripts/data_prep/`, and the PAF scripts additionally load
the fitted model object (3-7 GB) that the corresponding fit script writes. The
fits are `mgcv::bam(fREML)` over roughly 1.37 million municipality-months and
are memory-hungry. With raw-data access the chain is complete end to end:
`data_prep/` builds the panel, `analysis/` fits the models and computes the
attributable fractions, and `main/` draws the figures.

## Data sources

TB notifications come from SINAN, population denominators from IBGE, and
fire-sourced PM2.5 from the GFED4.1s and QFED2.5 products of Hu et al.
Covariates come from ERA5-Land (temperature, precipitation), CAMS EAC4 (NO2),
MapBiomas Collection 10 (land use), and SPEIbase (drought).

## Licence

Released under the GNU General Public License v3.0. See `LICENSE`.
