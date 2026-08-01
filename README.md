# Wildfire-Related PM2.5 and Tuberculosis Notifications in Brazil

This repository contains the code accompanying the manuscript:

**Impact of wildfire-related fine particulate matter on tuberculosis notifications in Brazil: a nationwide panel study, Jan 1, 2003 – Dec 1, 2023**

Thi Mui Pham, PhD; Thiago Mendonça, MSc; Yue Zhang, PhD; Derek Mallia, PhD; Julio Croda, MD, PhD; Ted Cohen, PhD; Jason Andrews, MD; Weeberb J. Réquia\*, PhD; Katharine S. Walter\*, PhD

\* These authors contributed equally to this work and are senior co-authors.

The preprint can be found [here](https://doi.org/10.64898/2026.07.01.26356762). 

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
  functions/              DLM fitting, Conley SEs, attributable fractions,
                          lag construction, diagnostics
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

## 1. System requirements

### Software dependencies

R (>= 4.2). The analysis was developed and run on R 4.5.2 (2025-10-31) with the
package versions below. Sourcing `code/config/init.R` checks for each package
and names any that are missing. Later versions are expected to work.

| Package | Version | Package | Version |
| --- | --- | --- | --- |
| arrow | 22.0.0 | mgcv | 1.9.4 |
| colorspace | 2.1.2 | patchwork | 1.3.2 |
| cowplot | 1.2.0 | purrr | 1.1.0 |
| curl | 7.1.0 | scales | 1.4.0 |
| data.table | 1.18.4 | sf | 1.1.1 |
| dplyr | 1.2.1 | tibble | 3.3.1 |
| fixest | 0.13.2 | tidyr | 1.3.1 |
| geobr | 1.9.1 | MASS | 7.3.65 |
| ggplot2 | 4.0.0 | matrixStats | 1.5.0 |
| ggthemes | 5.1.0 | stringr | 1.5.2 |
| here | 1.0.2 | | |
| lubridate | 1.9.5 | | |

Optional, needed only outside the main figures: Rcpp 1.1.1 (C++ rolling-quantile
helper), spdep 1.4.2 (Moran's I by distance band), terra
1.9.11 and exactextractr 0.10.1 (area-weighted zonal extraction of the PM2.5
grids). The last two need system GDAL/PROJ and are not required to redraw the
figures.

### Operating systems tested on

macOS 26.5.2 (Darwin 25.5.0) on Apple silicon (arm64) with 48 GB RAM. No platform-specific code is used. 

### Network

The first run downloads spatial layers with `geobr` (~16 MB) and caches them
under `data/processed/georeference/geobr_cache/`, so it needs a network
connection. Later runs work offline.

## 2. Installation guide

There is no build or compilation step. Clone the repository and install the R
packages:

```r
install.packages(c(
    "arrow", "colorspace", "cowplot", "curl", "data.table", "dplyr",
    "fixest", "geobr", "ggplot2", "ggthemes", "here", "lubridate",
    "mgcv", "patchwork", "purrr", "scales", "sf", "tibble", "tidyr",
    "MASS", "matrixStats", "stringr"
))
```

These 22 packages pull in a dependency closure of 85 CRAN packages, about 0.5 GB
of pre-built binaries on macOS and Windows. Typical install time on a normal
desktop computer is 5-10 minutes on a broadband connection, almost all of it
download time, dominated by `arrow`, `sf` and `duckdb`. 

Cloning the repository takes well under a minute (~25 MB).

## 3. Demo

The repository works with the small derived inputs and the saved model results
that Figures 1, 3 and 4 are drawn from, so the demo runs from a clean clone with
no further downloads. Run from the repository root, so that `here::here()`
resolves correctly:

```r
source("code/scripts/main/00_render_main_assets.R")
```

### Expected output

Written to `output/figures/manuscript/`, each figure alongside the CSV of its
plotted values and a caption text file:

| File | Content |
| --- | --- |
| `Figure1/Fig1_Brazil_TB_incidence_state_map_timeseries_2003_2023.png` | TB notification rates across Brazil |
| `Figure3/Fig3_threshold_biome_composite_GFED_fire_stageB.{png,pdf}` | Threshold and biome-specific lag-response estimates |
| `Figure3/Fig3_panel{A,B,C,D}_*.csv` | Plotted values for each Figure 3 panel |
| `Figure4/Fig4_AFE_microregion_year_biome.png` | Attributable fraction in the exposed and attributable cases |
| `Figure4/Fig4_panel{A,B,C,D}_*.csv`, `Fig4_biome_interaction_test.csv` | Plotted values and the biome interaction test |

Figure 2 and Table 1 report that they were skipped, because they need the large
exposure, land-use and panel files described in `data/README.md`. Given those
files they are written to `output/figures/manuscript/Figure2/` and
`output/tables/manuscript/`.

### Expected run time

Under 30 seconds on a normal desktop computer once the `geobr` cache exists:
5.5 s, 4.1 s and 7.5 s for Figures 1, 3 and 4 respectively on the machine
described above. The first run adds a minute or two while `geobr` downloads and
caches the spatial layers.

## 4. Instructions for use

Individual assets can be rendered on their own:

```r
source("code/scripts/main/Figure3_threshold_biome_lag_response.R")
```

To run the analysis on your own data, rebuild the municipality-month panel with
the scripts in `code/scripts/data_prep/`, then refit with
`code/scripts/analysis/`; both are described under "Reproduction instructions"
below. `PM25_SOURCE` in `code/config/config.R` selects which exposure panel is
read, and the analysis constants used throughout (exceedance threshold, maximum
lag, Conley cutoff, spline dimension, analysis window) are set in the same file.

## Reproduction instructions

The two sections below reproduce every quantitative result in the manuscript
from the raw sources, rather than from the saved results the figure scripts
read by default.

### Building the analysis panel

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

The exposure columns are `pm25_exceed{15,25,35}_dist_lag{1..24}mo`, the
individual lag-*k* exceedance-day counts that the penalized spline DLM projects
onto its lag basis. The climate columns `avg_temp_mean_lag{k}mo` and
`avg_precip_mean_lag{k}mo` are rolling means over lags 1 to *k*.

Raw inputs are not redistributed here. SINAN notifications, the GFED4.1s grids,
ERA5-Land, CAMS EAC4, MapBiomas and the IBGE population workbook must be
obtained from the sources listed below and placed under `data/raw/` as
described in `data/README.md`. Step 4 in particular is slow: area-weighted
extraction over 5,570 polygons for every day from 2000 to 2023.

### Fitting the models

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

The quantity reported in Figure 4 is the **attributable fraction in the exposed
(AFE)**: the denominator is observed cases in municipality-months whose
preceding 24-month window contained at least one exceedance day. A population
attributable fraction, over all observed cases, is computed alongside it.

In the code and in the exported Figure 4 CSVs both carry a historical `paf_`
prefix: `paf_exposed*` is the AFE, `paf*` is the population attributable
fraction, and `paf_exposed_muni_ever*` is the AFE under a broader
ever-exposed-municipality denominator. The terminology note at the top of
`code/functions/attributable_paf_bam.R` gives the full mapping.

Refitting needs the municipality-month panel built by
`code/scripts/data_prep/`, and the attributable-fraction scripts additionally
load the fitted model object that the corresponding fit script in `analysis/`
writes.

## Data sources

TB notifications come from SINAN, population denominators from IBGE, and
fire-sourced PM2.5 from the GFED4.1s and QFED2.5 products of Hu et al.
Covariates come from ERA5-Land (temperature, precipitation), CAMS EAC4 (NO2),
MapBiomas Collection 10 (land use), and SPEIbase (drought).

## Licence

Released under the GNU General Public License v3.0. See `LICENSE`.
