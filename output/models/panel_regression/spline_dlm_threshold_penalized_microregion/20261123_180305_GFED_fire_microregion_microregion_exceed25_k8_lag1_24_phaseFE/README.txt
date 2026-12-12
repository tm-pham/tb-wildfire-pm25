========================================================================
RUN README
========================================================================

Created:       2026-11-23 18:03:22
Script:        01_run_spline_threshold_microregion.R
Run ID:        20261123_180305_GFED_fire_microregion_microregion_exceed25_k8_lag1_24_phaseFE

Description:
  MICROREGION FE - Penalized P-spline DLM: PM2.5 > 25 exceedance, k=8, lag months 1-24

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE           = GFED_fire
  SPATIAL_UNIT          = IBGE microregion (~558 units)
  POLLUTANT_TYPE        = PM2.5
  THRESHOLD             = 25
  MIN_LAG               = 1
  MAX_LAG               = 24
  LAG_K                 = 8
  SCALE_PER             = 14
  NO2_THRESHOLD_C       = 25
  NO2_THRESHOLD_D       = 40
  NO2_LAG_K             = 8
  TEMP_LAG_DF           = 3
  PRECIP_LAG_DF         = 3
  TEMP_PENALIZED        = FALSE
  PRECIP_PENALIZED      = FALSE
  TEMP_LAG_K            = 4
  PRECIP_LAG_K          = 4
  CONLEY_CUTOFF         = 300
  NTHREADS              = 1
  CLEAN_MODE            = none
  USE_POP_WEIGHTS       = FALSE
  ADDITIONAL_COVARS     = prop_geneXpert, state_pandemic_phase
  RUN_STAGE_A           = FALSE
  RUN_STAGE_C           = FALSE
  RUN_STAGE_D           = FALSE
  OUTCOME_VAR           = total_cases
  START_DATE            = 2005-01-01
  END_DATE              = 2023-12-01
  CONFIGURED_START_DATE = 2003-01-01
  CONFIGURED_END_DATE   = 2023-12-31
  MICROREGION_PANEL     = brazil_tb_pm25_GFED_fire_collapsed_microregion_analysis_data.rds

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  MICROREGION sensitivity analysis. Spatial unit aggregated from muni->micro
  via population-weighted means (exposure) and sums (cases, population).
  Stage A: PM2.5 exceedance only (optional)
  Stage B: PM2.5 exceedance + temperature + precipitation
  Stage C: Stage B + NO2 exceedance >25
  Stage D: Stage B + NO2 exceedance >40
  Fitting engine: bam(fREML) with paraPen (penalized P-spline)
  Fixed effects: code_micro (mirrored into code_municip), state_year, state_month
  Outcome: total_cases ~ offset(log(population)), Poisson log-link

========================================================================
End of README — generated 2026-11-23 18:03:22
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2005-01-01 to 2023-12-01
  Observations      : 127224
  Municipalities    : 558
