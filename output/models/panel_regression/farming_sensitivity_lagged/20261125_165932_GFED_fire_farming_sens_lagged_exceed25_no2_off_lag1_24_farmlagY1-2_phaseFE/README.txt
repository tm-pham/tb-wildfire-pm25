========================================================================
RUN README
========================================================================

Created:       2026-11-25 16:59:32
Script:        run_farming_sensitivity_lagged_penalized.R
Run ID:        20261125_165932_GFED_fire_farming_sens_lagged_exceed25_no2_off_lag1_24_farmlagY1-2_phaseFE

Description:
  Farming Proportion (lagged) Sensitivity: PM2.5 > 25, NO2 excluded, farming year-lags = {1-2}

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE       = GFED_fire
  POLLUTANT_TYPE    = PM2.5
  THRESHOLD         = 25
  INCLUDE_NO2       = FALSE
  NO2_THRESHOLD     = 25
  NO2_LAG_K         = 8
  MIN_LAG           = 1
  MAX_LAG           = 24
  LAG_K             = 8
  SCALE_PER         = 14
  TEMP_LAG_DF       = 3
  PRECIP_LAG_DF     = 3
  TEMP_PENALIZED    = FALSE
  PRECIP_PENALIZED  = FALSE
  TEMP_LAG_K        = 8
  PRECIP_LAG_K      = 8
  CONLEY_CUTOFF     = 300
  USE_POP_WEIGHTS   = FALSE
  CLEAN_MODE        = full
  ADDITIONAL_COVARS = prop_geneXpert, state_pandemic_phase
  FARMING_LAG_YEARS = 1, 2
  OUTCOME_VAR       = total_cases
  START_DATE        = 2003-01-01
  END_DATE          = 2023-12-31

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  Sensitivity: PM2.5 exceedance + climate + NO2 + farming at year-lags {1-2}
  Baseline: Stage C model (PM2.5 + climate + NO2)
  Baseline and sensitivity share the farming-restricted sample.
  Sensitivity adds, for each K in FARMING_LAG_YEARS:
    farming_prop_lagK   = MapBiomas Farming_lag_K
    delta_farming_lagK  = Farming_lag_K - Farming_lag_{K+1}
  Default FARMING_LAG_YEARS = c(1, 2) covers PM2.5 1-24 month window.
  Fitting engine: bam(fREML) with paraPen
  Fixed effects: code_municip, state_year, state_month
  Outcome: total_cases ~ offset(log(population)), Poisson log-link

========================================================================
End of README — generated 2026-11-25 16:59:32
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1397088
  Municipalities    : 5544
