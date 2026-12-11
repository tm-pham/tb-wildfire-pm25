========================================================================
RUN README
========================================================================

Created:       2026-10-30 12:49:06
Script:        run_penalized_DLNM_pm25.R
Run ID:        20261030_124906_GFED_fire_penalized_dlnm_pm25_q90_varps_K8_lagns_df4_no_no2_lag1_24_phaseFE

Description:
  DLNM: PM2.5 monthly 90th percentile (q90_pm25, argvar ps_K8, arglag ns_df4, cbPen), no NO2, lag months 1-24

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE        = GFED_fire
  PM25_METRIC        = q90_pm25
  PM25_METRIC_LABEL  = monthly 90th percentile
  MIN_LAG            = 1
  MAX_LAG            = 24
  PM25_VAR_PENALIZED = TRUE
  PM25_LAG_PENALIZED = FALSE
  PM25_VAR_DF        = 8
  PM25_LAG_DF        = 4
  SCALE_PER_PM25     = 10
  INCLUDE_NO2        = FALSE
  NO2_LAG_MAXDF      = 6
  SCALE_PER_NO2      = 6
  PM25_PRED_MAX      = 50
  TEMP_LAG_DF        = 3
  PRECIP_LAG_DF      = 3
  CONLEY_CUTOFF      = 300
  NTHREADS           = 1
  USE_GAM            = FALSE
  CLEAN_MODE         = full
  ADDITIONAL_COVARS  = prop_geneXpert, state_pandemic_phase
  OUTCOME_VAR        = total_cases
  START_DATE         = 2003-01-01
  END_DATE           = 2023-12-31

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  Stage A: PM2.5 DLNM (penalized/fixed crossbasis) + climate
  NO2 disabled (INCLUDE_NO2 = FALSE) - Stage A is the primary model
  PM2.5 argvar: ps_K8
  PM2.5 arglag: ns_df4
  Fitting engine: bam(fREML)
  Fixed effects: code_municip, state_year, state_month
  Outcome: total_cases ~ offset(log(population)), Poisson log-link

========================================================================
End of README — generated 2026-10-30 12:49:06
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1397088
  Municipalities    : 5544
