========================================================================
RUN README
========================================================================

Created:       2026-11-23 19:10:07
Script:        run_spline_threshold_penalized_lag36.R
Run ID:        20261123_190929_GFED_fire_penalized_poisson_exceed25_k8_lag1_36_feSY_SM_phaseFE

Description:
  SENSITIVITY (36-month lag): Penalized P-spline DLM (poisson): PM2.5 > 25 exceedance, k=8, lag months 1-36, FE=muni+state×year+state×month

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE           = GFED_fire
  MODEL_FAMILY          = poisson
  POLLUTANT_TYPE        = PM2.5
  THRESHOLD             = 25
  MIN_LAG               = 1
  MAX_LAG               = 36
  LAG_K                 = 8
  SCALE_PER             = 14
  TEMP_LAG_DF           = 3
  PRECIP_LAG_DF         = 3
  CONLEY_CUTOFF         = 300
  NTHREADS              = 1
  CLEAN_MODE            = full
  USE_POP_WEIGHTS       = FALSE
  TIME_FE               = additive
  ADDITIONAL_COVARS     = prop_geneXpert, state_pandemic_phase
  INPUT_PANEL           = brazil_tb_pm25_GFED_fire_lag36_minimal_analysis_data.rds
  OUTCOME_VAR           = total_cases
  N_TB_CASES            = 1,670,743
  START_DATE            = 2003-01-01
  END_DATE              = 2023-12-01
  CONFIGURED_START_DATE = 2003-01-01
  CONFIGURED_END_DATE   = 2023-12-31

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  SENSITIVITY: distributed lag window extended to 1-36 months
  Stage A: PM2.5 exceedance only (optional)
  Stage B: PM2.5 exceedance + temperature + precipitation (primary)
  Fitting engine: bam(fREML) with paraPen (penalized P-spline)
  Fixed effects: muni+state×year+state×month
  Outcome: total_cases ~ offset(log(population)), poisson log-link

========================================================================
End of README — generated 2026-11-23 19:10:07
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1397088
  Municipalities    : 5544
