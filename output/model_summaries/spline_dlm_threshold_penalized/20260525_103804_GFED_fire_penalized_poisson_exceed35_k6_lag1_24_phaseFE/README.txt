========================================================================
RUN README
========================================================================

Created:       2026-05-25 10:38:46
Script:        run_spline_threshold_penalized.R
Run ID:        20260525_103804_GFED_fire_penalized_poisson_exceed35_k6_lag1_24_phaseFE

Description:
  Penalized P-spline DLM (poisson): PM2.5 > 35 exceedance, k=6, lag months 1-24

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE           = GFED_fire
  MODEL_FAMILY          = poisson
  POLLUTANT_TYPE        = PM2.5
  THRESHOLD             = 35
  MIN_LAG               = 1
  MAX_LAG               = 24
  LAG_K                 = 6
  SCALE_PER             = 14
  NO2_THRESHOLD_C       = 25
  NO2_THRESHOLD_D       = 40
  NO2_LAG_K             = 8
  TEMP_LAG_DF           = 3
  PRECIP_LAG_DF         = 3
  TEMP_PENALIZED        = FALSE
  PRECIP_PENALIZED      = FALSE
  TEMP_LAG_K            = 8
  PRECIP_LAG_K          = 8
  CONLEY_CUTOFF         = 300
  NTHREADS              = 1
  CLEAN_MODE            = full
  USE_POP_WEIGHTS       = FALSE
  ADDITIONAL_COVARS     = prop_geneXpert, state_pandemic_phase
  RUN_STAGE_A           = FALSE
  RUN_STAGE_C           = FALSE
  RUN_STAGE_D           = FALSE
  OUTCOME_VAR           = total_cases
  START_DATE            = 2003-01-01
  END_DATE              = 2023-12-01
  CONFIGURED_START_DATE = 2003-01-01
  CONFIGURED_END_DATE   = 2023-12-31

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  Stage A: PM2.5 exceedance only (optional)
  Stage B: PM2.5 exceedance + temperature + precipitation
  Stage C: Stage B + NO2 exceedance >25
  Stage D: Stage B + NO2 exceedance >40
  Fitting engine: bam(fREML) with paraPen (penalized P-spline)
  Fixed effects: code_municip, state_year, state_month
  Outcome: total_cases ~ offset(log(population)), poisson log-link

========================================================================
End of README — generated 2026-05-25 10:38:46
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1396836
  Municipalities    : 5543
