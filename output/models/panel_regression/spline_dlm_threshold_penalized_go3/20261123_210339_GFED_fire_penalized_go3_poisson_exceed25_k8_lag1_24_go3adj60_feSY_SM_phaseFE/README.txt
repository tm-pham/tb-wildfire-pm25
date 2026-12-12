========================================================================
RUN README
========================================================================

Created:       2026-11-23 21:04:28
Script:        run_spline_threshold_penalized_go3.R
Run ID:        20261123_210339_GFED_fire_penalized_go3_poisson_exceed25_k8_lag1_24_go3adj60_feSY_SM_phaseFE

Description:
  O3 co-pollutant sensitivity — Penalized P-spline DLM (poisson): PM2.5 > 25 exceedance + climate + O3 > 60, k=8, lag months 1-24, FE=muni+state×year+state×month

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE           = GFED_fire
  MODEL_FAMILY          = poisson
  POLLUTANT_TYPE        = PM2.5
  THRESHOLD             = 25
  MIN_LAG               = 1
  MAX_LAG               = 24
  LAG_K                 = 8
  SCALE_PER             = 14
  GO3_THRESHOLD_C       = 60
  GO3_THRESHOLD_D       = 80
  GO3_LAG_K             = 8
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
  TIME_FE               = additive
  ADDITIONAL_COVARS     = prop_geneXpert, state_pandemic_phase
  RUN_STAGE_A           = FALSE
  RUN_STAGE_C           = TRUE
  RUN_STAGE_D           = FALSE
  OUTCOME_VAR           = total_cases
  N_TB_CASES            = 1,670,743
  START_DATE            = 2003-01-01
  END_DATE              = 2023-12-01
  CONFIGURED_START_DATE = 2003-01-01
  CONFIGURED_END_DATE   = 2023-12-31

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  Stage A: PM2.5 exceedance only (optional)
  Stage B: PM2.5 exceedance + temperature + precipitation
  Stage C: Stage B + O3 exceedance >60
  Stage D: Stage B + O3 exceedance >80
  Fitting engine: bam(fREML) with paraPen (penalized P-spline)
  Fixed effects: muni+state×year+state×month
  Outcome: total_cases ~ offset(log(population)), poisson log-link

========================================================================
End of README — generated 2026-11-23 21:04:28
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1397088
  Municipalities    : 5544
