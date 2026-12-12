========================================================================
RUN README
========================================================================

Created:       2026-11-23 19:30:25
Script:        run_spline_threshold_penalized.R
Run ID:        20261123_192750_GFED_fire_penalized_poisson_exceed25_k8_lag1_24_feSY_SM_everExposed_phaseFE

Description:
  Penalized P-spline DLM (poisson): PM2.5 > 25 exceedance, k=8, lag months 1-24, FE=muni+state×year+state×month; Conley scores with FE/covariates partialled out; climate ns lag bases with intercept | SENSITIVITY: never-exposed municipalities excluded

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
  TIME_FE               = additive
  ADDITIONAL_COVARS     = prop_geneXpert, state_pandemic_phase
  RUN_STAGE_A           = FALSE
  RUN_STAGE_C           = FALSE
  RUN_STAGE_D           = FALSE
  OUTCOME_VAR           = total_cases
  N_TB_CASES            = 1,043,303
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
  Fixed effects: muni+state×year+state×month
  Outcome: total_cases ~ offset(log(population)), poisson log-link

========================================================================
End of README — generated 2026-11-23 19:30:25
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 909720
  Municipalities    : 3610
