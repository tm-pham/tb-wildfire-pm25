========================================================================
RUN README
========================================================================

Created:       2026-11-30 07:51:00
Script:        run_sex_stratified_penalized.R
Run ID:        20261130_075100_GFED_fire_sex_exceed25_penalized_k8_lag1_36_femaleOnly_phaseFE

Description:
  Sex-stratified spline DLM: PM2.5 > 25 exceedance, penalized_k8, lag months 1-36

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE          = GFED_fire
  POLLUTANT_TYPE       = PM2.5
  THRESHOLD            = 25
  USE_PENALIZED        = TRUE
  MIN_LAG              = 1
  MAX_LAG              = 36
  LAG_K                = 8
  LAG_DF               = 3
  SCALE_PER            = 14
  TEMP_LAG_DF          = 3
  PRECIP_LAG_DF        = 3
  TEMP_PENALIZED       = FALSE
  PRECIP_PENALIZED     = FALSE
  TEMP_LAG_K           = 8
  PRECIP_LAG_K         = 8
  CONLEY_CUTOFF        = 300
  NTHREADS             = 1
  USE_POP_WEIGHTS      = FALSE
  USE_SEX_SPECIFIC_POP = TRUE
  CLEAN_MODE           = full
  STUDY_START          = NULL (config default)
  STUDY_END            = NULL (config default)
  ADDITIONAL_COVARS    = prop_geneXpert, state_pandemic_phase
  SEX_GROUPS           = male, female
  SEX_FIT_ORDER        = female
  OUTCOME_VAR          = total_cases
  START_DATE           = 2003-01-01
  END_DATE             = 2023-12-31

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  Stage B fitted per sex: PM2.5 exceedance + temperature + precipitation
  Fitting engine: bam(fREML) with paraPen (penalized P-spline)
  Fixed effects: code_municip, state_year, state_month
  Outcome: cases_<sex> ~ offset(log(pop_<sex>)), Poisson log-link
  Sex groups: Male (CS_SEXO == 'M'), Female (CS_SEXO == 'F')
  Cases with CS_SEXO == 'I' / NA are excluded from sex-specific counts.

========================================================================
End of README — generated 2026-11-30 07:51:00
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1397088
  Municipalities    : 5544
