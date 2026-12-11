========================================================================
RUN README
========================================================================

Created:       2026-11-23 18:50:55
Script:        run_bac_confirmed_penalized.R
Run ID:        20261123_184829_GFED_fire_penalized_bac_confirmed_smear_inclusive_exceed25_penalized_k8_lag1_24_phaseFE

Description:
  Bac-confirmed sensitivity, spline DLM: PM2.5 > 25 exceedance, penalized_k8, lag months 1-24

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE           = GFED_fire
  POLLUTANT_TYPE        = PM2.5
  THRESHOLD             = 25
  USE_PENALIZED         = TRUE
  MIN_LAG               = 1
  MAX_LAG               = 24
  LAG_K                 = 8
  LAG_DF                = 3
  SCALE_PER             = 14
  TEMP_LAG_DF           = 3
  PRECIP_LAG_DF         = 3
  TEMP_PENALIZED        = FALSE
  PRECIP_PENALIZED      = FALSE
  TEMP_LAG_K            = 8
  PRECIP_LAG_K          = 8
  CONLEY_CUTOFF         = 300
  NTHREADS              = 1
  USE_POP_WEIGHTS       = FALSE
  CLEAN_MODE            = full
  STUDY_START           = NULL (config default)
  STUDY_END             = NULL (config default)
  ADDITIONAL_COVARS     = prop_geneXpert, state_pandemic_phase
  OUTCOME_VAR           = cases_bac_confirmed
  OUTCOME_LABEL         = bacteriologically confirmed TB
  BAC_RULE_FIELDS       = BACILOSC_E, BACILOSC_O, CULTURA_ES, CULTURA_OU, TEST_MOLEC
  START_DATE            = 2003-01-01
  END_DATE              = 2023-12-01
  CONFIGURED_START_DATE = 2003-01-01
  CONFIGURED_END_DATE   = 2023-12-31

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  Stage B: PM2.5 exceedance + temperature + precipitation
  Fitting engine: bam(fREML) with paraPen (penalized P-spline)
  Fixed effects: code_municip, state_year, state_month
  Outcome: cases_bac_confirmed ~ offset(log(population)), Poisson log-link
  Sensitivity analysis: restricts cases to bacteriologically confirmed only
  Confirmation rule: a case is bac-confirmed if positive on ANY of: BACILOSC_E, BACILOSC_O, CULTURA_ES, CULTURA_OU, TEST_MOLEC

========================================================================
End of README — generated 2026-11-23 18:50:55
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1397088
  Municipalities    : 5544
