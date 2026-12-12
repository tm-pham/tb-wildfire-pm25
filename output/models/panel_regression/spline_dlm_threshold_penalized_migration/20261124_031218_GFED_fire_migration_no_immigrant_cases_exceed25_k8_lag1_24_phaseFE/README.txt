========================================================================
RUN README
========================================================================

Created:       2026-11-24 03:14:41
Script:        run_migration_sensitivity.R
Run ID:        20261124_031218_GFED_fire_migration_no_immigrant_cases_exceed25_k8_lag1_24_phaseFE

Description:
  Migration sensitivity (immigrant cases (SINAN POP_IMIG) excluded from the outcome), penalized threshold DLM: PM2.5 > 25, k=8, lags 1-24, FE=muni+state×year+state×month

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE       = GFED_fire
  THRESHOLD         = 25
  MIN_LAG           = 1
  MAX_LAG           = 24
  LAG_K             = 8
  SCALE_PER         = 14
  TEMP_LAG_DF       = 3
  PRECIP_LAG_DF     = 3
  CONLEY_CUTOFF     = 300
  ADDITIONAL_COVARS = prop_geneXpert, state_pandemic_phase
  FE                = muni+state×year+state×month
  MIGRATION_SPEC    = no_immigrant_cases
  OUTCOME_VAR       = cases_non_immigrant
  START_DATE        = 2003-01-01
  END_DATE          = 2023-12-01

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  Single fit: PM2.5 exceedance (penalized P-spline over lag)
    + temperature (ns df=3) + precipitation (ns df=3)
  Fixed effects: muni + state×year + state×month
  Conley spatial-HAC SEs (cutoff = 300 km) on the PM2.5 block
  Migration spec: immigrant cases (SINAN POP_IMIG) excluded from the outcome
  No baseline refit here -- compare the saved PM2.5 lag-response to the
  existing main-analysis output (Stage B: lag_response_stageB.rds).

------------------------------------------------------------------------
SAMPLE CHANGE VS HEADLINE
------------------------------------------------------------------------
  Immigrant cases removed from the outcome: 4,879 of 1,670,743 (0.29%); sample unchanged

========================================================================
End of README — generated 2026-11-24 03:14:41
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1397088
  Municipalities    : 5544

------------------------------------------------------------------------
MIGRATION SENSITIVITY PM2.5 EFFECT
------------------------------------------------------------------------
  Analytic sample: 1,263,996 obs, 5544 municipalities, 1,499,467 TB cases
  PM2.5 avg monthly (per 14 days >25, Conley 95% CI): +2.762% [+1.475, +4.065]
  Peak lag (point estimate): 11 months
  PM2.5 cumulative: +92.292% [+42.096, +160.219]
  
  Compare lag_response_pm25_no_immigrant_cases.rds against the main analysis
  lag_response_stageB.rds.
