========================================================================
RUN README
========================================================================

Created:       2026-11-24 03:58:46
Script:        run_migration_sensitivity.R
Run ID:        20261124_035606_GFED_fire_migration_no_roraima_exceed25_k8_lag1_24_phaseFE

Description:
  Migration sensitivity (Roraima municipalities excluded), penalized threshold DLM: PM2.5 > 25, k=8, lags 1-24, FE=muni+state×year+state×month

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
  MIGRATION_SPEC    = no_roraima
  OUTCOME_VAR       = total_cases
  START_DATE        = 2003-01-01
  END_DATE          = 2023-12-01

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  Single fit: PM2.5 exceedance (penalized P-spline over lag)
    + temperature (ns df=3) + precipitation (ns df=3)
  Fixed effects: muni + state×year + state×month
  Conley spatial-HAC SEs (cutoff = 300 km) on the PM2.5 block
  Migration spec: Roraima municipalities excluded
  No baseline refit here -- compare the saved PM2.5 lag-response to the
  existing main-analysis output (Stage B: lag_response_stageB.rds).

------------------------------------------------------------------------
SAMPLE CHANGE VS HEADLINE
------------------------------------------------------------------------
  Dropped 15 of 5544 municipalities, 3,780 of 1,397,088 rows, 4,334 of 1,670,743 TB cases (0.26%)

========================================================================
End of README — generated 2026-11-24 03:58:46
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1393308
  Municipalities    : 5529

------------------------------------------------------------------------
MIGRATION SENSITIVITY PM2.5 EFFECT
------------------------------------------------------------------------
  Analytic sample: 1,260,576 obs, 5529 municipalities, 1,500,379 TB cases
  PM2.5 avg monthly (per 14 days >25, Conley 95% CI): +2.741% [+1.423, +4.075]
  Peak lag (point estimate): 11 months
  PM2.5 cumulative: +91.345% [+40.378, +160.817]
  
  Compare lag_response_pm25_no_roraima.rds against the main analysis
  lag_response_stageB.rds.
