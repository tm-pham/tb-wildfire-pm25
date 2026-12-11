========================================================================
RUN README
========================================================================

Created:       2026-11-23 23:35:39
Script:        run_malnutrition_outcome.R
Run ID:        20261123_233310_GFED_fire_malnutrition_malnut_principal_exceed25_k8_lag1_24_phaseFE

Description:
  Malnutrition-outcome (malnutrition_cases) penalized threshold DLM: PM2.5 > 25, k=8, lags 1-24, FE=muni+state×year+state×month

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE       = GFED_fire
  THRESHOLD         = 25
  MIN_LAG           = 1
  MAX_LAG           = 24
  LAG_K             = 8
  SCALE_PER         = 14
  MALNUT_OUTCOME    = principal
  TEMP_LAG_DF       = 3
  PRECIP_LAG_DF     = 3
  CONLEY_CUTOFF     = 300
  ADDITIONAL_COVARS = prop_geneXpert, state_pandemic_phase
  FE                = muni+state×year+state×month
  OUTCOME_VAR       = malnutrition_cases
  START_DATE        = 2003-01-01
  END_DATE          = 2023-12-01

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  Outcome: malnutrition_cases (SIH-RD admissions, ICD-10 E40-E46)
  Single fit: PM2.5 exceedance (penalized P-spline over lag)
    + temperature (ns df=3) + precipitation (ns df=3)
  Sample: TB analytic sample (clean_panel_data on total_cases, headline settings)
  Fixed effects: muni + state×year + state×month
  Conley spatial-HAC SEs (cutoff = 300 km) on the PM2.5 block
  Compare the saved PM2.5 lag-response with the TB main-analysis output
  (Stage B: lag_response_stageB.rds).

========================================================================
End of README — generated 2026-11-23 23:35:39
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1397088
  Municipalities    : 5544

------------------------------------------------------------------------
PM2.5 EFFECT ON MALNUTRITION ADMISSIONS
------------------------------------------------------------------------
  Analytic sample: 1,263,996 obs, 5544 municipalities, 801,541 malnutrition admissions
  PM2.5 cumulative (per 14 days >25, Conley 95% CI): -20.800% [-59.833, +56.165]
  PM2.5 avg monthly: -0.967% [-3.729, +1.875]
  
  Compare lag_response_pm25_malnutrition.rds with the TB main analysis
  lag_response_stageB.rds.
