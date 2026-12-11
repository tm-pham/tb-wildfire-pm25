========================================================================
RUN README
========================================================================

Created:       2026-11-23 23:33:08
Script:        run_deseasonalized_exposure.R
Run ID:        20261123_232850_GFED_fire_deseasonalized_deseas_exceed25_k8_lag1_24_phaseFE

Description:
  De-seasonalised-exposure penalized threshold DLM: PM2.5 > 25 anomaly, k=8, lags 1-24, FE=muni+state×year+state×month

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE       = GFED_fire
  THRESHOLD         = 25
  MIN_LAG           = 1
  MAX_LAG           = 24
  LAG_K             = 8
  SCALE_PER         = 14
  EXPOSURE          = seasonal anomaly of days > threshold
  TEMP_LAG_DF       = 3
  PRECIP_LAG_DF     = 3
  CONLEY_CUTOFF     = 300
  ADDITIONAL_COVARS = prop_geneXpert, state_pandemic_phase
  FE                = muni+state×year+state×month
  OUTCOME_VAR       = total_cases
  START_DATE        = 2003-01-01
  END_DATE          = 2023-12-01

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  Single fit: PM2.5 exceedance ANOMALY (penalized P-spline over lag)
    exposure = days > threshold minus the municipality's mean for that calendar month
    + temperature (ns df=3) + precipitation (ns df=3)
  Fixed effects: muni + state×year + state×month
  Conley spatial-HAC SEs (cutoff = 300 km) on the PM2.5 block
  Compare with the headline run of the same k (Stage B: lag_response_stageB.rds).

========================================================================
End of README — generated 2026-11-23 23:33:08
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1397088
  Municipalities    : 5544

------------------------------------------------------------------------
DE-SEASONALISED PM2.5 EXPOSURE EFFECT
------------------------------------------------------------------------
  Analytic sample: 1,263,996 obs, 5544 municipalities, 1,504,346 TB cases
  PM2.5 cumulative (per 14 days >25, Conley 95% CI): +91.199% [+39.884, +161.339]
  PM2.5 avg monthly: +2.737% [+1.408, +4.084]
  
  Compare lag_response_pm25_deseasonalized.rds with the headline run of the
  same k (lag_response_stageB.rds).
