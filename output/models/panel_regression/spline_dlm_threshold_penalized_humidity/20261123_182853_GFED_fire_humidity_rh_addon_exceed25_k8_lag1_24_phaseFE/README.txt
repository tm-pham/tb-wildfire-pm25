========================================================================
RUN README
========================================================================

Created:       2026-11-23 18:32:10
Script:        run_humidity_sensitivity.R
Run ID:        20261123_182853_GFED_fire_humidity_rh_addon_exceed25_k8_lag1_24_phaseFE

Description:
  Relative-humidity-adjusted penalized threshold DLM: PM2.5 > 25, k=8, lags 1-24, FE=muni+state×year+state×month

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE       = GFED_fire
  THRESHOLD         = 25
  MIN_LAG           = 1
  MAX_LAG           = 24
  LAG_K             = 8
  SCALE_PER         = 14
  SCALE_PER_HUM     = 10
  TEMP_LAG_DF       = 3
  PRECIP_LAG_DF     = 3
  HUM_LAG_DF        = 3
  CONLEY_CUTOFF     = 300
  ADDITIONAL_COVARS = prop_geneXpert, state_pandemic_phase
  FE                = muni+state×year+state×month
  OUTCOME_VAR       = total_cases
  START_DATE        = 2003-01-01
  END_DATE          = 2023-12-01

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  Single fit: PM2.5 exceedance (penalized P-spline over lag)
    + temperature (ns df=3) + precipitation (ns df=3)
    + relative humidity (CAMS monthly mean RH, ns df=3, lags 1-24)   <-- the adjustment
  Fixed effects: muni + state×year + state×month
  Conley spatial-HAC SEs (cutoff = 300 km) on the PM2.5 block
  No baseline refit here -- compare the saved PM2.5 lag-response to the
  existing main-analysis output (Stage B: lag_response_stageB.rds).

========================================================================
End of README — generated 2026-11-23 18:32:10
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1397088
  Municipalities    : 5544

------------------------------------------------------------------------
COLLINEARITY (PEARSON R)
------------------------------------------------------------------------
  lag 1        RH vs temperature      r = -0.301
  lag 1        RH vs precipitation    r = +0.598
  1-24 mo mean RH vs temperature      r = -0.428
  1-24 mo mean RH vs precipitation    r = +0.466

------------------------------------------------------------------------
RELATIVE-HUMIDITY-ADJUSTED PM2.5 EFFECT
------------------------------------------------------------------------
  Analytic sample: 1,263,996 obs, 5544 municipalities, 1,504,346 TB cases
  PM2.5 cumulative (per 14 days >25, Conley 95% CI): +87.172% [+37.147, +155.443]
  PM2.5 avg monthly: +2.646% [+1.325, +3.985]
  
  Compare lag_response_pm25_rh_addon.rds against the main analysis
  lag_response_stageB.rds with FigS_humidity_sensitivity.R.
