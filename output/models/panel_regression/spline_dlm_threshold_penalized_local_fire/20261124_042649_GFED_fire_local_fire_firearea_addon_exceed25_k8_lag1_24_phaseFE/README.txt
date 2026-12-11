========================================================================
RUN README
========================================================================

Created:       2026-11-24 04:29:27
Script:        run_local_fire_sensitivity.R
Run ID:        20261124_042649_GFED_fire_local_fire_firearea_addon_exceed25_k8_lag1_24_phaseFE

Description:
  Local-fire-adjusted (log(1 + % area burned)) penalized threshold DLM: PM2.5 > 25, k=8, lags 1-24, FE=muni+state×year+state×month

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE       = GFED_fire
  THRESHOLD         = 25
  MIN_LAG           = 1
  MAX_LAG           = 24
  LAG_K             = 8
  SCALE_PER         = 14
  SCALE_PER_FIRE    = 1
  FIRE_MEASURE      = area
  FIRE_VAR          = avg_fire
  TEMP_LAG_DF       = 3
  PRECIP_LAG_DF     = 3
  FIRE_LAG_DF       = 3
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
    + local fire activity (Global Fire Atlas, log(1 + % area burned), ns df=3, lags 1-24)   <-- the adjustment
  Fixed effects: muni + state×year + state×month
  Conley spatial-HAC SEs (cutoff = 300 km) on the PM2.5 block
  No baseline refit here -- compare the saved PM2.5 lag-response to the
  existing main-analysis output (Stage B: lag_response_stageB.rds).

------------------------------------------------------------------------
INTERPRETATION
------------------------------------------------------------------------
  Local fire is both a source of local smoke and a proxy for non-smoke fire
  pathways (livelihood, food supply). Conditioning on it leaves PM2.5
  variation mostly from transported smoke; some attenuation is expected even
  under a pure smoke effect, so the adjusted estimate is a conservative bound.

========================================================================
End of README — generated 2026-11-24 04:29:27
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
  lag 1          fire vs PM2.5 exceedance   r = +0.202
  1-24 mo mean   fire vs PM2.5 exceedance   r = +0.195
  lag 1          fire vs precipitation      r = -0.143
  1-24 mo mean   fire vs temperature        r = +0.234

------------------------------------------------------------------------
LOCAL-FIRE-ADJUSTED PM2.5 EFFECT
------------------------------------------------------------------------
  Analytic sample: 1,263,996 obs, 5544 municipalities, 1,504,346 TB cases
  PM2.5 cumulative (per 14 days >25, Conley 95% CI): +96.269% [+44.350, +166.862]
  PM2.5 avg monthly: +2.849% [+1.541, +4.175]
  
  Compare lag_response_pm25_fire_addon.rds against the main analysis
  lag_response_stageB.rds with FigS_local_fire_sensitivity.R.
