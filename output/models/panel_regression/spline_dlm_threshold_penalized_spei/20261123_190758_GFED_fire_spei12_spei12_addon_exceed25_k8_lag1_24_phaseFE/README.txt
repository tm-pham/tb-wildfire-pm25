========================================================================
RUN README
========================================================================

Created:       2026-11-23 19:10:41
Script:        run_spei_sensitivity.R
Run ID:        20261123_190758_GFED_fire_spei12_spei12_addon_exceed25_k8_lag1_24_phaseFE

Description:
  SPEI-12 drought-adjusted penalized threshold DLM: PM2.5 > 25, k=8, lags 1-24, FE=muni+state×year+state×month

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE       = GFED_fire
  THRESHOLD         = 25
  MIN_LAG           = 1
  MAX_LAG           = 24
  LAG_K             = 8
  SCALE_PER         = 14
  SCALE_PER_SPEI    = 1
  TEMP_LAG_DF       = 3
  PRECIP_LAG_DF     = 3
  SPEI_LAG_DF       = 3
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
    + SPEI-12 drought index (ns df=3, lags 1-24)   <-- the adjustment
  Fixed effects: muni + state×year + state×month
  Conley spatial-HAC SEs (cutoff = 300 km) on the PM2.5 block
  No baseline refit here -- compare the saved PM2.5 lag-response to the
  existing main-analysis output (Stage B: lag_response_stageB.rds).

------------------------------------------------------------------------
INTERPRETATION CAVEAT
------------------------------------------------------------------------
  Drought is partly UPSTREAM of the exposure (drought -> fire -> PM2.5 -> TB).
  Adjusting for SPEI partly blocks the causal channel, so the SPEI-adjusted
  PM2.5 effect is a CONSERVATIVE LOWER BOUND, not the preferred estimate
  (same logic as the LULC/farming spec). Reported as a confounding probe.

========================================================================
End of README — generated 2026-11-23 19:10:41
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1397088
  Municipalities    : 5544

------------------------------------------------------------------------
SPEI-12 DROUGHT-ADJUSTED PM2.5 EFFECT
------------------------------------------------------------------------
  Analytic sample: 1,263,768 obs, 5543 municipalities
  PM2.5 cumulative (per 14 days >25, Conley 95% CI): +84.065% [+37.437, +146.512]
  PM2.5 avg monthly: +2.575% [+1.334, +3.831]
  
  Compare lag_response_pm25_spei12_addon.rds against the main analysis
  lag_response_stageB.rds (same structure) in a separate comparison step.
