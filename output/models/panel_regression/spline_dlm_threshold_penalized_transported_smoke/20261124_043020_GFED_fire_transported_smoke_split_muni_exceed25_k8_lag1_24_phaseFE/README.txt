========================================================================
RUN README
========================================================================

Created:       2026-11-24 04:33:09
Script:        run_transported_smoke.R
Run ID:        20261124_043020_GFED_fire_transported_smoke_split_muni_exceed25_k8_lag1_24_phaseFE

Description:
  Transported-smoke split-exposure penalized DLM (local fire = municipality burned area): PM2.5 > 25, k=8, lags 1-24, FE=muni+state×year+state×month

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE       = GFED_fire
  THRESHOLD         = 25
  MIN_LAG           = 1
  MAX_LAG           = 24
  LAG_K             = 8
  SCALE_PER         = 14
  LOCAL_FIRE_SCALE  = muni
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
  Single fit, exposure split by local fire in the exposure month (GFA burned area > 0):
    dl_nofire   = exceedance days in months with NO burned area in the municipality
    dl_withfire = exceedance days in months WITH burned area in the municipality
    each a penalized P-spline lag block (same basis + penalty as headline, k=8)
    + temperature (ns df=3) + precipitation (ns df=3) + GeneXpert + pandemic phase
  Fixed effects: muni + state×year + state×month
  Joint Conley spatial-HAC (300 km) over both blocks; contrast test uses the joint vcov.
  Compare each block to the headline lag_response_stageB.rds.

------------------------------------------------------------------------
EXPOSURE SPLIT
------------------------------------------------------------------------
  Share of exceedance days in months without local fire: 34.4%
    by lag 1 / 12 / 24: 34.6% / 34.4% / 34.3%

========================================================================
End of README — generated 2026-11-24 04:33:09
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1397088
  Municipalities    : 5544

------------------------------------------------------------------------
SPLIT-EXPOSURE PM2.5 EFFECTS
------------------------------------------------------------------------
  Analytic sample: 1,263,996 obs, 5544 municipalities, 1,504,346 TB cases
  Smoke, no local fire   avg monthly (per 14 days >25): +1.46% [-1.45, +4.47], peak lag 24, EDF 2.0
  Smoke with local fire  avg monthly (per 14 days >25): +2.92% [+1.71, +4.15], peak lag 11, EDF 4.9
  Contrast (Smoke, no local fire vs Smoke with local fire): avg monthly RR ratio 0.9858 [0.9617, 1.0105], p = 0.258
