========================================================================
RUN README
========================================================================

Created:       2026-11-24 06:17:20
Script:        run_burning_season.R
Run ID:        20261124_061448_GFED_fire_burning_season_outcome_split_4mo_exceed25_k8_lag1_24_phaseFE

Description:
  Burning-season outcome split, penalized DLM (4-month state windows): PM2.5 > 25, k=8, lags 1-24, FE=muni+state×year+state×month

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE       = GFED_fire
  THRESHOLD         = 25
  MIN_LAG           = 1
  MAX_LAG           = 24
  LAG_K             = 8
  SCALE_PER         = 14
  SEASON_SPLIT      = outcome
  SEASON_LENGTH     = 4
  MIN_STATE_DAYS    = 100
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
  Effect modification by calendar month of the outcome (month t):
    dl_inseason / dl_offseason: penalized P-spline lag blocks (headline basis + penalty, k=8)
    + temperature (ns df=3) + precipitation (ns df=3) + GeneXpert + pandemic phase
  Fixed effects: muni + state×year + state×month
  Joint Conley spatial-HAC (300 km) over both blocks; contrast test uses the joint vcov.
  Compare each block to the headline lag_response_stageB.rds.

------------------------------------------------------------------------
BURNING-SEASON WINDOWS
------------------------------------------------------------------------
  National: Jul-Aug-Sep-Oct (96.6% of exceedance days)
  AC Jul-Aug-Sep-Oct 100.0%
  AL Jul-Aug-Sep-Oct 0.0% (national window)
  AM Jul-Aug-Sep-Oct 99.6%
  AP Jul-Aug-Sep-Oct NaN% (national window)
  BA Sep-Oct-Nov-Dec 89.8%
  CE Sep-Oct-Nov-Dec 95.8%
  DF Jul-Aug-Sep-Oct 100.0% (national window)
  ES Jul-Aug-Sep-Oct 89.7% (national window)
  GO Jul-Aug-Sep-Oct 100.0%
  MA Jul-Aug-Sep-Oct 97.0%
  MG Jul-Aug-Sep-Oct 100.0%
  MS Aug-Sep-Oct-Nov 99.6%
  MT Jun-Jul-Aug-Sep 92.9%
  PA Jul-Aug-Sep-Oct 99.8%
  PB Jul-Aug-Sep-Oct NaN% (national window)
  PE Jul-Aug-Sep-Oct 0.0% (national window)
  PI Aug-Sep-Oct-Nov 94.1%
  PR Jul-Aug-Sep-Oct 98.9%
  RJ Jul-Aug-Sep-Oct 100.0% (national window)
  RN Jul-Aug-Sep-Oct NaN% (national window)
  RO Jul-Aug-Sep-Oct 97.2%
  RR Jan-Feb-Mar-Apr 96.5%
  RS Jul-Aug-Sep-Oct 98.0%
  SC Jul-Aug-Sep-Oct 97.8%
  SE Jul-Aug-Sep-Oct 0.0% (national window)
  SP Jul-Aug-Sep-Oct 100.0%
  TO Jul-Aug-Sep-Oct 99.8%
  Exceedance days in the burning-season block (analytic panel, lags 1-24): 33.3%

========================================================================
End of README — generated 2026-11-24 06:17:20
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1397088
  Municipalities    : 5544

------------------------------------------------------------------------
SPLIT PM2.5 EFFECTS
------------------------------------------------------------------------
  Analytic sample: 1,263,996 obs, 5544 municipalities, 1,504,346 TB cases
  Burning-season outcome months  avg monthly (per 14 days >25): +3.28% [+2.01, +4.56], peak lag 13, EDF 3.0
  Off-season outcome months      avg monthly (per 14 days >25): +2.51% [+1.09, +3.95], peak lag 11, EDF 3.7
  Contrast (Burning-season outcome months vs Off-season outcome months): avg monthly RR ratio 1.0075 [0.9980, 1.0170], p = 0.121
