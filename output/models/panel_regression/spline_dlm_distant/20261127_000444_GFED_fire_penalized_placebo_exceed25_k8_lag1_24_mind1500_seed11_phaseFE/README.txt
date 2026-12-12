========================================================================
RUN README
========================================================================

Created:       2026-11-27 00:07:18
Script:        run_distant_penalized_nce.R
Run ID:        20261127_000444_GFED_fire_penalized_placebo_exceed25_k8_lag1_24_mind1500_seed11_phaseFE

Description:
  Distant PM2.5 NCE (substitution/placebo, penalized DLM): PM2.5 >25, lags 1-24, min_dist=1500km, seed=11

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE       = GFED_fire
  POLLUTANT_TYPE    = PM2.5
  THRESHOLD         = 25
  MIN_LAG           = 1
  MAX_LAG           = 24
  EXPOSURE_K        = 8
  MIN_DIST_KM       = 1500
  SEED              = 11
  MIN_COVERAGE_FRAC = 0.9
  SCALE_PER         = 14
  TEMP_LAG_DF       = 3
  PRECIP_LAG_DF     = 3
  CONLEY_CUTOFF     = 300
  NTHREADS          = 1
  CLEAN_MODE        = full
  USE_POP_WEIGHTS   = FALSE
  ADDITIONAL_COVARS = prop_geneXpert, state_pandemic_phase
  OUTCOME_VAR       = total_cases
  N_TB_CASES        = 1,670,743
  START_DATE        = 2003-01-01
  END_DATE          = 2023-12-01

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  Distant PM2.5 NCE, SUBSTITUTION (placebo) design on the penalized DLM.
  The real exposure is REPLACED by a random distant donor's exceedance
  history; the headline model is refitted on the donor exposure alone.
  Donor PM2.5 lags 1-24 (penalized P-spline, k=8), donor >= 1500 km away
  Climate: temperature + precipitation unpenalized natural-spline cross-bases
  Fitting engine: bam(fREML) with paraPen -- NO discrete=TRUE (project rule)
  Fixed effects: code_municip + state_year + state_month
  Outcome: total_cases ~ ... + offset(log(population)), Poisson log-link
  Conley spatial HAC SEs (cutoff = 300 km)

========================================================================
End of README — generated 2026-11-27 00:07:18
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1397088
  Municipalities    : 5544

------------------------------------------------------------------------
RANDOM DONOR ASSIGNMENT
------------------------------------------------------------------------
  Seed                : 11
  Min distance floor  : 1500 km
  Eligible donors     : 5544 / 5544 munis (>= 90% coverage)
  Donor distance (km) : mean 2148, min 1500, max 3984

------------------------------------------------------------------------
RESULT
------------------------------------------------------------------------
  Placebo (donor) cumulative : -10.459% [-26.169, 8.594]  (per 14 days >25, Conley 95% CI)
  Placebo significant        : no (passes falsification)
  Fit n                      : 1,263,996 muni-months
  edf                        : 0.0
