========================================================================
RUN README
========================================================================

Created:       2026-11-23 18:48:29
Script:        run_distant_substitution_perm.R
Run ID:        20261123_184829_GFED_fire_subst_perm_exceed25_lag12mo_mind1500_B500

Description:
  Substitution placebo permutation (collapsed 12mo, B=500): PM2.5 >25, min_dist=1500km

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE       = GFED_fire
  THRESHOLD         = 25
  COLLAPSED_LAG     = 12
  MIN_DIST_KM       = 1500
  N_DRAWS           = 500
  CONLEY_CUTOFF     = 300
  BASE_SEED         = 1
  MIN_COVERAGE_FRAC = 0.9
  SCALE_PER         = 14
  CLEAN_MODE        = full
  OUTCOME_VAR       = total_cases
  START_DATE        = 2003-01-01
  END_DATE          = 2023-12-31

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  Substitution placebo: donor exposure REPLACES the real one (no local term).
  Backend: fixest::fepois() with Conley spatial SEs
  Exposure: pm25_exceed25_lag12mo (donor's series, borrowed)
  Climate: 3-month grouped means wrapped in splines::ns(., df=3 or 4)
  Fixed effects: code_municip + state_year + state_month
  Outcome: total_cases ~ ... + offset(log(population)), Poisson log-link

========================================================================
End of README — generated 2026-11-23 18:48:29
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1397088
  Municipalities    : 5544

------------------------------------------------------------------------
PLACEBO PERMUTATION RESULT
------------------------------------------------------------------------
  Converged placebo draws : 500 / 500
  Real-exposure effect    : +2.163% (per 14 days >25)
  Placebo mean            : +0.212%
  Placebo 95% range       : [-0.811%, +1.253%]
  Permutation p (two-sided): 0.0000
  Permutation p (one-sided): 0.0000
  Mean donor distance (km): 2140
  Mean real-donor cor     : -0.0053
