========================================================================
RUN README
========================================================================

Created:       2026-11-23 18:15:24
Script:        05_run_age_interaction_microregion.R
Run ID:        20261123_181524_GFED_fire_age_interaction_microregion_microregion_age_interact_exceed25_penalized_k8_lag1_24_phaseFE

Description:
  MICROREGION FE - Age interaction: PM2.5 > 25 x age group, penalized_k8, lag 1-24

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE          = GFED_fire
  SPATIAL_UNIT         = IBGE microregion (~558 units)
  POLLUTANT_TYPE       = PM2.5
  THRESHOLD            = 25
  USE_PENALIZED        = TRUE
  LAG_K                = 8
  LAG_DF               = 4
  MIN_LAG              = 1
  MAX_LAG              = 24
  SCALE_PER            = 14
  CONLEY_CUTOFF        = 300
  VCOV_UNCONDITIONAL   = FALSE
  TEMP_LAG_DF          = 3
  PRECIP_LAG_DF        = 3
  TEMP_PENALIZED       = FALSE
  PRECIP_PENALIZED     = FALSE
  NTHREADS             = 1
  USE_POP_WEIGHTS      = FALSE
  USE_AGE_SPECIFIC_POP = TRUE
  CLEAN_MODE           = none
  REFERENCE_GROUP      = working_age_15_59
  ADDITIONAL_COVARS    = prop_geneXpert, state_pandemic_phase
  AGE_GROUPS           = Pediatric (0-14), Working-age (15-59), Elderly (60+)
  OUTCOME_VAR          = cases (stacked by age group)
  START_DATE           = 2003-01-01
  END_DATE             = 2023-12-31

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  MICROREGION effect-modification by age. Spatial unit aggregated
  from muni->micro via population-weighted means (exposure) and sums
  (cases, age-specific populations, total population). Lag variables
  rebuilt on the aggregated panel.
  Single bam() model with age x PM2.5 lag interaction:
    - 3 age-specific penalized lag blocks for PM2.5
    - climate cross-bases shared across groups
  Lag basis: penalized_k8
  Stacked panel: each (microregion, month) appears 3x (one per age group)
  Outcome: cases ~ offset(log(pop_<age_group>)), Poisson log-link
  Fixed effects: code_municip (=code_micro), state_year, state_month, age_group
  Inference: joint Conley spatial HAC across the 3 age lag blocks
  Fitting engine: bam(fREML) with paraPen (no discrete; project default)

========================================================================
End of README — generated 2026-11-23 18:15:24
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2005-01-01 to 2023-12-01
  Observations      : 127224
  Municipalities    : 558
