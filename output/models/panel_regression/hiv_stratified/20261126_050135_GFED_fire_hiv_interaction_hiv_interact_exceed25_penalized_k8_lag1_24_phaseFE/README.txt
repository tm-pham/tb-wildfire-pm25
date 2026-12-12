========================================================================
RUN README
========================================================================

Created:       2026-11-26 05:01:35
Script:        run_hiv_interaction.R
Run ID:        20261126_050135_GFED_fire_hiv_interaction_hiv_interact_exceed25_penalized_k8_lag1_24_phaseFE

Description:
  HIV interaction: PM2.5 > 25 x HIV status, penalized_k8, lag 1-24

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE       = GFED_fire
  THRESHOLD         = 25
  USE_PENALIZED     = TRUE
  LAG_K             = 8
  LAG_DF            = 4
  MIN_LAG           = 1
  MAX_LAG           = 24
  SCALE_PER         = 14
  CONLEY_CUTOFF     = 300
  TEMP_LAG_DF       = 3
  PRECIP_LAG_DF     = 3
  TEMP_PENALIZED    = FALSE
  PRECIP_PENALIZED  = FALSE
  TEMP_LAG_K        = 8
  PRECIP_LAG_K      = 8
  CLEAN_MODE        = full
  STUDY_START       = NULL
  STUDY_END         = NULL
  ADDITIONAL_COVARS = prop_geneXpert, state_pandemic_phase
  OUTCOME_VAR       = cases (stacked by HIV group)

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  Single bam() model with HIV x lag interaction
  2 HIV-specific penalized lag blocks for PM2.5 (4 total with climate)
  Lag basis: penalized_k8
  Stacked panel: each (muni, month) appears twice (HIV+, HIV-)
  Outcome: cases ~ offset(log(population)) (total pop for both groups)
  Fixed effects: code_municip, state_year, state_month, hiv_group
  Fitting engine: bam(fREML) with paraPen

========================================================================
End of README — generated 2026-11-26 05:01:35
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1397088
  Municipalities    : 5544
