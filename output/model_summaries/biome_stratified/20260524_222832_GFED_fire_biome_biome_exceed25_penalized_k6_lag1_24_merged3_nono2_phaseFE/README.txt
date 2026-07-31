========================================================================
RUN README
========================================================================

Created:       2026-05-24 22:28:32
Script:        01_fit_biome.R
Run ID:        20260524_222832_GFED_fire_biome_biome_exceed25_penalized_k6_lag1_24_merged3_nono2_phaseFE

Description:
  Biome interaction Stage B (no NO2): PM2.5 > 25 x biome + climate, penalized_k6, lag 1-24

------------------------------------------------------------------------
PARAMETERS
------------------------------------------------------------------------
  PM25_SOURCE                        = GFED_fire
  POLLUTANT_TYPE                     = PM2.5
  THRESHOLD                          = 25
  INCLUDE_NO2                        = FALSE
  NO2_THRESHOLD                      = n/a (NO2 excluded)
  NO2_LAG_DF                         = n/a (NO2 excluded)
  NO2_LAG_K                          = n/a (NO2 excluded)
  INCLUDE_PANDEMIC_PHASE             = TRUE
  INCLUDE_URBAN_PANDEMIC_INTERACTION = FALSE
  USE_PENALIZED                      = TRUE
  MIN_LAG                            = 1
  MAX_LAG                            = 24
  LAG_K                              = 6
  SCALE_PER                          = 14
  TEMP_LAG_DF                        = 3
  PRECIP_LAG_DF                      = 3
  TEMP_PENALIZED                     = FALSE
  PRECIP_PENALIZED                   = FALSE
  TEMP_LAG_K                         = 8
  PRECIP_LAG_K                       = 8
  CONLEY_CUTOFF                      = 300
  VCOV_UNCONDITIONAL                 = TRUE
  NTHREADS                           = 1
  USE_POP_WEIGHTS                    = FALSE
  CLEAN_MODE                         = full
  BIOME_MERGE                        = Pantanal -> Pantanal; Cerrado -> Cerrado + Caatinga; Caatinga -> Cerrado + Caatinga; Pampa -> Mata Atlântica + Pampa; Mata Atlântica -> Mata Atlântica + Pampa
  ADDITIONAL_COVARS                  = prop_geneXpert, state_pandemic_phase
  OUTCOME_VAR                        = total_cases
  START_DATE                         = 2003-01-01
  END_DATE                           = 2023-12-31

------------------------------------------------------------------------
MODEL STRUCTURE
------------------------------------------------------------------------
  Single bam() model with biome x lag interaction
  3 biome-specific penalized lag blocks for PM2.5 only (NO2 excluded)
  Biomes: Amazonia, Cerrado, Caatinga, Mata Atlantica, Pampa, Pantanal
  Lag basis: penalized P-spline
  Fitting engine: bam(fREML) with paraPen
  Fixed effects: code_municip, state_year, state_month
  Outcome: total_cases ~ offset(log(population)), Poisson log-link
  Inference vcov: JOINT Conley spatial HAC across biome blocks (cutoff 300 km), Bayesian posterior bread = Vc unconditional (Wood 2017 §6.10; Wood, Pya & Saefken 2016 JASA; Marra & Wood 2012 SJS for Vc)

========================================================================
End of README — generated 2026-05-24 22:28:32
========================================================================

------------------------------------------------------------------------
DATA EXTENT (OBSERVED)
------------------------------------------------------------------------
  Actual date range : 2003-01-01 to 2023-12-01
  Observations      : 1396836
  Municipalities    : 5543
