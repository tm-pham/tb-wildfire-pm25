# ==============================================================================
# Recompute the corrected (partial-out) Conley SEs for a finished DLNM run
# ==============================================================================
#
# Why: in batch 6 the concentration-based DLNM (run_penalized_DLNM_pm25.R)
# fell back to the legacy Conley estimator, because vcov_conley_bam() looked up
# the crossbasis coefficients by position ("cb_pm251") while mgcv names them by
# the crossbasis column names ("cb_pm25v1.l1"). The lookup is fixed in
# spline_DLM_bam.R; this script applies the corrected estimator to the saved
# fit. NO refit: point estimates are unchanged, only the SEs move.
#
# It rebuilds the Stage A design from the panel (same cleaning and bases as the
# run script), computes mu = exp(X b + offset) from the saved coefficients
# (the slimmed model keeps every coefficient, fixed effects included), and
# reconstitutes the fields vcov_conley_bam() reads. Built-in check: the legacy
# path (partial_out = FALSE) must reproduce the run's saved conley_vcov, which
# validates the rebuilt design, sample and fitted values together.
#
# Outputs (in the run folder):
#   models/stageA_pm25_penalized_dlnm_conley_fixed.rds  slim model, corrected
#       conley_vcov attribute (legacy one kept as attr "conley_vcov_legacy")
#   results/crosspred_pm25_stageA_conley_fixed.rds
#   results/conley_partial_out/consecutive_increase_old_vs_new.csv + log
#
# Launch with cwd inside code/. Env: DLNM_RUN (run folder name).
# ==============================================================================

if (!nzchar(Sys.getenv("PM25_SOURCE"))) Sys.setenv(PM25_SOURCE = "GFED_fire")
source(here::here("00_config", "init.R"))
suppressPackageStartupMessages({ library(dlnm); library(mgcv) })

DLNM_RUN <- Sys.getenv(
    "DLNM_RUN",
    "20261123_183227_GFED_fire_penalized_dlnm_pm25_q90_varps_K8_lagns_df4_no_no2_lag1_24_phaseFE"
)

# Spec of the run (must match its README / run_penalized_DLNM_pm25.R).
PM25_METRIC <- "q90_pm25"
PM25_VAR_DF <- 8        # argvar ps
PM25_LAG_DF <- 4        # arglag ns
MIN_LAG <- 1
MAX_LAG <- 24
TEMP_LAG_DF <- 3
PRECIP_LAG_DF <- 3
CONLEY_CUTOFF <- 300
OUTCOME_VAR <- "total_cases"
PM25_PRED_MAX <- 50
REF_STEPS <- list(c(5, 15), c(15, 25), c(25, 35), c(35, 45))  # consecutive increases

run_dir <- file.path(PANEL_RESULTS, "spline_dlnm_pm25", DLNM_RUN)
out_dir <- file.path(run_dir, "results", "conley_partial_out")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(out_dir, "recompute_conley_partial_out_dlnm_log.txt")
cat("", file = log_file)
say <- function(...) {
    msg <- sprintf(...)
    cat(msg, "\n")
    cat(msg, "\n", file = log_file, append = TRUE)
}
say("Run: %s", DLNM_RUN)

model <- readRDS(file.path(run_dir, "models", "stageA_pm25_penalized_dlnm.rds"))
V_saved <- attr(model, "conley_vcov")
stopifnot(!is.null(V_saved))
b <- coef(model)
say("Saved model: %d coefficients; saved Conley block %d x %d (cutoff %s km)",
    length(b), nrow(V_saved), ncol(V_saved), attr(V_saved, "cutoff_km"))

# ------------------------------------------------------------------------------
# 1. Rebuild the Stage A analysis data exactly as the run script
# ------------------------------------------------------------------------------
analysis_data <- readRDS(file.path(DATA_PROCESSED, "panel_regression_data", REGRESSION_DATA)) %>%
    filter(date_month >= START_DATE & date_month <= END_DATE)
analysis_df <- clean_panel_data(
    data = analysis_data,
    min_population = 1000,
    max_zero_frac = 1.0,
    min_pm25_coverage = 0.5,
    max_lag = MAX_LAG,
    require_full_panel = TRUE,
    analysis_start_year = 2003
)$data
rm(analysis_data); invisible(gc())
analysis_df <- prepare_bam_factors(analysis_df)
analysis_df <- add_pandemic_phase(analysis_df)

PM25_LAG_VARS <- paste0(PM25_METRIC, "_mean_lag", MIN_LAG:MAX_LAG, "mo")
TEMP_LAG_VARS <- paste0("avg_temp_mean_lag", 1:MAX_LAG, "mo")
PRECIP_LAG_VARS <- paste0("avg_precip_mean_lag", 1:MAX_LAG, "mo")
keep_cols <- c(OUTCOME_VAR, "population", "code_municip", "state_year", "state_month",
               "state_pandemic_phase", "prop_geneXpert", "date_month", "lat", "lon",
               PM25_LAG_VARS, TEMP_LAG_VARS, PRECIP_LAG_VARS)
analysis_df <- as.data.frame(analysis_df[, keep_cols])
invisible(gc())

# Crossbasis on the FULL cleaned sample (as in the run: the ps knots depend on
# the exposure range of every row passed to crossbasis(), NA rows included).
pm25_lag_mat <- as.matrix(analysis_df[, PM25_LAG_VARS])
cb_pm25 <- crossbasis(pm25_lag_mat, lag = c(MIN_LAG, MAX_LAG),
                      argvar = list(fun = "ps", df = PM25_VAR_DF),
                      arglag = list(fun = "ns", df = PM25_LAG_DF))
cb_coef_names <- paste0("cb_pm25", colnames(cb_pm25))
stopifnot(all(cb_coef_names %in% names(b)), nrow(V_saved) == ncol(cb_pm25))

cb_temp <- create_spline_crossbasis(analysis_df, TEMP_LAG_VARS, lag_df = TEMP_LAG_DF,
                                    lag_range = c(MIN_LAG, MAX_LAG), prefix = "temp_cb",
                                    verbose = FALSE)
cb_precip <- create_spline_crossbasis(cb_temp$data, PRECIP_LAG_VARS, lag_df = PRECIP_LAG_DF,
                                      lag_range = c(MIN_LAG, MAX_LAG), prefix = "precip_cb",
                                      verbose = FALSE)
dat <- cb_precip$data
dat[c(PM25_LAG_VARS, TEMP_LAG_VARS, PRECIP_LAG_VARS)] <- NULL
stopifnot(all(c(cb_temp$cb_names, cb_precip$cb_names) %in% names(b)))

# Rows the fit used: na.omit over the model variables.
model_vars <- c(OUTCOME_VAR, "population", "code_municip", "state_year", "state_month",
                "state_pandemic_phase", "prop_geneXpert", cb_temp$cb_names, cb_precip$cb_names)
ok <- stats::complete.cases(dat[, model_vars]) & stats::complete.cases(unclass(cb_pm25))
cb_fit <- unclass(cb_pm25)[ok, , drop = FALSE]
attributes(cb_fit) <- list(dim = dim(cb_fit), dimnames = list(NULL, colnames(cb_pm25)))
dat <- dat[ok, ]
rownames(dat) <- NULL
say("Rebuilt design: %d rows, %d municipalities, %s cases", nrow(dat),
    dplyr::n_distinct(dat$code_municip), format(sum(dat[[OUTCOME_VAR]]), big.mark = ","))

# ------------------------------------------------------------------------------
# 2. Fitted values from the saved coefficients
# ------------------------------------------------------------------------------
fac_coef <- function(term, v) {
    out <- b[paste0(term, as.character(v))]
    out[is.na(out)] <- 0   # reference / aliased level
    unname(out)
}
eta <- drop(cb_fit %*% b[cb_coef_names]) +
    drop(as.matrix(dat[, cb_temp$cb_names]) %*% b[cb_temp$cb_names]) +
    drop(as.matrix(dat[, cb_precip$cb_names]) %*% b[cb_precip$cb_names]) +
    dat$prop_geneXpert * b[["prop_geneXpert"]] +
    fac_coef("state_pandemic_phase", dat$state_pandemic_phase) +
    fac_coef("code_municip", dat$code_municip) +
    fac_coef("state_year", dat$state_year) +
    fac_coef("state_month", dat$state_month) +
    log(dat$population)
mu <- exp(eta)
y <- dat[[OUTCOME_VAR]]
# Poisson score equations: fitted and observed totals agree when the design and
# coefficients match the fit (unpenalized FE columns sum to zero score).
say("Sum(y) = %.1f, sum(mu) = %.1f (ratio %.6f)", sum(y), sum(mu), sum(mu) / sum(y))
if (abs(sum(mu) / sum(y) - 1) > 1e-4) {
    stop("Rebuilt fitted values do not reproduce the fit (sum(mu) != sum(y)). ",
         "Panel, cleaning or bases changed since the run?")
}

# ------------------------------------------------------------------------------
# 3. Reconstitute the fields of the model object vcov_conley_bam() reads
# ------------------------------------------------------------------------------
mf <- data.frame(y)
names(mf) <- OUTCOME_VAR
mf$cb_pm25 <- cb_fit
for (v in c(cb_temp$cb_names, cb_precip$cb_names, "prop_geneXpert",
            "state_pandemic_phase", "code_municip", "state_year", "state_month")) {
    mf[[v]] <- dat[[v]]
}
rownames(mf) <- seq_len(nrow(mf))
m2 <- model
m2$model <- mf
m2$y <- y
m2$fitted.values <- mu
m2$linear.predictors <- eta
m2$weights <- mu
m2$prior.weights <- rep(1, length(y))
m2$family <- poisson(link = "log")
m2$terms <- stats::terms(stats::as.formula(paste(
    OUTCOME_VAR, "~ 0 + cb_pm25 +", paste(names(mf)[-(1:2)], collapse = " + "))))
invisible(gc())

# ------------------------------------------------------------------------------
# 4. Check (legacy reproduces saved) and corrected Conley
# ------------------------------------------------------------------------------
V_old <- vcov_conley_bam(m2, dat, cutoff = CONLEY_CUTOFF, dl_prefix = "cb_pm25",
                         lat = "lat", lon = "lon", unconditional = FALSE,
                         partial_out = FALSE, verbose = FALSE)
dev <- max(abs(V_old - V_saved)) / max(abs(V_saved))
say("Check: legacy recompute vs saved conley_vcov, max rel diff = %.2e", dev)
if (dev > 1e-5) stop("Legacy recompute does not reproduce the saved Conley vcov.")

t0 <- Sys.time()
V_new <- vcov_conley_bam(m2, dat, cutoff = CONLEY_CUTOFF, dl_prefix = "cb_pm25",
                         lat = "lat", lon = "lon", unconditional = FALSE,
                         partial_out = TRUE, verbose = TRUE)
say("Corrected Conley computed in %.1f min; partial-out used: %s",
    as.numeric(difftime(Sys.time(), t0, units = "mins")), isTRUE(attr(V_new, "partial_out")))
if (!isTRUE(attr(V_new, "partial_out"))) {
    stop("Partial-out still fell back: ", attr(V_new, "partial_out_error"))
}

# ------------------------------------------------------------------------------
# 5. Old vs new: cumulative RR for consecutive 10 ug/m3 increases
# ------------------------------------------------------------------------------
dimnames(V_old) <- dimnames(V_new) <- list(cb_coef_names, cb_coef_names)
cp_at <- function(V, cen, at) {
    crosspred(cb_pm25, coef = b[cb_coef_names], vcov = V, model.link = "log",
              cen = cen, at = at, cumul = FALSE)
}
rows <- list()
for (st in REF_STEPS) {
    for (lbl in c("old", "new")) {
        cp <- cp_at(if (lbl == "old") V_old else V_new, cen = st[1], at = st[2])
        rows[[length(rows) + 1]] <- data.frame(
            from = st[1], to = st[2], estimator = lbl,
            cum_rr = unname(cp$allRRfit), lo95 = unname(cp$allRRlow), hi95 = unname(cp$allRRhigh),
            se_log = unname(cp$allse))
    }
}
cmp <- do.call(rbind, rows)
write.csv(cmp, file.path(out_dir, "consecutive_increase_old_vs_new.csv"), row.names = FALSE)
print(cmp, digits = 4)
for (i in seq_len(nrow(cmp))) {
    say("%2d -> %2d ug/m3 [%s]: cumulative RR %.3f (%.3f, %.3f)", cmp$from[i], cmp$to[i],
        cmp$estimator[i], cmp$cum_rr[i], cmp$lo95[i], cmp$hi95[i])
}

# ------------------------------------------------------------------------------
# 6. Save: corrected slim model + crosspred on the run's grid
# ------------------------------------------------------------------------------
V_out <- V_new
attr(V_out, "cutoff_km") <- CONLEY_CUTOFF
attr(model, "conley_vcov_legacy") <- V_saved
attr(model, "conley_vcov") <- V_out
attr(model, "vcov_type") <- sprintf(
    "Conley spatial HAC, partial-out (cutoff = %g km, bread = Vp); recomputed post hoc", CONLEY_CUTOFF)
saveRDS(model, file.path(run_dir, "models", "stageA_pm25_penalized_dlnm_conley_fixed.rds"))

cen <- median(pm25_lag_mat[, 1], na.rm = TRUE)
cp_new <- crosspred(cb_pm25, coef = b[cb_coef_names], vcov = V_new, model.link = "log",
                    cen = cen, at = seq(0, PM25_PRED_MAX, by = 0.5), cumul = TRUE)
saveRDS(cp_new, file.path(run_dir, "results", "crosspred_pm25_stageA_conley_fixed.rds"))
say("Wrote corrected model, crosspred and comparison to %s", run_dir)
