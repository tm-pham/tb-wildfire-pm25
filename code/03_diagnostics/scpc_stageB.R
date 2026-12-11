# ==============================================================================
# SCPC / C-SCPC confidence intervals for the Stage B average monthly effect
# ==============================================================================
#
# Spatial-correlation-robust inference of Mueller & Watson (SCPC, Econometrica
# 2022, https://doi.org/10.3982/ECTA19465; C-SCPC, JBES 2023,
# https://doi.org/10.1080/07350015.2022.2127737), applied post hoc to a
# finished Stage B run (no refit) through per-municipality influence values
# (01_functions/scpc.R). Unlike Conley, the critical value guarantees size for
# any exponential spatial correlation with average pairwise correlation up to
# rho_max; C-SCPC also conditions on the (spatially concentrated) exposure.
# OPTIONAL diagnostic: not part of the batch or the main reporting (Conley
# 300 km stays primary); at most one supplement figure. Plain SCPC is shown
# for reference only: it under-covers on this concentrated design
# (sim_scpc_real_design.R), so report C-SCPC.
#
# Launch with cwd inside code/. Env: STAGE_B_RUN, NS_INTERCEPT, RHO_MAX
# (comma list), SCPC_QMAX.
# ==============================================================================

if (!nzchar(Sys.getenv("PM25_SOURCE"))) Sys.setenv(PM25_SOURCE = "GFED_fire")
source(here::here("00_config", "init.R"))
source(here::here("01_functions", "scpc.R"))
source(here::here("01_functions", "rebuild_stageB_design.R"))

STAGE_B_RUN <- Sys.getenv(
    "STAGE_B_RUN",
    "20261122_210802_GFED_fire_penalized_poisson_exceed25_k8_lag1_24_feSY_SM_phaseFE"
)
NS_INTERCEPT <- as.logical(Sys.getenv("NS_INTERCEPT", "TRUE"))
RHO_MAX <- as.numeric(strsplit(Sys.getenv("RHO_MAX", "0.03,0.01"), ",")[[1]])
SCPC_QMAX <- as.integer(Sys.getenv("SCPC_QMAX", "60"))
SCALE_PER <- 14

run_dir <- file.path(PANEL_RESULTS, "spline_dlm_threshold_penalized", STAGE_B_RUN)
out_dir <- file.path(PANEL_RESULTS, "conley_partial_out_check", STAGE_B_RUN, "scpc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

rb <- rebuild_stageB_design(run_dir, ns_intercept = NS_INTERCEPT)
dat <- rb$dat; m2 <- rb$m2; model <- rb$model; pl_B <- rb$pl_B
rm(rb); invisible(gc())

# Influence values for the average monthly log-RR per SCALE_PER days
L <- nrow(pl_B$lag_basis)
c_avg <- colSums(pl_B$lag_basis) / L * SCALE_PER
dl <- paste0("dl_mat", seq_len(ncol(pl_B$lag_basis)))
A <- vcov(model)[dl, dl] / model$sig2
theta <- sum(c_avg * coef(model)[dl])
t0 <- Sys.time()
Z <- .conley_partial_out(m2, as.matrix(m2$model$dl_mat), "dl_mat")
cat(sprintf("Partial-out of exposure block: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
xb <- drop(Z %*% (A %*% c_avg))
w <- as.numeric(m2$weights)
r <- .conley_glm_score_factor(m2)

loc_key <- paste(dat$lat, dat$lon)
ukey <- unique(loc_key)
loc_idx <- match(loc_key, ukey)
first <- match(ukey, loc_key)
n_loc <- length(ukey)
phi <- as.numeric(rowsum(xb * r, loc_idx, reorder = TRUE))
cat(sprintf("Locations: %d; theta = %.5f (avg monthly %.3f%%)\n", n_loc, theta, (exp(theta) - 1) * 100))

# Row-level influence design for 03_diagnostics/sim_scpc_real_design.R
if (as.logical(Sys.getenv("SAVE_DESIGN", "FALSE"))) {
    saveRDS(list(xb = xb, w = w, r = r, loc_idx = loc_idx,
                 t_idx = as.integer(factor(dat$date_month)), theta = theta,
                 loc = data.frame(lat = dat$lat[first], lon = dat$lon[first],
                                  code_municip = as.character(dat$code_municip[first]))),
            file.path(out_dir, "scpc_design.rds"))
    cat("Saved scpc_design.rds\n")
}

# Conley 300 km on the same scale, for reference
D <- scpc_dist_km(dat$lat[first], dat$lon[first])
se_conley300 <- sqrt(sum(outer(phi, phi)[D <= 300]))
rm(D); invisible(gc())

to_pct <- function(b) (exp(b) - 1) * 100
rows <- list(data.frame(method = "Conley 300 km", rho_max = NA, q = NA, se = se_conley300,
                        cv = qnorm(0.975), lo = theta - qnorm(0.975) * se_conley300,
                        hi = theta + qnorm(0.975) * se_conley300,
                        p = 2 * pnorm(-abs(theta / se_conley300))))
for (rm_ in RHO_MAX) {
    t0 <- Sys.time()
    st <- scpc_setup(dat$lat[first], dat$lon[first], rho_max = rm_, q_max = SCPC_QMAX)
    V <- scpc_cond_V(xb, w, loc_idx, st$R)
    V_res <- .conley_residualize(m2, V, "dl_mat") # M_V V: all model terms out
    rm(V); invisible(gc())
    Wc <- scpc_cond_W(xb, w, loc_idx, V_res, n_loc)
    rm(V_res); invisible(gc())
    sc <- scpc_inference(phi, theta, st, W_cond = Wc)
    rows[[length(rows) + 1]] <- sc
    cat(sprintf("rho_max %g done in %.1f min (q = %d)\n", rm_, as.numeric(difftime(Sys.time(), t0, units = "mins")), st$q))
    print(transform(sc, lo_pct = to_pct(lo), hi_pct = to_pct(hi)), digits = 4, row.names = FALSE)
    saveRDS(list(setup_q_table = st$q_table, c_min = st$c_min, W_cond = Wc, result = sc),
            file.path(out_dir, sprintf("scpc_rho%g.rds", rm_)))
    rm(st); invisible(gc())
}

res <- do.call(rbind, rows)
res$est_pct <- to_pct(theta)
res$lo_pct <- to_pct(res$lo)
res$hi_pct <- to_pct(res$hi)
cat(sprintf("\nAverage monthly effect per %d exceedance days, run %s\n", SCALE_PER, STAGE_B_RUN))
print(res[, c("method", "rho_max", "q", "cv", "est_pct", "lo_pct", "hi_pct", "p")], digits = 4, row.names = FALSE)
write.csv(res, file.path(out_dir, "scpc_avg_effect.csv"), row.names = FALSE)
saveRDS(list(phi = phi, theta = theta, loc = data.frame(lat = dat$lat[first], lon = dat$lon[first],
             code_municip = as.character(dat$code_municip[first]))),
        file.path(out_dir, "scpc_influence.rds"))
cat("Wrote", out_dir, "\n")
