# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Source Data workbook (Nature Communications)
# Description:
#   Collects the values plotted in each panel of main-text Figs 1-4 and the
#   values of Table 1 into one Excel workbook, one sheet per panel, plus a
#   README sheet. Reads the CSVs written by the figure and table scripts and
#   recomputes nothing, so rerun a figure script first when the figure changes.
#
#   Manuscript numbering -> script (output folder):
#     Fig 1   Fig1_TB_state_map_timeseries.R          (Figure1/)
#     Fig 2   Fig2v4_GFED_map_season_episodes.R (Figure2/, SHOW_ARC=1)
#     Fig 3   Fig3v2_threshold_biome_composite.R      (Figure3v2/)
#     Fig 4   Fig5c_PAF_microregion_year_biome.R      (Figure5c/)
#     Table 1 Table1_descriptive_by_biome.R           (tables/manuscript/Table1/)
#
# Output: output/Source_Data.xlsx
# Launch with cwd inside code/.
# ============================================================================ #

source(here::here("00_config/init.R"))
library(openxlsx)

FIG <- file.path(FIGURES, "manuscript")
TAB <- file.path(PROJECT_ROOT, "output", "tables", "manuscript")
if (!exists("OUT_FILE")) {
  OUT_FILE <- file.path(PROJECT_ROOT, "output", "Source_Data.xlsx")
}

rd <- function(...) {
  f <- file.path(...)
  if (!file.exists(f)) stop("Missing input: ", f, "\n  -> rerun the figure/table script that writes it.")
  read.csv(f, check.names = FALSE, stringsAsFactors = FALSE, encoding = "UTF-8")
}
num <- function(x) suppressWarnings(as.numeric(x))
r <- function(x, d = 2) round(num(x), d)

PER <- "per 14 additional high-exposure days (PM2.5 > 25 ug/m3 unless stated)"
sheets <- list(); notes <- list()
add <- function(name, df, note) { sheets[[name]] <<- df; notes[[name]] <<- note }

# ---------------------------------------------------------------------------- #
# Table 1
# ---------------------------------------------------------------------------- #
t1 <- rd(TAB, "Table1", "Table1_descriptive_by_biome.csv")
names(t1)[1] <- "Characteristic"
add("Table 1", t1,
    "Table 1. Descriptive statistics by biome, Jan 1, 2005 - Dec 31, 2023 (TB outcomes; exposure and covariates from Jan 1, 2003). Values as printed in the table.")

# ---------------------------------------------------------------------------- #
# Fig 1
# ---------------------------------------------------------------------------- #
f1m <- rd(FIG, "Figure1", "Fig1_Brazil_TB_incidence_state_map_timeseries_2005_2023_map_data.csv")
add("Fig 1 map", data.frame(
  `State code (IBGE)` = f1m$code_state, State = f1m$name_state, Abbreviation = f1m$abbrev_state,
  `Mean annual TB notification rate per 100,000` = r(f1m$mean_annual_tb_rate_per_100k, 2),
  check.names = FALSE),
  "Fig. 1 (map). Mean annual TB notification rate per 100,000 per state, 2005-2023 (annual rates averaged over years).")
f1i <- rd(FIG, "Figure1", "Fig1_Brazil_TB_incidence_state_map_timeseries_2005_2023_insets_data.csv")
add("Fig 1 insets", data.frame(
  State = f1i$name_state, Abbreviation = f1i$abbrev_state, Month = f1i$month,
  `TB notifications` = f1i$tb_cases, Population = f1i$population,
  `TB notification rate per 100,000` = r(f1i$tb_rate_per_100k, 3),
  check.names = FALSE),
  "Fig. 1 (insets). Monthly TB notification rate per 100,000 for the five inset states, Jan 2005 - Dec 2023.")

# ---------------------------------------------------------------------------- #
# Fig 2
# ---------------------------------------------------------------------------- #
F2 <- "Fig2v4_GFED_map_season_episodes_GFED_T25_2003_2023_arc_review"
f2a <- rd(FIG, "Figure2", paste0(F2, "_panelA_data.csv"))
add("Fig 2A", data.frame(
  `Municipality code (IBGE, 7-digit)` = f2a$code_municip7, Municipality = f2a$name_muni,
  State = f2a$abbrev_state,
  `Mean days per year with wildfire-related PM2.5 > 25 ug/m3` = r(f2a$mean_days_per_year, 2),
  check.names = FALSE),
  "Fig. 2A. Mean number of days per year with wildfire-related PM2.5 above 25 ug/m3 per municipality, 2003-2023 (uncapped; the map colour scale is capped at the 99th percentile).")
f2b <- rd(FIG, "Figure2", paste0(F2, "_panelB_episode_curve.csv"))
add("Fig 2B", data.frame(
  Biome = f2b$biome, `Episode duration d, days` = f2b$d,
  `Proportion of the biome's high-exposure days in episodes of >= d days, % (plotted)` = r(100 * f2b$share, 1),
  check.names = FALSE),
  "Fig. 2B. Duration of high-exposure episodes (runs of consecutive days with wildfire-related PM2.5 > 25 ug/m3 in a municipality, runs separated by one day below the threshold merged) by biome, 2003-2023: proportion of the biome's high-exposure days that occurred in episodes lasting at least d days, d = 1-45.")
f2c <- rd(FIG, "Figure2", paste0(F2, "_panelC_season_by_year.csv"))
f2c_mean <- rd(FIG, "Figure2", paste0(F2, "_panelC_season_mean.csv"))
f2c_mean$year <- "Mean 2003-2023"
f2c$year <- as.character(f2c$year)
f2c <- rbind(f2c[, c("biome", "year", "month", "days")], f2c_mean[, c("biome", "year", "month", "days")])
add("Fig 2C", data.frame(
  Biome = f2c$biome, Year = f2c$year, `Calendar month` = f2c$month,
  `Mean number of high-exposure days per municipality (plotted)` = r(f2c$days, 3),
  check.names = FALSE),
  "Fig. 2C. Seasonal cycle of high-exposure days (> 25 ug/m3) by biome: for each year and calendar month, the number of high-exposure days averaged over all municipalities in the biome, including those without a high-exposure day. Rows with Year = 'Mean 2003-2023' are the mean across years (coloured line).")

# ---------------------------------------------------------------------------- #
# Fig 3
# ---------------------------------------------------------------------------- #
F3 <- file.path(FIG, "Figure3v2")
f3a <- rd(F3, "Fig3v2_panelA_threshold_avg_GFED_fire_stageB.csv")
add("Fig 3A", data.frame(
  `Threshold, ug/m3` = paste0(">", f3a$threshold), `Lag window` = f3a$window,
  `Average monthly % change` = r(f3a$avg_pct_change),
  `95% CI lower` = r(f3a$ci95_lo), `95% CI upper` = r(f3a$ci95_hi),
  `80% CI lower` = r(f3a$ci80_lo), `80% CI upper` = r(f3a$ci80_hi),
  check.names = FALSE),
  paste("Fig. 3A. Average monthly % change in TB notification rate", sub(" \\(.*", "", PER), "by high-exposure threshold; geometric mean of lag-specific rate ratios; Conley 300 km CIs."))
f3b <- rd(F3, "Fig3v2_panelB_lag_response_main_GFED_fire_stageB.csv")
add("Fig 3B", data.frame(
  `Lag (months)` = f3b$lag, `% change` = r(f3b$pct_change),
  `95% CI lower` = r(f3b$pct_change_lower), `95% CI upper` = r(f3b$pct_change_upper),
  check.names = FALSE),
  paste("Fig. 3B. Lag-specific % change in TB notification rate", PER, "; primary threshold; Conley 300 km 95% CI."))
f3c <- rd(F3, "Fig3v2_panelC_biome_forest_GFED_fire_stageB.csv")
# Case counts per biome group from Table 1 (fitted sample, 2005-2023).
# f3c$total_cases is not used: 12_biome/01_fit_biome.R computes it before the
# 24-month warm-up is dropped, so it includes 2003-04.
t1_cases <- num(gsub(",", "", unlist(t1[t1$Characteristic == "Total TB cases (new and relapse), n", -1])))
names(t1_cases) <- names(t1)[-1]
grp_cases <- c(
  "Amazônia"                  = t1_cases[["Amazônia"]],
  "Cerrado + Caatinga"        = t1_cases[["Cerrado"]] + t1_cases[["Caatinga"]],
  "Mata Atlântica + Pampa"    = t1_cases[["Mata Atlântica"]] + t1_cases[["Pampa"]],
  "Pantanal"                  = t1_cases[["Pantanal"]])
f3c_cases <- unname(grp_cases[f3c$group])
if (anyNA(f3c_cases) || sum(f3c_cases) != t1_cases[["National"]])
  stop("Fig 3C: biome groups do not match Table 1 (", paste(f3c$group, collapse = ", "), ")")
add("Fig 3C", data.frame(
  `Biome group` = f3c$group, `Municipalities, n` = f3c$n_municip, `TB cases, n` = f3c_cases,
  `Average monthly % change` = r(f3c$avg_pct),
  `95% CI lower` = r(f3c$avg_pct_lo), `95% CI upper` = r(f3c$avg_pct_hi),
  `80% CI lower` = r(f3c$avg_pct_lo80), `80% CI upper` = r(f3c$avg_pct_hi80),
  check.names = FALSE),
  paste("Fig. 3C. Biome-specific average monthly % change in TB notification rate", PER, "; lags 1-24; Conley 300 km CIs."))
f3d <- rd(F3, "Fig3v2_panelD_biome_lag_response_GFED_fire_stageB.csv")
add("Fig 3D", data.frame(
  `Biome group` = f3d$group, `Lag (months)` = f3d$lag, `% change` = r(f3d$pct_change),
  `95% CI lower` = r(f3d$pct_change_lower), `95% CI upper` = r(f3d$pct_change_upper),
  check.names = FALSE),
  paste("Fig. 3D. Biome-specific lag-specific % change in TB notification rate", PER, "; 95% CI."))

# ---------------------------------------------------------------------------- #
# Fig 4
# ---------------------------------------------------------------------------- #
F4 <- file.path(FIG, "Figure5c")
f4a <- rd(F4, "Fig5c_panelA_yearly_paf.csv")
f4a <- f4a[num(f4a$n_obs) > 0, ]                      # fitted years only (2005-2023)
add("Fig 4A", data.frame(
  Year = f4a$year, `TB cases, n` = r(f4a$total_cases_observed, 0),
  `TB cases in exposed municipality-months, n` = r(f4a$total_cases_exposed, 0),
  `AFE, % (plotted)` = r(f4a$paf_exposed), `AFE 95% CI lower` = r(f4a$paf_exposed_lo),
  `AFE 95% CI upper` = r(f4a$paf_exposed_hi),
  `Attributable cases, n` = r(f4a$attributable_cases, 0),
  `Attributable cases 95% CI lower` = r(f4a$attributable_cases_lo, 0),
  `Attributable cases 95% CI upper` = r(f4a$attributable_cases_hi, 0),
  check.names = FALSE),
  "Fig. 4A. Attributable fraction in the exposed (AFE, %) by calendar year, with 95% CI (Conley 300 km), and the corresponding attributable cases.")
f4b <- rd(F4, "Fig5c_panelB_microregion_paf.csv")
add("Fig 4B", data.frame(
  `Microregion code (IBGE)` = f4b$code_micro, Microregion = f4b$name_micro, State = f4b$abbrev_state,
  `Dominant biome` = f4b$name_biome,
  `TB cases, n` = r(f4b$total_cases_observed, 0),
  `TB cases in exposed municipality-months, n` = r(f4b$total_cases_exposed, 0),
  `AFE, %` = r(f4b$paf_exposed), `AFE 95% CI lower` = r(f4b$paf_exposed_lo),
  `AFE 95% CI upper` = r(f4b$paf_exposed_hi),
  `AFE plotted, %` = ifelse(is.na(r(f4b$paf_exposed)), 0, r(f4b$paf_exposed)),
  check.names = FALSE),
  "Fig. 4B. AFE (%) by IBGE microregion with its dominant biome. AFE is undefined (blank) for microregions never exposed above 25 ug/m3; these are plotted as 0 (pale end of the biome ramp).")
f4c <- rd(F4, "Fig5c_panelC_biome_paf.csv")
add("Fig 4C", data.frame(
  `Biome group` = f4c$group, `TB cases, n` = r(f4c$total_cases_observed, 0),
  `TB cases in exposed municipality-months, n` = r(f4c$total_cases_exposed, 0),
  `AFE, %` = r(f4c$paf_exposed),
  `95% CI lower` = r(f4c$paf_exposed_lo), `95% CI upper` = r(f4c$paf_exposed_hi),
  `80% CI lower` = r(f4c$paf_exposed_lo_inner), `80% CI upper` = r(f4c$paf_exposed_hi_inner),
  check.names = FALSE),
  "Fig. 4C. AFE (%) by biome group from the biome-stratified model, with 80% and 95% CIs.")
f4d <- rd(F4, "Fig5c_panelD_biome_attributable_cases.csv")
add("Fig 4D", data.frame(
  `Biome group` = f4d$group, `Attributable TB cases, n` = r(f4d$attributable_cases, 0),
  `95% CI lower` = r(f4d$attributable_cases_lo, 0), `95% CI upper` = r(f4d$attributable_cases_hi, 0),
  `80% CI lower` = r(f4d$attributable_cases_lo_inner, 0), `80% CI upper` = r(f4d$attributable_cases_hi_inner, 0),
  check.names = FALSE),
  "Fig. 4D. Number of TB cases attributable to wildfire-related PM2.5 exposure by biome group, with 80% and 95% CIs.")

# ---------------------------------------------------------------------------- #
# Write workbook
# ---------------------------------------------------------------------------- #
wb <- createWorkbook(creator = "Thi Mui Pham")
hdr <- createStyle(textDecoration = "bold", wrapText = TRUE, valign = "top",
                   border = "bottom")
addWorksheet(wb, "README")
readme <- data.frame(
  Sheet = names(sheets),
  Contents = unlist(notes),
  Rows = vapply(sheets, nrow, integer(1)),
  check.names = FALSE)
writeData(wb, "README", c(
  "Source Data for: wildfire-related PM2.5 and tuberculosis notifications in Brazil.",
  "One sheet per panel of main-text Figs. 1-4 and one for Table 1. Values are those plotted in each panel.",
  "CI = confidence interval; AFE = attributable fraction in the exposed; Conley = Conley spatial HAC standard errors (300 km cutoff).",
  ""), startRow = 1, colNames = FALSE)
writeData(wb, "README", readme, startRow = 6, headerStyle = hdr)
setColWidths(wb, "README", cols = 1:3, widths = c(14, 140, 8))
for (nm in names(sheets)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, sheets[[nm]], headerStyle = hdr)
  freezePane(wb, nm, firstRow = TRUE)
  setColWidths(wb, nm, cols = seq_along(sheets[[nm]]),
               widths = if (nm == "Table 1") c(70, rep(18, ncol(sheets[[nm]]) - 1)) else 18)
}
dir.create(dirname(OUT_FILE), recursive = TRUE, showWarnings = FALSE)
saveWorkbook(wb, OUT_FILE, overwrite = TRUE)
cat("Source Data workbook written:", OUT_FILE, "\n")
print(readme[, c("Sheet", "Rows")], row.names = FALSE)
