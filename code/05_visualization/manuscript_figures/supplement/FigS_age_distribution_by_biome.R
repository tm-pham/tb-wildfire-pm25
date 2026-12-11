# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - Age distribution of TB notifications, nationally and by biome
# ---------------------------------------------------------------------------- #
# Description:
#   Descriptive companion to the age effect-modification analysis
#   (FigS_age_microregion_effect_modification.R). Summarises how TB
#   notifications are distributed across the three analysis age groups
#   (Pediatric 0-14, Working-age 15-59, Elderly 60+), nationally and within
#   each of Brazil's six biomes.
#
#   Panels (mapped to content in the caption; no in-plot titles):
#     (A) National age composition by year of diagnosis (stacked shares;
#         each year sums to 100% of age-known notifications) -- shows the
#         national split and its stability over the study period.
#     (B) Age composition within each biome (stacked shares; each biome bar
#         sums to 100%), pooled over the study period.
#
#   Counts come from the analysis-ready age-stratified municipality-month panel
#   (the same notification counts feeding the age-stratified model). Age is
#   year of diagnosis minus birth year (ANO_NASC); implausible ages (< 0 or
#   > 120) are treated as missing, so each bar's denominator is notifications
#   with a valid recorded age. Biome is assigned at the municipality level.
#
# Inputs:
#   Pinned to the GFED4.1s primary-exposure age-stratified panel (this is a
#   descriptive figure for the primary analytic sample, like Table 1). The
#   PM25_SOURCE env var is set to "GFED_fire" before init.R, matching
#   Table1_descriptive_by_biome.R and the age-stratified panel build.
# Outputs (OUTPUT_DIR; default {FIGURES}/manuscript/Supplementary/
#          FigS_age_distribution_by_biome/):
#   FigS_age_distribution_by_biome.pdf
#   FigS_age_distribution_by_biome.png
#   FigS_age_distribution_by_biome_composition.csv
#   FigS_age_distribution_by_biome_caption.txt          (results-free)
#   FigS_age_distribution_by_biome_accompanying_text.txt (w/ numbers)
# ============================================================================ #

# Pin to the GFED4.1s primary-exposure panel. init.R otherwise defaults
# PM25_SOURCE to "wildfire", for which no age-stratified panel exists; set the
# env var BEFORE sourcing so config.R resolves the GFED_fire panel paths
# (matches Table1_descriptive_by_biome.R and the age-stratified panel build).
Sys.setenv(PM25_SOURCE = "GFED_fire")

source(here::here("00_config/init.R"))
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

# ==============================================================================
# CONFIGURATION
# ==============================================================================

PM25_SOURCE <- Sys.getenv("PM25_SOURCE", unset = "GFED_fire")
if (!exists("OUTPUT_DIR")) {
  OUTPUT_DIR <- file.path(FIGURES, "manuscript", "Supplementary",
                          "FigS_age_distribution_by_biome")
}
BASE_NAME <- "FigS_age_distribution_by_biome"
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

PANEL_FILE <- file.path(
  DATA_PROCESSED, "panel_regression_data",
  sprintf("brazil_tb_pm25_%s_collapsed_age_stratified_analysis_data.rds",
          PM25_SOURCE)
)
BIOME_LOOKUP <- file.path(DATA_PROCESSED, "biomes",
                          "municipality_biome_lookup.rds")

ANALYSIS_YEARS <- 2003:2023
STUDY_PERIOD   <- "Jan 1, 2003 - Dec 31, 2023"
BIOME_ORDER    <- c("Amazônia", "Cerrado", "Caatinga",
                    "Mata Atlântica", "Pampa", "Pantanal")

# Age groups: keys match the panel's case columns; labels/colours match the
# companion effect-modification figure (Okabe-Ito) for visual consistency.
AGE_CASE_COLS <- c("cases_pediatric_0_14",
                   "cases_working_age_15_59",
                   "cases_elderly_60_plus")
AGE_LABELS <- c(cases_pediatric_0_14    = "Pediatric (0-14)",
                cases_working_age_15_59 = "Working-age (15-59)",
                cases_elderly_60_plus   = "Elderly (60+)")
AGE_LEVELS <- unname(AGE_LABELS)
AGE_COLORS <- c("Pediatric (0-14)"    = "#E69F00",
                "Working-age (15-59)" = "#0072B2",
                "Elderly (60+)"       = "#D55E00")


# ==============================================================================
# LOAD DATA (large panel: keep only the columns we need, then drop the rest)
# ==============================================================================

message("Reading age-stratified panel (large file): ", PANEL_FILE)
panel <- readRDS(PANEL_FILE)
keep  <- c("code_municip", "date_month", "total_cases", AGE_CASE_COLS)
missing_cols <- setdiff(keep, names(panel))
if (length(missing_cols) > 0) {
  stop("Age-stratified panel missing columns: ",
       paste(missing_cols, collapse = ", "))
}
panel <- dplyr::select(panel, dplyr::all_of(keep))
gc()

panel <- panel %>%
  mutate(code_municip = as.numeric(code_municip),
         year = as.integer(format(date_month, "%Y"))) %>%
  filter(year %in% ANALYSIS_YEARS)

biome_lookup <- readRDS(BIOME_LOOKUP) %>%
  mutate(code_municip = as.numeric(code_municip)) %>%
  distinct(code_municip, biome)


# ==============================================================================
# COMPOSITION TABLES (denominator = notifications with valid recorded age)
# ==============================================================================

# Helper: long age-composition (shares sum to 100% within each grouping unit;
# group_cols = NULL collapses to a single national total).
to_long_composition <- function(df, group_cols = NULL) {
  if (!is.null(group_cols)) df <- group_by(df, across(all_of(group_cols)))
  summ <- summarise(df, across(all_of(AGE_CASE_COLS), ~ sum(.x, na.rm = TRUE)),
                    .groups = "drop")
  long <- pivot_longer(summ, all_of(AGE_CASE_COLS),
                       names_to = "age_col", values_to = "cases")
  if (!is.null(group_cols)) {
    long <- group_by(long, across(all_of(group_cols)))
  }
  long %>%
    mutate(pct = 100 * cases / sum(cases)) %>%
    ungroup() %>%
    mutate(age_group = factor(AGE_LABELS[age_col], levels = AGE_LEVELS))
}

# National overall split + share of notifications with a valid age.
nat_overall <- to_long_composition(panel)
age_known_total <- sum(nat_overall$cases)
total_cases_all <- sum(panel$total_cases, na.rm = TRUE)
pct_known_age   <- 100 * age_known_total / total_cases_all

# National by year (panel A).
nat_year <- to_long_composition(panel, "year")

# By biome (panel B); municipalities with no biome match are dropped here only.
panel_biome     <- left_join(panel, biome_lookup, by = "code_municip")
n_rows_no_biome <- sum(is.na(panel_biome$biome))
cases_no_biome  <- sum(
  as.matrix(panel_biome[is.na(panel_biome$biome), AGE_CASE_COLS]),
  na.rm = TRUE
)
message(sprintf("Dropped %s muni-months (%s age-known cases) with no biome.",
                format(n_rows_no_biome, big.mark = ","),
                format(round(cases_no_biome), big.mark = ",")))

biome_long <- panel_biome %>%
  filter(!is.na(biome)) %>%
  to_long_composition("biome") %>%
  mutate(biome = factor(biome, levels = rev(BIOME_ORDER)))  # Amazonia at top


# ==============================================================================
# SHARED THEME (project style: white bg, no grid, black panel border, plain)
# ==============================================================================
theme_fig <- theme_template() +
  theme(
    panel.background  = element_rect(fill = "white", color = NA),
    plot.background   = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid        = element_blank(),
    panel.border      = element_rect(fill = NA, color = "black", linewidth = 0.5),
    axis.line         = element_blank(),
    axis.title        = element_text(size = 13, face = "plain"),
    axis.text         = element_text(size = 12, face = "plain"),
    legend.title      = element_blank(),
    legend.text       = element_text(size = 11)
  )


# ==============================================================================
# PANEL A: NATIONAL COMPOSITION BY YEAR (stacked shares)
# ==============================================================================

pA <- ggplot(nat_year, aes(x = year, y = pct / 100, fill = age_group)) +
  geom_col(width = 0.85, color = "white", linewidth = 0.15) +
  scale_fill_manual(values = AGE_COLORS, breaks = AGE_LEVELS) +
  scale_y_continuous(labels = scales::percent,
                     expand = expansion(mult = c(0, 0))) +
  scale_x_continuous(breaks = seq(min(ANALYSIS_YEARS), max(ANALYSIS_YEARS),
                                  by = 3)) +
  labs(x = "Year of diagnosis", y = "Proportion of TB notifications") +
  theme_fig


# ==============================================================================
# PANEL B: COMPOSITION BY BIOME (horizontal stacked shares with % labels)
# ==============================================================================

pB <- ggplot(biome_long, aes(x = pct / 100, y = biome, fill = age_group)) +
  geom_col(width = 0.78, color = "white", linewidth = 0.15) +
  geom_text(aes(label = ifelse(pct >= 5, sprintf("%.0f%%", pct), "")),
            position = position_stack(vjust = 0.5),
            color = "white", size = 3.4, fontface = "plain") +
  scale_fill_manual(values = AGE_COLORS, breaks = AGE_LEVELS) +
  scale_x_continuous(labels = scales::percent,
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "Proportion of TB notifications", y = NULL) +
  theme_fig


# ==============================================================================
# COMPOSE + SAVE (plain non-bold panel tags; no in-plot titles)
# ==============================================================================

composite <- (pA / pB) +
  plot_layout(heights = c(1, 0.9), guides = "collect") +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.background = element_rect(fill = "white", color = NA))
  ) &
  theme(
    plot.tag        = element_text(face = "plain", size = 14),
    legend.position = "bottom"
  )

pdf_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, ".pdf"))
png_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, ".png"))
ggsave(pdf_path, composite, width = 9.5, height = 8, device = cairo_pdf,
       bg = "white")
ggsave(png_path, composite, width = 9.5, height = 8, dpi = 300, bg = "white")
message("Saved figure: ", pdf_path)


# ==============================================================================
# COMPOSITION CSV (national overall + per-biome; counts and shares)
# ==============================================================================

csv_df <- bind_rows(
  nat_overall %>% transmute(scope = "National", age_group,
                            n_cases = cases, pct),
  biome_long %>% transmute(scope = as.character(biome), age_group,
                           n_cases = cases, pct)
) %>%
  mutate(
    scope     = factor(scope, levels = c("National", BIOME_ORDER)),
    age_group = factor(age_group, levels = AGE_LEVELS)
  ) %>%
  arrange(scope, age_group) %>%
  mutate(scope = as.character(scope), pct = round(pct, 2))

csv_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, "_composition.csv"))
write.csv(csv_df, csv_path, row.names = FALSE)
message("Saved composition table: ", csv_path)


# ==============================================================================
# RESULTS-FREE CAPTION
# ==============================================================================

caption <- c(
  paste0(
    "Figure S. Age distribution of tuberculosis notifications in Brazil, ",
    "nationally and by biome. Bars show the proportion of TB notifications falling ",
    "in each of three age groups -- Pediatric (0-14), Working-age (15-59) and ",
    "Elderly (60+) -- among notifications with a valid recorded age. Counts ",
    "are from the analysis-ready age-stratified municipality-month panel ",
    "(GFED4.1s primary-exposure sample), the same notification counts used in ",
    "the age effect-modification analysis; age is year of diagnosis minus ",
    "birth year, with implausible ages (< 0 or > 120 years) set to missing. ",
    "Period: ", STUDY_PERIOD, "."
  ),
  "",
  paste0(
    "(A) National age composition by year of diagnosis; each yearly bar sums ",
    "to 100% of age-known notifications. (B) Age composition within each of ",
    "Brazil's six biomes, pooled over the study period; municipalities that ",
    "could not be assigned to a biome are excluded from this panel. Within ",
    "each biome bar the segment labels give the rounded percentage of ",
    "notifications in that age group (labels below 5% are suppressed). Colours ",
    "denote age group throughout (A-B)."
  )
)
caption_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, "_caption.txt"))
writeLines(caption, caption_path)
message("Saved caption: ", caption_path)


# ==============================================================================
# ACCOMPANYING TEXT (descriptive + injected-number interpretation; unbroken
# lines for clean docx paste). Mirrors the effect-modification FigS sibling.
# ==============================================================================

fmt_pct <- function(x) sprintf("%.1f%%", x)
fmt_n   <- function(x) format(round(x), big.mark = ",")
get_pct <- function(df, grp) df$pct[df$age_group == grp][1]

nat_ped <- get_pct(nat_overall, "Pediatric (0-14)")
nat_wrk <- get_pct(nat_overall, "Working-age (15-59)")
nat_eld <- get_pct(nat_overall, "Elderly (60+)")

eld_b  <- biome_long[biome_long$age_group == "Elderly (60+)", ]
eld_hi <- eld_b[which.max(eld_b$pct), ]
eld_lo <- eld_b[which.min(eld_b$pct), ]
ped_b  <- biome_long[biome_long$age_group == "Pediatric (0-14)", ]
ped_hi <- ped_b[which.max(ped_b$pct), ]
ped_lo <- ped_b[which.min(ped_b$pct), ]

acc <- c(
  paste0(
    "Supplementary descriptive analysis: age distribution of tuberculosis ",
    "notifications. To contextualise the age effect-modification analysis, we ",
    "summarised how TB notifications are distributed across the three age ",
    "groups used in that analysis (Pediatric 0-14, Working-age 15-59, Elderly ",
    "60+), both nationally and within each of Brazil's six biomes. Counts are ",
    "taken directly from the analysis-ready age-stratified municipality-month ",
    "panel -- the same notification counts that feed the age-stratified model ",
    "-- with age computed as year of diagnosis minus birth year (ANO_NASC) and ",
    "implausible ages (< 0 or > 120 years) treated as missing. Notifications ",
    "with missing or implausible age are excluded from the age-specific counts, ",
    "so each bar's denominator is notifications with a valid recorded age, and ",
    "municipalities that could not be matched to a biome are excluded from ",
    "panel (B) only. Biome is assigned at the municipality level. Period: ",
    STUDY_PERIOD, "."
  ),
  "",
  paste0(
    "Valid age was recorded for ", fmt_pct(pct_known_age), " of the ",
    fmt_n(total_cases_all), " notifications in the analytic sample (",
    fmt_n(age_known_total), " age-known notifications). Nationally, working-age ",
    "adults (15-59) accounted for the majority of these notifications (",
    fmt_pct(nat_wrk), "), with the elderly (60+) contributing ",
    fmt_pct(nat_eld), " and children (0-14) ", fmt_pct(nat_ped),
    "; this composition was broadly stable across the study period (Figure S, ",
    "panel A). Across biomes (panel B) the distribution shifted only modestly: ",
    "the elderly share ranged from ", fmt_pct(eld_lo$pct), " in ",
    as.character(eld_lo$biome), " to ", fmt_pct(eld_hi$pct), " in ",
    as.character(eld_hi$biome), ", while the pediatric share was highest in ",
    as.character(ped_hi$biome), " (", fmt_pct(ped_hi$pct), ") and lowest in ",
    as.character(ped_lo$biome), " (", fmt_pct(ped_lo$pct), ")."
  ),
  "",
  paste0(
    "This descriptive picture frames the effect-modification result: although ",
    "working-age adults dominate the absolute notification burden, the ",
    "wildfire-PM2.5 -> TB association is concentrated in the elderly -- the ",
    "group carrying the largest reservoir of remotely acquired latent ",
    "infection (see the companion age effect-modification figure). The relative ",
    "stability of the age composition over time and the modest between-biome ",
    "variation indicate that the age patterning of the effect is not an ",
    "artefact of a few biomes or years dominating the age-specific counts."
  )
)
acc_path <- file.path(OUTPUT_DIR, paste0(BASE_NAME, "_accompanying_text.txt"))
writeLines(acc, acc_path)
message("Saved accompanying text: ", acc_path)


cat("\n==============================================================\n")
cat("DONE:", BASE_NAME, "\n")
cat("Panel file:", basename(PANEL_FILE), "\n")
cat("Outputs   :", OUTPUT_DIR, "\n")
cat("==============================================================\n")
