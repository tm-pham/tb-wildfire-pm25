# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-10-26
# Title: Fig S + Table S - biome ecology, fire regime and exposure context
# ---------------------------------------------------------------------------- #
# Description:
#   Reviewer request: describe the ecology of the six biomes, the land types
#   that burn, and the rationale for the a priori effect-modification strata
#   (Amazônia | Cerrado + Caatinga | Mata Atlântica + Pampa | Pantanal).
#
#   Supplement figure (4 panels, no in-plot titles, plain tags):
#     (A) Burned area by land-cover class, % of each biome's burned area,
#         with mean annual burned area as % of biome area (direct label).
#     (B) Seasonality: monthly share of LOCAL burned area (bars) vs monthly
#         share of high-exposure days (line), faceted by biome. A mismatch
#         means the smoke is transported from fires burning elsewhere.
#     (C) Share of exposed municipality-months (>= 1 day > 25 µg/m³) with no
#         fire detected in the municipality, and none in the municipality or
#         any neighbouring municipality.
#     (D) Within-municipality SD of annual high-exposure days (the variation
#         that identifies the effect after municipality FEs), with % of
#         municipalities never exposed.
#
#   Supplement table (biomes as columns, matching Table 1): qualitative
#   ecology / fire-regime rows (Pivello et al. 2021) + the quantitative
#   fire-activity and exposure summaries behind the figure.
#
#   Exposure = GFED4.1s wildfire-related PM2.5 days > 25 µg/m³ per
#   municipality-month (fire_pm25_monthly_municipality.rds, fire_exceed_25 -
#   the Fig 2B / Fig 4 source). Fire activity = Global Fire Atlas
#   (04_extract_muni_gfa_fire_activity.R): whole fire size attributed to the
#   ignition municipality and start month; MODIS land cover at ignition;
#   fires < ~0.21 km² (one MODIS pixel) undetected, so small agricultural
#   burns - and hence "local fire" in panel C - are under-counted.
#   Summaries cover all municipalities in the biome lookup (not only the
#   analytic cohort of Table 1).
#
# Outputs (OUTPUT_DIR; default FIGURES/manuscript/Supplementary/FigS_biome_fire_regime):
#   FigS_biome_fire_regime_context.{pdf,png}
#   FigS_biome_fire_regime_context_{landcover,seasonality,local_fire,within_sd}.csv
#   FigS_biome_fire_regime_context_caption.txt            (results-free)
#   FigS_biome_fire_regime_context_accompanying_text.txt  (with numbers)
#   TABLES/manuscript/TableS_biome_ecology/TableS_biome_ecology_fire_regime.{csv,docx}
# ============================================================================ #

source(here::here("00_config/init.R"))

library(patchwork)
suppressPackageStartupMessages({
    library(data.table)
    library(sf)
})

# ==============================================================================
# 0. CONFIG
# ==============================================================================
YEAR_START   <- 2003
YEAR_END     <- 2023
N_YEARS      <- YEAR_END - YEAR_START + 1
STUDY_PERIOD <- "Jan 1, 2003 - Dec 31, 2023"
THRESHOLD    <- 25
NEIGHBOUR_DIST_M <- 250   # buffer so neighbours still touch across slivers in the simplified geometry

if (!exists("OUTPUT_DIR")) OUTPUT_DIR <- file.path(FIGURES, "manuscript",
                                                  "Supplementary",
                                                  "FigS_biome_fire_regime")
TABLE_DIR <- file.path(TABLES, "manuscript", "TableS_biome_ecology")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR,  recursive = TRUE, showWarnings = FALSE)

# A priori effect-modification strata (manuscript Methods).
STRATUM <- c("Amazônia"       = "Amazônia",
             "Cerrado"        = "Cerrado + Caatinga",
             "Caatinga"       = "Cerrado + Caatinga",
             "Mata Atlântica" = "Mata Atlântica + Pampa",
             "Pampa"          = "Mata Atlântica + Pampa",
             "Pantanal"       = "Pantanal")

# Land-cover classes (GFA / MODIS IGBP groups). Categorical colours validated
# with the dataviz validator (light surface: lightness, chroma, CVD pass);
# "Other" is a neutral fold for the < 3% remainder.
LC_LEVELS <- c("forest", "savanna_grass", "cropland", "other")
LC_LABELS <- c(forest        = "Forest",
               savanna_grass = "Savanna, grassland, shrubland",
               cropland      = "Cropland",
               other         = "Other")
LC_COLORS <- c(forest = "#2E7D32", savanna_grass = "#D4A537",
               cropland = "#7A5BA6", other = "#A6A6A6")

MONTH_ABB <- substr(month.abb, 1, 1)

# Qualitative ecology and fire regime. Fire-sensitive vs fire-dependent
# follows Pivello et al. 2021, Perspect Ecol Conserv 19:233-255,
# https://doi.org/10.1016/j.pecon.2021.06.005; biome delimitation IBGE 2019.
ECOLOGY <- data.table(
    biome = BIOME_LEVELS,
    vegetation = c(
        "Humid tropical evergreen forest",
        "Tropical savanna mosaic (grassland, shrub savanna, woodland)",
        "Seasonally dry tropical forest and thorn scrub",
        "Tropical and subtropical moist forest; highly fragmented, largely converted to farmland and cities",
        "Subtropical grassland",
        "Seasonally flooded wetland; mosaic of grassland, savanna and forest"),
    climate = c(
        "Humid equatorial; dry season Jun-Oct in the south and east",
        "Seasonal tropical; 5-6 month dry season (May-Sep)",
        "Semi-arid; low, irregular rainfall and a long dry season",
        "Humid tropical to subtropical; weak dry season inland",
        "Humid subtropical; rainfall year-round",
        "Tropical wet-dry; annual flood pulse, dry season Jul-Oct"),
    fire_regime = c(
        "Fire-sensitive; human-ignited fires for deforestation and pasture maintenance, escaped understorey fires in drought years",
        "Fire-dependent; natural lightning fires, now dominated by dry-season burning for pasture renewal and land clearing",
        "Fire-sensitive; small-scale slash-and-burn agriculture and pasture burning",
        "Fire-sensitive; mainly agricultural burning (pasture, sugarcane pre-harvest burning)",
        "Fire-dependent grassland; pasture-management burning",
        "Fire-dependent grassland; pasture burning, extreme fire years under drought (e.g. 2019-2020)"))

# ==============================================================================
# 1. LOAD INPUTS
# ==============================================================================
biome_lookup <- as.data.table(readRDS(file.path(
    DATA_PROCESSED, "biomes", "municipality_biome_lookup.rds")))
biome_lookup[, code_municip := as.integer(code_municip)]

gfa <- as.data.table(readRDS(file.path(
    DATA_PROCESSED, "fire_activity", "gfa_fire_municip_monthly.rds")))
gfa <- gfa[year(date_month) %between% c(YEAR_START, YEAR_END)]
gfa <- merge(gfa, biome_lookup, by = "code_municip")

exposure <- as.data.table(readRDS(file.path(
    DATA_PROCESSED, "GFED_pm25", "fire_pm25_monthly_municipality.rds")))
exposure <- exposure[year %between% c(YEAR_START, YEAR_END)]
exposure[, `:=`(code_municip = as.integer(code_muni %/% 10),   # 7 -> 6 digit
                date_month   = as.Date(sprintf("%d-%02d-01", year, month)),
                exceed_days  = as.numeric(get(paste0("fire_exceed_", THRESHOLD))))]
exposure <- merge(exposure[, .(code_municip, year, month, date_month, exceed_days)],
                  biome_lookup, by = "code_municip")

set_biome_factor <- function(dt) dt[, biome := factor(biome, levels = BIOME_LEVELS)]
set_biome_factor(gfa)
set_biome_factor(exposure)

# ==============================================================================
# 2. SUMMARIES
# ==============================================================================

# ---- 2a. Burned area by land cover + annual burned fraction ----
muni_area <- unique(gfa[, .(code_municip, biome, muni_area_km2)])
landcover <- gfa[, .(burned_km2 = sum(burned_km2),
                     forest        = sum(burned_km2_forest),
                     savanna_grass = sum(burned_km2_savanna_grass),
                     cropland      = sum(burned_km2_cropland),
                     other         = sum(burned_km2_other)), by = biome]
landcover <- merge(landcover, muni_area[, .(biome_area_km2 = sum(muni_area_km2)), by = biome],
                   by = "biome")
landcover[, burned_pct_area_per_year := 100 * burned_km2 / N_YEARS / biome_area_km2]
landcover_long <- melt(landcover, id.vars = "biome", measure.vars = LC_LEVELS,
                       variable.name = "lc", value.name = "lc_km2")
landcover_long[, share := 100 * lc_km2 / sum(lc_km2), by = biome]
landcover_long[, lc := factor(lc, levels = LC_LEVELS)]

# ---- 2b. Seasonality: monthly share of burned area vs high-exposure days ----
season_fire <- gfa[, .(value = sum(burned_km2)), by = .(biome, month = month(date_month))]
season_fire[, `:=`(share = 100 * value / sum(value), series = "fire"), by = biome]
season_exp <- exposure[, .(value = sum(exceed_days)), by = .(biome, month)]
season_exp[, `:=`(share = 100 * value / sum(value), series = "exposure"), by = biome]
seasonality <- rbind(season_fire, season_exp)

# Contiguous (circular) 3-month window holding the largest share, e.g.
# "Aug-Oct (78%)".
peak_window <- function(month, share) {
    s <- share[order(month)]
    win <- sapply(1:12, function(m) sum(s[((m - 1):(m + 1)) %% 12 + 1]))   # months m..m+2
    m0  <- which.max(win)
    list(window = sprintf("%s-%s", month.abb[m0], month.abb[(m0 + 1) %% 12 + 1]),
         share  = win[m0])
}
peak_tbl <- seasonality[, peak_window(month, share), by = .(biome, series)]
peak_tbl[, peak := sprintf("%s (%.0f%%)", window, share)]

# ---- 2c. Local vs transported: exposed muni-months with no detected fire ----
muni_sf <- readRDS(file.path(DATA_PROCESSED, "georeference", "geobr_cache",
                             "municipality_2020_simplified.rds"))
muni_sf <- st_make_valid(st_transform(muni_sf, 5880))
muni_sf$code_municip <- as.integer(muni_sf$code_muni %/% 10)
nb <- st_intersects(st_buffer(muni_sf, NEIGHBOUR_DIST_M), muni_sf)   # indexed; within_distance is very slow
edges <- data.table(
    code_municip = rep(muni_sf$code_municip, lengths(nb)),
    code_nb      = muni_sf$code_municip[unlist(nb)])   # includes self

exposed <- exposure[exceed_days > 0, .(code_municip, biome, date_month, exceed_days)]
exposed <- merge(exposed, gfa[, .(code_municip, date_month, n_fires)],
                 by = c("code_municip", "date_month"), all.x = TRUE)
nb_fires <- merge(edges[code_municip %in% exposed$code_municip],
                  unique(exposed[, .(code_municip, date_month)]),
                  by = "code_municip", allow.cartesian = TRUE)
nb_fires <- merge(nb_fires, gfa[, .(code_nb = code_municip, date_month, n_fires)],
                  by = c("code_nb", "date_month"), all.x = TRUE)
nb_fires <- nb_fires[, .(n_fires_nb = sum(n_fires, na.rm = TRUE)),
                     by = .(code_municip, date_month)]
exposed <- merge(exposed, nb_fires, by = c("code_municip", "date_month"), all.x = TRUE)
stopifnot(!anyNA(exposed$n_fires), !anyNA(exposed$n_fires_nb))

local_fire <- exposed[, .(
    n_exposed_months     = .N,
    pct_no_fire_muni     = 100 * mean(n_fires == 0),
    pct_no_fire_muni_nb  = 100 * mean(n_fires_nb == 0),
    pct_days_no_fire_muni = 100 * sum(exceed_days[n_fires == 0]) / sum(exceed_days)
), by = biome][order(biome)]
local_fire_national <- exposed[, .(pct_no_fire_muni = 100 * mean(n_fires == 0),
                                   pct_no_fire_muni_nb = 100 * mean(n_fires_nb == 0))]

# ---- 2d. Exposure distribution and within-municipality variation ----
annual <- exposure[, .(days = sum(exceed_days)), by = .(biome, code_municip, year)]
within_muni <- annual[, .(sd_within = sd(days), mean_days = mean(days)),
                      by = .(biome, code_municip)]
exposure_summary <- merge(
    annual[, .(pct_muni_years_exposed = 100 * mean(days > 0),
               mean_days = mean(days),
               p90_days  = quantile(days, 0.9, names = FALSE)), by = biome],
    within_muni[, .(n_muni = .N,
                    pct_never_exposed = 100 * mean(mean_days == 0),
                    sd_med = median(sd_within),
                    sd_q25 = quantile(sd_within, 0.25, names = FALSE),
                    sd_q75 = quantile(sd_within, 0.75, names = FALSE)), by = biome],
    by = "biome")[order(biome)]

# ==============================================================================
# 3. PLOTS
# ==============================================================================
theme_fig <- theme_project(base_size = 15) +
    theme(legend.position = "top",
          legend.title    = element_blank(),
          legend.key.size = unit(0.4, "cm"),
          strip.text      = element_text(size = 14),
          plot.margin     = margin(t = 4, r = 8, b = 6, l = 6))

biome_rev <- rev(BIOME_LEVELS)   # first biome on top in horizontal bars
wrap_biome <- function(x) sub("Mata Atlântica", "Mata\nAtlântica", x, fixed = TRUE)

# ---- A: burned area by land cover ----
lc_plot <- copy(landcover_long)[, biome := factor(biome, levels = biome_rev)]
p_landcover <- ggplot(lc_plot, aes(x = share, y = biome, fill = lc)) +
    geom_col(width = 0.7, colour = "white", linewidth = 0.4,
             position = position_stack(reverse = TRUE)) +
    geom_text(data = lc_plot[share >= 8],
              aes(label = sprintf("%.0f", share)),
              position = position_stack(vjust = 0.5, reverse = TRUE),
              size = 4.3, colour = "gray10") +
    geom_text(data = landcover[, .(biome = factor(biome, levels = biome_rev),
                                   lab = sprintf("%.1f%%/yr", burned_pct_area_per_year))],
              aes(x = 102, y = biome, label = lab), inherit.aes = FALSE,
              hjust = 0, size = 4.3, colour = "gray25") +
    scale_fill_manual(values = LC_COLORS, labels = LC_LABELS) +
    scale_x_continuous(breaks = seq(0, 100, 25), limits = c(0, 118),
                       expand = expansion(mult = 0)) +
    labs(x = "Proportion of burned area (%)", y = NULL) +
    guides(fill = guide_legend(nrow = 2)) +
    theme_fig

# ---- B: seasonality, local burning vs high-exposure days ----
SERIES_LABELS <- c(fire     = "Local burned area",
                   exposure = "High-exposure days")
p_season <- ggplot(mapping = aes(x = month, y = share)) +
    geom_col(data = seasonality[series == "fire"], aes(fill = series),
             width = 0.75) +
    geom_line(data = seasonality[series == "exposure"], aes(colour = series),
              linewidth = 0.7) +
    geom_point(data = seasonality[series == "exposure"], aes(colour = series),
               size = 1.2) +
    facet_wrap(~ biome, nrow = 2) +
    scale_fill_manual(values = c(fire = "gray75"), labels = SERIES_LABELS) +
    scale_colour_manual(values = c(exposure = "gray10"), labels = SERIES_LABELS) +
    scale_x_continuous(breaks = 1:12, labels = MONTH_ABB,
                       expand = expansion(add = 0.4)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Calendar month",
         y = "Proportion of biome total, pooled\nover 2003-2023 (%)") +
    theme_fig +
    theme(axis.text.x = element_text(size = 9.5))

# ---- C: exposed municipality-months without local fire ----
lf_long <- melt(local_fire, id.vars = c("biome", "n_exposed_months"),
                measure.vars = c("pct_no_fire_muni", "pct_no_fire_muni_nb"),
                variable.name = "scope", value.name = "pct")
SCOPE_LABELS <- c(pct_no_fire_muni    = "No fire in the municipality",
                  pct_no_fire_muni_nb = "No fire in the municipality or its neighbours")
x_labels <- local_fire[, setNames(
    sprintf("%s\n(n = %s)", wrap_biome(biome), prettyNum(n_exposed_months, big.mark = ",")),
    biome)]
p_local <- ggplot(lf_long, aes(x = biome, y = pct, fill = scope)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    geom_text(aes(label = sprintf("%.0f", pct)),
              position = position_dodge(width = 0.8), vjust = -0.4,
              size = 4.1, colour = "gray20") +
    scale_fill_manual(values = c(pct_no_fire_muni = "gray35",
                                 pct_no_fire_muni_nb = "gray75"),
                      labels = SCOPE_LABELS) +
    scale_x_discrete(labels = x_labels) +
    scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 25),
                       expand = expansion(mult = 0)) +
    labs(x = NULL, y = "Exposed municipality-months\nwithout detected fire (%)") +
    guides(fill = guide_legend(nrow = 2)) +
    theme_fig +
    theme(axis.text.x = element_text(size = 11.5))

# ---- D: within-municipality variation in annual high-exposure days ----
set.seed(42)
p_within <- ggplot(within_muni, aes(x = biome, y = sd_within)) +
    geom_jitter(width = 0.2, height = 0, size = 0.5, alpha = 0.25,
                colour = "gray45") +
    geom_boxplot(fill = NA, width = 0.55, outlier.shape = NA, linewidth = 0.6,
                 colour = "gray10") +
    geom_text(data = exposure_summary,
              aes(x = biome, y = max(within_muni$sd_within) * 1.08,
                  label = sprintf("%.0f%%", pct_never_exposed)),
              size = 4.3, colour = "gray20") +
    scale_x_discrete(labels = wrap_biome) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.06))) +
    labs(x = NULL,
         y = "Within-municipality SD of\nannual high-exposure days") +
    theme_fig +
    theme(axis.text.x = element_text(size = 11.5))

# ==============================================================================
# 4. COMPOSE + SAVE (plain non-bold panel tags; no in-plot titles)
# ==============================================================================
composite <- (p_landcover | p_season) / (p_local | p_within) +
    plot_layout(heights = c(1, 1)) +
    plot_annotation(
        tag_levels = "A",
        theme = theme(plot.tag        = element_text(face = "plain", size = 18),
                      plot.background = element_rect(fill = "white", color = NA)))

pdf_path <- file.path(OUTPUT_DIR, "FigS_biome_fire_regime_context.pdf")
png_path <- file.path(OUTPUT_DIR, "FigS_biome_fire_regime_context.png")
ggsave(pdf_path, composite, width = 14, height = 9.5, device = cairo_pdf, bg = "white")
ggsave(png_path, composite, width = 14, height = 9.5, dpi = 300, bg = "white")

csv_out <- function(x, suffix) fwrite(x, file.path(
    OUTPUT_DIR, sprintf("FigS_biome_fire_regime_context_%s.csv", suffix)))
csv_out(merge(landcover_long[, .(biome, lc, lc_km2, share)],
              landcover[, .(biome, burned_pct_area_per_year)], by = "biome"),
        "landcover")
csv_out(seasonality, "seasonality")
csv_out(local_fire, "local_fire")
csv_out(merge(exposure_summary, within_muni[, .(n = .N), by = biome], by = "biome"),
        "within_sd")

# ==============================================================================
# 5. SUPPLEMENTARY TABLE (biomes as columns, as Table 1)
# ==============================================================================
fmt_pct <- function(x, d = 0) sprintf(paste0("%.", d, "f"), x)
lc_wide <- dcast(landcover_long, biome ~ lc, value.var = "share")
peaks   <- dcast(peak_tbl, biome ~ series, value.var = "peak")

tab <- Reduce(function(a, b) merge(a, b, by = "biome"),
              list(ECOLOGY, landcover[, .(biome, burned_pct_area_per_year)],
                   lc_wide, peaks, exposure_summary, local_fire))
tab[, biome := factor(biome, levels = BIOME_LEVELS)]
setorder(tab, biome)

row_defs <- list(
    list("Effect-modification stratum (a priori)", unname(STRATUM[as.character(tab$biome)])),
    list("Municipalities, n",                        format(tab$n_muni, big.mark = ",")),
    list("Ecology and fire regime", NULL),
    list("Dominant vegetation",                      tab$vegetation),
    list("Climate and dry season",                   tab$climate),
    list("Fire regime and main fire uses",           tab$fire_regime),
    list("Fire activity (Global Fire Atlas)", NULL),
    list("Burned area per year, % of biome area",    fmt_pct(tab$burned_pct_area_per_year, 1)),
    list("Burned area in forest, %",                 fmt_pct(tab$forest)),
    list("Burned area in savanna, grassland or shrubland, %", fmt_pct(tab$savanna_grass)),
    list("Burned area in cropland, %",               fmt_pct(tab$cropland)),
    list("Peak 3-month burning window (proportion of annual burned area)", tab$fire),
    list(sprintf("Wildfire-related PM2.5 exposure (GFED4.1s, days > %d µg/m³)", THRESHOLD), NULL),
    list("Municipality-years with >= 1 high-exposure day, %", fmt_pct(tab$pct_muni_years_exposed)),
    list("Municipalities never exposed, %",          fmt_pct(tab$pct_never_exposed)),
    list("High-exposure days per municipality-year, mean (90th percentile)",
         sprintf("%.1f (%.0f)", tab$mean_days, tab$p90_days)),
    list("Within-municipality SD of annual high-exposure days, median (IQR)",
         sprintf("%.1f (%.1f-%.1f)", tab$sd_med, tab$sd_q25, tab$sd_q75)),
    list("Peak 3-month exposure window (proportion of annual high-exposure days)", tab$exposure),
    list("Exposed municipality-months, n",           format(tab$n_exposed_months, big.mark = ",")),
    list("Exposed municipality-months without fire detected in the municipality, %",
         fmt_pct(tab$pct_no_fire_muni)),
    list("... nor in any neighbouring municipality, %", fmt_pct(tab$pct_no_fire_muni_nb)))

biome_cols <- as.character(tab$biome)
table_s <- rbindlist(lapply(row_defs, function(r) {
    vals <- if (is.null(r[[2]])) rep("", length(biome_cols)) else as.character(r[[2]])
    as.data.table(c(list(metric = r[[1]]), as.list(setNames(vals, biome_cols))))
}))
fwrite(table_s, file.path(TABLE_DIR, "TableS_biome_ecology_fire_regime.csv"))

header_rows <- which(rowSums(table_s[, ..biome_cols] == "") == length(biome_cols))
ft <- flextable::flextable(table_s) |>
    flextable::set_header_labels(metric = "") |>
    flextable::bold(i = header_rows, j = 1, part = "body") |>
    flextable::bold(part = "header") |>
    flextable::align(j = 1, align = "left", part = "all") |>
    flextable::align(j = -1, align = "left", part = "all") |>
    flextable::valign(valign = "top", part = "body") |>
    flextable::padding(padding.top = 2, padding.bottom = 2, part = "all") |>
    flextable::fontsize(size = 8, part = "all") |>
    flextable::font(fontname = "Times New Roman", part = "all") |>
    flextable::border_remove() |>
    flextable::hline_top(border = officer::fp_border(width = 1.2), part = "header") |>
    flextable::hline_bottom(border = officer::fp_border(width = 1.2), part = "header") |>
    flextable::hline_bottom(border = officer::fp_border(width = 1.2), part = "body") |>
    flextable::set_table_properties(layout = "fixed") |>
    flextable::width(j = 1, width = 2.4) |>
    flextable::width(j = seq(2, ncol(table_s)), width = 1.3)

table_title <- paste0("Table S. Ecological, fire-regime and wildfire-related PM2.5 ",
                      "exposure characteristics of Brazil's biomes, ", STUDY_PERIOD, ".")
table_caption <- paste0(
    "Municipalities are assigned to the IBGE biome with the largest area overlap. ",
    "Qualitative descriptions of vegetation, climate and fire regime summarise ",
    "Pivello et al. 2021 (https://doi.org/10.1016/j.pecon.2021.06.005); ",
    "fire-sensitive biomes are those in which fire is not part of the natural ",
    "ecosystem dynamics, fire-dependent biomes are those in which it is. ",
    "Fire activity is from the Global Fire Atlas (Andela et al. 2019, ",
    "https://doi.org/10.5194/essd-11-529-2019): each fire is assigned to the ",
    "municipality of its ignition point and the month it started, with its MODIS ",
    "land cover at ignition; fires smaller than one MODIS pixel (about 0.21 km²) ",
    "are not detected, so small agricultural burns are under-counted. Burned area ",
    "in other land-cover classes (urban, wetland, barren) is not shown and ",
    "accounts for the remainder. A high-exposure day is a day with municipality-level ",
    "wildfire-related PM2.5 (GFED4.1s; Hu et al. 2025, ",
    "https://doi.org/10.5194/essd-17-3741-2025) above ", THRESHOLD, " µg/m³. ",
    "The within-municipality standard deviation of annual high-exposure days ",
    "describes the year-to-year variation that identifies the exposure effect ",
    "after municipality fixed effects. Exposed municipality-months are those with ",
    "at least one high-exposure day; neighbouring municipalities are those sharing ",
    "a boundary. Summaries cover all municipalities assigned to each biome.")

landscape_section <- officer::prop_section(
    page_size    = officer::page_size(orient = "landscape"),
    page_margins = officer::page_mar(top = 0.4, bottom = 0.4, left = 0.4, right = 0.4,
                                     header = 0.1, footer = 0.1, gutter = 0))
title_fp   <- officer::fp_text(font.family = "Times New Roman", font.size = 11, bold = TRUE)
caption_fp <- officer::fp_text(font.family = "Times New Roman", font.size = 10)
doc <- officer::read_docx() |>
    officer::body_add_fpar(officer::fpar(officer::ftext(table_title, prop = title_fp))) |>
    officer::body_add_fpar(officer::fpar(officer::ftext(table_caption, prop = caption_fp))) |>
    flextable::body_add_flextable(value = ft) |>
    officer::body_set_default_section(landscape_section)
print(doc, target = file.path(TABLE_DIR, "TableS_biome_ecology_fire_regime.docx"))

# ==============================================================================
# 6. CAPTION (results-free) + ACCOMPANYING TEXT (with numbers)
# ==============================================================================
caption <- paste0(
    "Figure S. Fire regime and wildfire-related PM2.5 exposure by biome, Brazil, ",
    STUDY_PERIOD, ". ",
    "(A) Burned area by MODIS land-cover class at ignition, as a percentage of each ",
    "biome's total burned area (Global Fire Atlas); labels at right give the mean ",
    "annual burned area as a percentage of biome area. ",
    "(B) Seasonality of local burning and of exposure: bars show the proportion of each ",
    "biome's burned area by calendar month, and lines the proportion of its high-exposure ",
    "days (wildfire-related PM2.5 above ", THRESHOLD, " µg/m³, GFED4.1s) by calendar month; ",
    "both are pooled over all municipalities in the biome and all years of the study ",
    "period (each month's total divided by the biome's total over the period). ",
    "(C) Percentage of exposed municipality-months (at least one high-exposure day) in ",
    "which no fire was detected in the municipality (dark) or in the municipality or ",
    "any neighbouring municipality (light); n is the number of exposed ",
    "municipality-months. ",
    "(D) Within-municipality standard deviation of annual high-exposure days, the ",
    "year-to-year variation that identifies the exposure effect after municipality ",
    "fixed effects; each point is a municipality, boxes show the median and IQR, and ",
    "numbers above give the percentage of municipalities with no high-exposure day ",
    "over the study period. ",
    "Fires smaller than one MODIS pixel (about 0.21 km²) are not detected, so ",
    "local agricultural burning is under-counted in (A)-(C).")
writeLines(caption, file.path(OUTPUT_DIR, "FigS_biome_fire_regime_context_caption.txt"))

lc_get   <- function(b, col) landcover[biome == b][[col]]
lcl_get  <- function(b, lc_) landcover_long[biome == b & lc == lc_, share]
lf_get   <- function(b, col) local_fire[biome == b][[col]]
ex_get   <- function(b, col) exposure_summary[biome == b][[col]]
pk_get   <- function(b, s, col = "window") peak_tbl[biome == b & series == s][[col]]

accompanying <- c(
    sprintf(paste0(
        "Savanna, grassland and shrubland accounted for most burned area in Cerrado ",
        "(%.0f%%), Caatinga (%.0f%%), Pantanal (%.0f%%) and Pampa (%.0f%%), whereas ",
        "%.0f%% of burned area in Amazônia was forest and %.0f%% of burned area in ",
        "Mata Atlântica was cropland. Each year fire burned on average %.1f%% of the ",
        "Pantanal and %.1f%% of the Cerrado, compared with %.1f%% of Amazônia and ",
        "%.1f%% or less of the remaining biomes."),
        lcl_get("Cerrado", "savanna_grass"), lcl_get("Caatinga", "savanna_grass"),
        lcl_get("Pantanal", "savanna_grass"), lcl_get("Pampa", "savanna_grass"),
        lcl_get("Amazônia", "forest"), lcl_get("Mata Atlântica", "cropland"),
        lc_get("Pantanal", "burned_pct_area_per_year"),
        lc_get("Cerrado", "burned_pct_area_per_year"),
        lc_get("Amazônia", "burned_pct_area_per_year"),
        max(landcover[biome %in% c("Caatinga", "Mata Atlântica", "Pampa"),
                      burned_pct_area_per_year])),
    "",
    sprintf(paste0(
        "Wildfire-related PM2.5 is a transported exposure. Nationally, no fire was ",
        "detected in the municipality itself in %.0f%% of exposed municipality-months ",
        "(%.0f%% with neighbouring municipalities included). This share was low where ",
        "fires burn locally - Pantanal %.0f%%, Cerrado %.0f%%, Amazônia %.0f%% - but ",
        "high in Mata Atlântica (%.0f%%) and Pampa (%.0f%%); with neighbouring ",
        "municipalities included, %.0f%% and %.0f%% respectively. Burning in Pampa is ",
        "spread across the year (its busiest three months, %s, held %.0f%% of burned ",
        "area), yet %.0f%% of its high-exposure days fell in %s, the peak burning ",
        "season of Amazônia (%s) and Cerrado (%s). Biome of residence therefore ",
        "describes the exposed population and its context, not the land type that ",
        "burned."),
        local_fire_national$pct_no_fire_muni, local_fire_national$pct_no_fire_muni_nb,
        lf_get("Pantanal", "pct_no_fire_muni"), lf_get("Cerrado", "pct_no_fire_muni"),
        lf_get("Amazônia", "pct_no_fire_muni"), lf_get("Mata Atlântica", "pct_no_fire_muni"),
        lf_get("Pampa", "pct_no_fire_muni"),
        lf_get("Mata Atlântica", "pct_no_fire_muni_nb"), lf_get("Pampa", "pct_no_fire_muni_nb"),
        pk_get("Pampa", "fire"), pk_get("Pampa", "fire", "share"),
        pk_get("Pampa", "exposure", "share"), pk_get("Pampa", "exposure"),
        pk_get("Amazônia", "fire"), pk_get("Cerrado", "fire")),
    "",
    sprintf(paste0(
        "Identifying variation differed sharply between the biomes that were merged. ",
        "%.0f%% of Caatinga municipalities never recorded a high-exposure day ",
        "(median within-municipality SD %.1f days/year), compared with %.0f%% in ",
        "Cerrado (median SD %.1f); the Cerrado + Caatinga estimate is therefore ",
        "identified almost entirely by Cerrado municipalities. Pampa (%d municipalities, ",
        "median SD %.1f) and Mata Atlântica (median SD %.1f) had similarly low, mostly ",
        "transported exposure. Pantanal (%d municipalities) had the highest exposure ",
        "(%.0f%% of municipality-years exposed; median SD %.1f)."),
        ex_get("Caatinga", "pct_never_exposed"), ex_get("Caatinga", "sd_med"),
        ex_get("Cerrado", "pct_never_exposed"), ex_get("Cerrado", "sd_med"),
        ex_get("Pampa", "n_muni"), ex_get("Pampa", "sd_med"),
        ex_get("Mata Atlântica", "sd_med"), ex_get("Pantanal", "n_muni"),
        ex_get("Pantanal", "pct_muni_years_exposed"), ex_get("Pantanal", "sd_med")))
acc_path <- file.path(OUTPUT_DIR, "FigS_biome_fire_regime_context_accompanying_text.txt")
writeLines(accompanying, acc_path)

cat("\nOutputs:\n  ", pdf_path, "\n  ", png_path, "\n  ", acc_path, "\n  ",
    file.path(TABLE_DIR, "TableS_biome_ecology_fire_regime.docx"), "\n", sep = "")
cat("\n", accompanying, sep = "\n")
print(table_s)
