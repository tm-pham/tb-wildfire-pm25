# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - spatial units used in the analysis and how they nest
# ---------------------------------------------------------------------------- #
# Description:
#   Overview of the administrative levels that appear in the manuscript and
#   how they relate to the biomes (reviewer comment R2-5).
#
#     (A) Municipalities: unit of analysis. Filled by assigned IBGE biome;
#         municipalities outside the fitted sample are grey.
#     (B) Microregions: used to display attributable fractions (main Fig. 4B)
#         and in microregion-level sensitivity analyses. Filled by dominant
#         biome (largest-overlap join, as in Fig5c_PAF_microregion_year_biome.R).
#     (C) States and the Federal District: fixed effects (state-by-year,
#         state-by-month, state-by-pandemic-phase) and descriptive maps.
#         Drawn over the biome polygons, since states span biomes.
#
# Inputs:
#   main penalized run: results/diagnostics_stageB.rds (fitted municipality set)
#   data/processed/biomes/municipality_biome_lookup.rds
#   data/processed/georeference/geobr_cache/muni_microregion_lookup.rds
#   geobr municipality_2020_simplified, micro_region_2010_simplified,
#     state_2020, biomes_2019_simplified (cached_geobr_layer)
# Outputs (FIGURES/manuscript/Supplementary/FigS_spatial_units/):
#   FigS_spatial_units.{pdf,png}
#   FigS_spatial_units_data.csv              (municipality -> microregion/state/biome)
#   FigS_spatial_units_caption.txt
#   FigS_spatial_units_accompanying_text.txt (counts)
# ============================================================================ #

source(here::here("00_config/init.R"))
suppressPackageStartupMessages({
  library(sf)
  library(patchwork)
})

OUTPUT_DIR <- file.path(FIGURES, "manuscript", "Supplementary", "FigS_spatial_units")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

MAIN_RUN_DIR <- file.path(
  PANEL_RESULTS, "spline_dlm_threshold_penalized",
  "20261122_210802_GFED_fire_penalized_poisson_exceed25_k8_lag1_24_feSY_SM_phaseFE"
)

EXCLUDED_LABEL <- "Not in analytic sample"
EXCLUDED_COLOR <- "grey80"
FILL_ALPHA     <- 0.75
LABEL_SIZE     <- 4.2       # state abbreviations (mm)

BIOME_GROUPS <- c(
  "Amazônia"       = "Amazônia",
  "Cerrado"        = "Cerrado + Caatinga",
  "Caatinga"       = "Cerrado + Caatinga",
  "Mata Atlântica" = "Mata Atlântica + Pampa",
  "Pampa"          = "Mata Atlântica + Pampa",
  "Pantanal"       = "Pantanal"
)
# ==============================================================================
# DATA
# ==============================================================================
diag_df <- readRDS(file.path(MAIN_RUN_DIR, "results", "diagnostics_stageB.rds"))
analytic_codes <- as.numeric(levels(droplevels(diag_df$code_municip)))
rm(diag_df)

biome_lookup <- readRDS(file.path(DATA_PROCESSED, "biomes", "municipality_biome_lookup.rds"))
biome_lookup$code_municip <- as.numeric(biome_lookup$code_municip)
micro_lookup <- readRDS(file.path(DATA_PROCESSED, "georeference", "geobr_cache",
                                  "muni_microregion_lookup.rds"))

munis_sf <- cached_geobr_layer(
  name = "municipality_2020_simplified",
  geobr_call = function(cache) geobr::read_municipality(year = 2020, showProgress = FALSE, cache = cache),
  urls_fallback = paste0(GEOBR_RELEASE_BASE, "/", GEOBR_STATE_CODES, "municipality_2020_simplified.gpkg")
)
states_sf <- cached_geobr_layer(
  name = "state_2020",
  geobr_call = function(cache) geobr::read_state(year = 2020, showProgress = FALSE, cache = cache),
  urls_fallback = paste0(GEOBR_RELEASE_BASE, "/", GEOBR_STATE_CODES, "state_2020.gpkg")
)
biomes_sf <- cached_geobr_layer(
  name = "biomes_2019_simplified",
  geobr_call = function(cache) geobr::read_biomes(year = 2019, showProgress = FALSE, cache = cache),
  urls_fallback = paste0(GEOBR_RELEASE_BASE, "/biomes_2019_simplified.gpkg")
)
biomes_sf <- biomes_sf[biomes_sf$name_biome != "Sistema Costeiro", ]

prev_s2 <- sf_use_s2(); sf_use_s2(FALSE)
crs_ref   <- st_crs(munis_sf)
munis_sf  <- st_make_valid(munis_sf)
states_sf <- st_make_valid(st_transform(states_sf, crs_ref))
biomes_sf <- st_make_valid(st_transform(biomes_sf, crs_ref))

# --- municipalities: biome, microregion, sample membership --------------------
munis_sf$code_municip <- as.numeric(munis_sf$code_muni) %/% 10   # 7 -> 6 digit (panel code)
munis_sf$biome      <- biome_lookup$biome[match(munis_sf$code_municip, biome_lookup$code_municip)]
munis_sf$code_micro <- micro_lookup$code_micro[match(munis_sf$code_municip, micro_lookup$code_municip)]
munis_sf$in_sample  <- munis_sf$code_municip %in% analytic_codes
stopifnot(all(analytic_codes %in% munis_sf$code_municip),
          !anyNA(munis_sf$biome[munis_sf$in_sample]))
munis_sf$fill_cat <- factor(ifelse(munis_sf$in_sample, munis_sf$biome, EXCLUDED_LABEL),
                            levels = c(BIOME_LEVELS_6, EXCLUDED_LABEL))

# --- microregions: dominant biome (largest overlap, as in main Fig. 4B) --------
# Microregion polygons come from the geobr 2010 layer. That cached layer lacks
# one polygon (Litoral Sul in Rio Grande do Norte); any microregion in the
# lookup without a polygon is dissolved from its municipalities instead. A small
# buffer closes the slivers between the simplified municipality polygons.
micro_sf <- cached_geobr_layer(
  name = "micro_region_2010_simplified",
  geobr_call = function(cache) geobr::read_micro_region(year = 2010, simplified = TRUE,
                                                        showProgress = FALSE, cache = cache),
  urls_fallback = paste0(GEOBR_RELEASE_BASE, "/", GEOBR_STATE_CODES, "micro_region_2010_simplified.gpkg")
)
micro_sf <- st_make_valid(st_transform(micro_sf, crs_ref))
micro_sf$code_micro <- as.numeric(micro_sf$code_micro)
micro_sf <- micro_sf[, c("code_micro", "abbrev_state")]

# Municipalities created after 2010 are absent from the lookup; they take the
# microregion they overlap most.
new_muni <- which(is.na(munis_sf$code_micro))
if (length(new_muni) > 0) {
  filled <- suppressWarnings(st_join(munis_sf[new_muni, "code_municip"], micro_sf["code_micro"],
                                     join = st_intersects, largest = TRUE))
  munis_sf$code_micro[new_muni] <- filled$code_micro
  cat(sprintf("Microregion assigned by overlap for %d post-2010 municipalities: %s\n",
              length(new_muni), paste(munis_sf$name_muni[new_muni], collapse = ", ")))
}
stopifnot(!anyNA(munis_sf$code_micro))

missing_micro <- setdiff(unique(munis_sf$code_micro), micro_sf$code_micro)
if (length(missing_micro) > 0) {
  SLIVER_BUFFER <- 0.005   # degrees
  patch <- do.call(rbind, lapply(missing_micro, function(cm) {
    m <- munis_sf[munis_sf$code_micro == cm, ]
    g <- suppressWarnings(suppressMessages(st_union(st_buffer(st_geometry(m), SLIVER_BUFFER))))
    st_sf(code_micro = cm, abbrev_state = m$abbrev_state[1], geom = g)
  }))
  st_geometry(patch) <- attr(micro_sf, "sf_column")
  micro_sf <- rbind(micro_sf, patch)
  cat(sprintf("Microregion polygon dissolved from municipalities for: %s\n",
              paste(missing_micro, collapse = ", ")))
}
micro_sf <- suppressWarnings(st_join(micro_sf, biomes_sf["name_biome"],
                                     join = st_intersects, largest = TRUE))
micro_sf$fill_cat <- factor(micro_sf$name_biome, levels = c(BIOME_LEVELS_6, EXCLUDED_LABEL))

# --- biomes ---------------------------------------------------------------------
biomes_sf$fill_cat <- factor(biomes_sf$name_biome, levels = c(BIOME_LEVELS_6, EXCLUDED_LABEL))
stopifnot(!anyNA(biomes_sf$fill_cat))

# --- label positions -------------------------------------------------------------
pt_xy <- function(x, name_col) {
  p <- suppressWarnings(st_point_on_surface(x))
  cbind(data.frame(label = as.character(st_drop_geometry(x)[[name_col]])), st_coordinates(p))
}
state_lab <- pt_xy(states_sf, "abbrev_state")
# Small states: label in open space with a leader line. Offsets in degrees (lon, lat).
STATE_LABEL_OFFSETS <- list(
  RN = c(3.6,  1.4), PB = c(4.0,  0.3), PE = c(5.2, -0.9), AL = c(3.2, -1.6),
  SE = c(2.8, -2.4), ES = c(2.8, -0.8), RJ = c(2.6, -2.0), DF = c(2.3,  1.7)
)
state_lab$lx <- state_lab$X; state_lab$ly <- state_lab$Y
for (n in names(STATE_LABEL_OFFSETS)) {
  i <- state_lab$label == n
  state_lab$lx[i] <- state_lab$X[i] + STATE_LABEL_OFFSETS[[n]][1]
  state_lab$ly[i] <- state_lab$Y[i] + STATE_LABEL_OFFSETS[[n]][2]
}
state_lab$moved <- state_lab$label %in% names(STATE_LABEL_OFFSETS)

sf_use_s2(prev_s2)

# --- counts ------------------------------------------------------------------------
n_muni_total  <- nrow(munis_sf)
n_muni_sample <- sum(munis_sf$in_sample)
n_micro_total <- length(unique(micro_lookup$code_micro))
n_micro_sample <- length(unique(munis_sf$code_micro[munis_sf$in_sample]))
n_micro_drawn <- nrow(micro_sf)
n_states      <- nrow(states_sf)
per_micro     <- table(munis_sf$code_micro[munis_sf$in_sample])
per_state     <- table(munis_sf$abbrev_state[munis_sf$in_sample])
state_biomes  <- tapply(munis_sf$biome[munis_sf$in_sample],
                        munis_sf$abbrev_state[munis_sf$in_sample],
                        function(b) length(unique(b)))
micro_biomes  <- tapply(munis_sf$biome[munis_sf$in_sample],
                        munis_sf$code_micro[munis_sf$in_sample],
                        function(b) length(unique(b)))
biome_n       <- table(factor(munis_sf$biome[munis_sf$in_sample], levels = BIOME_LEVELS_6))
group_n       <- tapply(as.numeric(biome_n), BIOME_GROUPS[names(biome_n)], sum)[unique(BIOME_GROUPS)]

# ==============================================================================
# THEME + SHARED PIECES
# ==============================================================================
XLIM <- c(-74.2, -31.5); YLIM <- c(-33.9, 5.4)
theme_map <- theme_void(base_size = 12) +
  theme(legend.position  = "bottom",
        legend.title     = element_blank(),
        legend.text      = element_text(size = 16),
        legend.key.size  = unit(0.65, "cm"),
        legend.box.background = element_blank(),
        plot.background  = element_blank(),
        plot.margin      = margin(2, 4, 2, 4))

fill_scale <- scale_fill_manual(
  values = c(BIOME_COLORS_6, setNames(EXCLUDED_COLOR, EXCLUDED_LABEL)),
  breaks = c(BIOME_LEVELS_6, EXCLUDED_LABEL), drop = FALSE, name = NULL,
  guide  = guide_legend(nrow = 1, override.aes = list(alpha = FILL_ALPHA, color = "grey30", linewidth = 0.2))
)
national_coord <- coord_sf(xlim = XLIM, ylim = YLIM, expand = FALSE)
biome_outline  <- geom_sf(data = biomes_sf, fill = NA, color = "black", linewidth = 0.4)

# ==============================================================================
# PANELS
# ==============================================================================
p_muni <- ggplot() +
  geom_sf(data = munis_sf, aes(fill = fill_cat), color = "grey25", linewidth = 0.04,
          alpha = FILL_ALPHA, show.legend = TRUE) +
  biome_outline + fill_scale + national_coord + theme_map

p_micro <- ggplot() +
  geom_sf(data = micro_sf, aes(fill = fill_cat), color = "grey20", linewidth = 0.18,
          alpha = FILL_ALPHA, show.legend = TRUE) +
  biome_outline + fill_scale + national_coord + theme_map

p_state <- ggplot() +
  geom_sf(data = biomes_sf, aes(fill = fill_cat), color = NA, alpha = FILL_ALPHA,
          show.legend = TRUE) +
  geom_sf(data = states_sf, fill = NA, color = "black", linewidth = 0.45) +
  geom_segment(data = state_lab[state_lab$moved, ], aes(x = X, y = Y, xend = lx, yend = ly),
               linewidth = 0.25, color = "grey20") +
  geom_label(data = state_lab[state_lab$moved, ], aes(x = lx, y = ly, label = label),
             size = LABEL_SIZE, linewidth = 0, label.padding = unit(0.06, "lines"),
             fill = "white", color = "grey10") +
  geom_text(data = state_lab[!state_lab$moved, ], aes(x = X, y = Y, label = label),
            size = LABEL_SIZE, color = "grey10") +
  fill_scale + national_coord + theme_map

# ==============================================================================
# COMPOSE + SAVE
# ==============================================================================
composite <- p_muni + p_micro + p_state +
  plot_layout(ncol = 3, guides = "collect") +
  plot_annotation(tag_levels = "A",
                  theme = theme(plot.background = element_rect(fill = "white", color = NA))) &
  theme(plot.tag = element_text(face = "plain", size = 20),
        legend.position = "bottom")

pdf_path <- file.path(OUTPUT_DIR, "FigS_spatial_units.pdf")
png_path <- file.path(OUTPUT_DIR, "FigS_spatial_units.png")
ggsave(pdf_path, composite, width = 13, height = 5.2, device = cairo_pdf, bg = "white")
ggsave(png_path, composite, width = 13, height = 5.2, dpi = FIGURE_DPI, bg = "white")

# ==============================================================================
# DATA CSV
# ==============================================================================
out_csv <- st_drop_geometry(munis_sf)[, c("code_municip", "name_muni", "code_micro",
                                          "abbrev_state", "biome", "in_sample")]
out_csv$biome_group <- unname(BIOME_GROUPS[out_csv$biome])
names(out_csv)[names(out_csv) == "in_sample"] <- "in_analytic_sample"
out_csv <- out_csv[order(out_csv$code_municip), ]
csv_path <- file.path(OUTPUT_DIR, "FigS_spatial_units_data.csv")
write.csv(out_csv, csv_path, row.names = FALSE)

# ==============================================================================
# CAPTION + ACCOMPANYING TEXT
# ==============================================================================
caption <- paste0(
  "Supplementary Fig. X. Spatial units used in the analysis and their relation to the ",
  "biomes. (A) Municipalities, the unit of analysis (n = ",
  format(n_muni_sample, big.mark = ","), " in the analytic sample), coloured by their ",
  "assigned IBGE biome; municipalities not in the analytic sample are shown in grey. ",
  "(B) The ", n_micro_total, " microregions, groups of neighbouring municipalities ",
  "defined by IBGE, coloured by the biome covering the largest proportion of their area. ",
  "Microregions are used to display attributable fractions (main Fig. 4B) and in the ",
  "microregion-level sensitivity analyses. (C) The 26 states and the Federal District, ",
  "which define the state-by-year, state-by-month and state-by-pandemic-phase fixed ",
  "effects and are used in the descriptive maps (main Fig. 1); two-letter abbreviations ",
  "are defined in Supplementary Table 1. Each municipality belongs to one microregion ",
  "and each microregion to one state, whereas biomes follow ecological boundaries and ",
  "cut across states and microregions. Black lines in (A) and (B), and the colours in ",
  "(C), show the IBGE biome boundaries (2019)."
)
caption_path <- file.path(OUTPUT_DIR, "FigS_spatial_units_caption.txt")
writeLines(caption, caption_path)

acc <- c(
  sprintf("Municipalities: %s in the analytic sample of %s (2020 boundaries); %d not in sample.",
          format(n_muni_sample, big.mark = ","), format(n_muni_total, big.mark = ","),
          n_muni_total - n_muni_sample),
  sprintf("Microregions: %d containing sample municipalities (of %d; %d polygons drawn); median %g municipalities per microregion (range %d-%d).",
          n_micro_sample, n_micro_total, n_micro_drawn, median(per_micro), min(per_micro), max(per_micro)),
  sprintf("States incl. Federal District: %d; median %g sample municipalities per state (range %d-%d).",
          n_states, median(per_state), min(per_state), max(per_state)),
  sprintf("Sample municipalities by biome: %s.",
          paste(sprintf("%s %s", names(biome_n), format(as.integer(biome_n), big.mark = ",")), collapse = "; ")),
  sprintf("Sample municipalities by biome group: %s.",
          paste(sprintf("%s %s", names(group_n), format(as.integer(group_n), big.mark = ",")), collapse = "; ")),
  sprintf("States with municipalities in more than one biome: %d of %d. Microregions with municipalities in more than one biome: %d of %d.",
          sum(state_biomes > 1), length(state_biomes), sum(micro_biomes > 1), length(micro_biomes))
)
acc_path <- file.path(OUTPUT_DIR, "FigS_spatial_units_accompanying_text.txt")
writeLines(acc, acc_path)
cat(acc, sep = "\n")
cat("\nSaved:\n  ", paste(c(pdf_path, png_path, csv_path, caption_path, acc_path), collapse = "\n  "), "\n")
