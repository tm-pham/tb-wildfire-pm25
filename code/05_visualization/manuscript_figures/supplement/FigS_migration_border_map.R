# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - border strip, twin cities and immigrant TB notifications
# ---------------------------------------------------------------------------- #
# Description:
#   Descriptive map companion to FigS_migration_sensitivity.R (S3.16, R3-3).
#
#     (A) Municipalities in the IBGE 2022 border strip (faixa de fronteira,
#         150 km from the international land border), the 33 twin cities
#         (cidades gemeas; marked with points so they are visible at national
#         scale), and the outline of Roraima. These are the areas removed in
#         the no_border_strip / no_twin_cities / no_roraima specs.
#     (B) TB notifications recorded as immigrant cases in SINAN (POP_IMIG == 1),
#         2015-2023 (the years the field is >= 84% complete), as bubbles at
#         municipality centroids, over the border strip.
#
# Inputs:
#   data/processed/panel_regression_data/brazil_municip_border_migration_flags.rds
#     <- 02_data_processing/create_panel_data/17_prepare_migration_sensitivity_panel.R
#   geobr municipality_2020_simplified + state_2020 (cached_geobr_layer)
# Outputs (FIGURES/manuscript/Supplementary/FigS_migration_border_map/):
#   FigS_migration_border_map.{pdf,png}
#   FigS_migration_border_map_data.csv
#   FigS_migration_border_map_caption.txt          (results-free)
#   FigS_migration_border_map_accompanying_text.txt (numbers)
# ============================================================================ #

source(here::here("00_config/init.R"))
suppressPackageStartupMessages({
  library(sf)
  library(patchwork)
})

OUTPUT_DIR <- file.path(FIGURES, "manuscript", "Supplementary", "FigS_migration_border_map")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

COL_STRIP <- "#F4BCB9"         # border strip (COLOR_SECONDARY, opaque)
COL_TWIN  <- COLOR_PRIMARY     # twin cities
COL_RR    <- "black"           # Roraima outline
COL_BUB   <- COLOR_HIGHLIGHT   # immigrant-case bubbles
N_LABEL   <- 5                 # label the municipalities with most immigrant cases

# ==============================================================================
# DATA
# ==============================================================================
flags <- readRDS(file.path(DATA_PROCESSED, "panel_regression_data",
                           "brazil_municip_border_migration_flags.rds"))
flags <- flags[flags$code_municip %% 10000 != 0, ]   # drop UF0000 'unknown' placeholders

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
states_sf <- st_transform(states_sf, st_crs(munis_sf))

prev_s2 <- sf_use_s2(); sf_use_s2(FALSE)
munis_sf  <- st_make_valid(munis_sf)
states_sf <- st_make_valid(states_sf)

munis_sf$code_municip <- as.numeric(munis_sf$code_muni) %/% 10   # 7 -> 6 digit (panel code)
map_dat <- merge(munis_sf, flags, by = "code_municip", all.x = TRUE)
map_dat$in_border_strip[is.na(map_dat$in_border_strip)] <- FALSE
map_dat$twin_city[is.na(map_dat$twin_city)] <- FALSE

n_unmatched <- sum(!flags$code_municip %in% munis_sf$code_municip)
cat(sprintf("Flag rows without a 2020 polygon: %d\n", n_unmatched))
stopifnot(sum(map_dat$in_border_strip) == sum(flags$in_border_strip),
          sum(map_dat$twin_city) == sum(flags$twin_city))

centroids <- suppressWarnings(st_point_on_surface(map_dat))
cent_xy   <- cbind(st_drop_geometry(centroids), st_coordinates(centroids))
sf_use_s2(prev_s2)

map_dat$class <- factor(ifelse(map_dat$in_border_strip, "strip", "other"),
                        levels = c("strip", "other"))
roraima_sf <- states_sf[states_sf$abbrev_state == "RR", ]
twin_pts   <- cent_xy[cent_xy$twin_city, ]
imm_pts    <- cent_xy[!is.na(cent_xy$immigrant_2015_2023) & cent_xy$immigrant_2015_2023 > 0, ]
imm_pts    <- imm_pts[order(-imm_pts$immigrant_2015_2023), ]
lab_pts    <- head(imm_pts, N_LABEL)

n_strip <- sum(map_dat$in_border_strip)
n_twin  <- sum(map_dat$twin_city)

# ==============================================================================
# THEME + SHARED LAYERS
# ==============================================================================
XLIM <- c(-74, -34.5); YLIM <- c(-33.75, 5.27)
theme_map <- theme_void(base_size = 12) +
  theme(legend.position  = "bottom",
        legend.direction = "vertical",
        legend.title     = element_text(size = 11),
        legend.text      = element_text(size = 10),
        legend.key.size  = unit(0.45, "cm"),
        legend.box.background = element_blank(),
        plot.background  = element_rect(fill = "white", color = NA),
        plot.margin      = margin(4, 6, 4, 6))

base_layers <- list(
  geom_sf(data = map_dat, aes(fill = class), color = NA),
  geom_sf(data = states_sf, fill = NA, color = "grey45", linewidth = 0.25),
  geom_sf(data = roraima_sf, aes(color = "rr"), fill = NA, linewidth = 0.9),
  scale_color_manual(values = c(rr = COL_RR), labels = c(rr = "Roraima"), name = NULL,
                     guide = guide_legend(order = 3, override.aes = list(fill = NA))),
  coord_sf(xlim = XLIM, ylim = YLIM, expand = FALSE)
)

# Label placement: labels sit in open space (ocean / outside Brazil) with a
# leader line, so they never cover a bubble. Offsets in degrees (lon, lat).
LABEL_OFFSETS <- list(
  "São Paulo"      = c( 1.5, -7.5),
  "Guarulhos"      = c( 1.5, -5.4),
  "Rio de Janeiro" = c( 1.5, -3.2),
  "Boa Vista"      = c(-7.5,  1.2),
  "Manaus"         = c(-6.5,  0.0)
)
lab_pts$name_muni <- gsub(" De ", " de ", lab_pts$name_muni, fixed = TRUE)
lab_pts$name_muni <- gsub(" Do ", " do ", lab_pts$name_muni, fixed = TRUE)
off <- t(vapply(lab_pts$name_muni, function(n)
  if (!is.null(LABEL_OFFSETS[[n]])) LABEL_OFFSETS[[n]] else c(ifelse(lab_pts$X[lab_pts$name_muni == n] > -50, 5, -5), 0),
  numeric(2)))
lab_pts$lx <- lab_pts$X + off[, 1]
lab_pts$ly <- lab_pts$Y + off[, 2]
lab_pts$hjust <- ifelse(off[, 1] > 0, 0, 1)
strip_lab <- sprintf("Border strip municipality (n = %d)", n_strip)

# ==============================================================================
# PANEL A - border strip, twin cities, Roraima
# ==============================================================================
p_border <- ggplot() +
  base_layers +
  geom_point(data = twin_pts, aes(x = X, y = Y, shape = "twin"),
             fill = COL_TWIN, color = "black", size = 2.3, stroke = 0.35) +
  scale_fill_manual(values = c(strip = COL_STRIP, other = "grey92"),
                    labels = c(strip = strip_lab, other = "Other municipality"),
                    name = NULL) +
  scale_shape_manual(values = c(twin = 21),
                     labels = c(twin = sprintf("Twin city (n = %d)", n_twin)),
                     name = NULL) +
  guides(fill  = guide_legend(order = 1),
         shape = guide_legend(order = 2, override.aes = list(size = 3))) +
  theme_map

# ==============================================================================
# PANEL B - immigrant TB notifications 2015-2023
# ==============================================================================
size_breaks <- c(1, 10, 100, 1000)
size_breaks <- size_breaks[size_breaks <= max(imm_pts$immigrant_2015_2023)]

p_imm <- ggplot() +
  base_layers +
  geom_point(data = imm_pts, aes(x = X, y = Y, size = immigrant_2015_2023),
             shape = 21, fill = COL_BUB, color = "grey15", alpha = 0.65, stroke = 0.25) +
  geom_segment(data = lab_pts, aes(x = X, y = Y, xend = lx, yend = ly),
               linewidth = 0.3, color = "grey20") +
  geom_label(data = lab_pts, aes(x = lx, y = ly, label = name_muni, hjust = hjust),
             size = 3.4, linewidth = 0, label.padding = unit(0.08, "lines"),
             fill = "white", color = "grey10") +
  scale_fill_manual(values = c(strip = COL_STRIP, other = "grey92"), guide = "none") +
  scale_size_area(max_size = 12, breaks = size_breaks,
                  labels = format(size_breaks, big.mark = ","),
                  name = "Immigrant TB notifications, 2015-2023") +
  guides(color = "none", size = guide_legend(direction = "horizontal", title.position = "top",
                             override.aes = list(fill = COL_BUB, alpha = 0.65))) +
  theme_map

# ==============================================================================
# COMPOSE + SAVE
# ==============================================================================
composite <- (p_border | p_imm) +
  plot_annotation(tag_levels = "A",
                  theme = theme(plot.tag = element_text(face = "plain", size = 14),
                                plot.background = element_rect(fill = "white", color = NA)))

pdf_path <- file.path(OUTPUT_DIR, "FigS_migration_border_map.pdf")
png_path <- file.path(OUTPUT_DIR, "FigS_migration_border_map.png")
ggsave(pdf_path, composite, width = 13, height = 7.4, device = cairo_pdf, bg = "white")
ggsave(png_path, composite, width = 13, height = 7.4, dpi = FIGURE_DPI, bg = "white")

# ==============================================================================
# DATA CSV
# ==============================================================================
out_csv <- st_drop_geometry(map_dat)[, c("code_municip", "name_muni", "abbrev_state",
                                         "in_border_strip", "twin_city", "roraima",
                                         "cases_2015_2023", "immigrant_2015_2023",
                                         "immigrant_share_2015_2023")]
out_csv <- out_csv[out_csv$in_border_strip | (!is.na(out_csv$immigrant_2015_2023) &
                                                out_csv$immigrant_2015_2023 > 0), ]
out_csv <- out_csv[order(-out_csv$immigrant_2015_2023, out_csv$code_municip), ]
csv_path <- file.path(OUTPUT_DIR, "FigS_migration_border_map_data.csv")
write.csv(out_csv, csv_path, row.names = FALSE)

# ==============================================================================
# CAPTION (results-free) + ACCOMPANYING TEXT
# ==============================================================================
caption <- c(
  paste0(
    "Supplementary Fig. X. Border municipalities and immigrant TB notifications ",
    "in Brazil. (A) Municipalities in the border strip (faixa de fronteira), the ",
    "150 km zone along Brazil's international land border, as listed by IBGE (2022). ",
    "Points mark the twin cities (cidades gemeas), municipalities on the border that ",
    "are paired with a town in a neighbouring country; points are placed inside each ",
    "municipality so that small municipalities remain visible. The thick outline marks ",
    "the state of Roraima. These are the areas excluded in the migration sensitivity ",
    "analyses (Section S3.16). (B) TB notifications recorded as immigrant cases in SINAN ",
    "between Jan 1, 2015 and Dec 31, 2023, by municipality of residence. Bubble area is ",
    "proportional to the number of notifications; municipalities with none are not ",
    "shown. The ", N_LABEL, " municipalities with the most immigrant notifications are ",
    "labelled. The border strip is shaded as in panel A. State boundaries are shown in grey."
  )
)
caption_path <- file.path(OUTPUT_DIR, "FigS_migration_border_map_caption.txt")
writeLines(caption, caption_path)

tot_imm   <- sum(imm_pts$immigrant_2015_2023)
imm_strip <- sum(imm_pts$immigrant_2015_2023[imm_pts$in_border_strip])
imm_twin  <- sum(imm_pts$immigrant_2015_2023[imm_pts$twin_city])
imm_rr    <- sum(imm_pts$immigrant_2015_2023[imm_pts$roraima])
acc <- c(
  sprintf("Border strip: %d municipalities, %d of them twin cities; all %d Roraima municipalities lie in the strip.",
          n_strip, n_twin, sum(map_dat$roraima, na.rm = TRUE)),
  sprintf("Immigrant TB notifications 2015-2023: %s in %d municipalities.",
          format(tot_imm, big.mark = ","), nrow(imm_pts)),
  sprintf("  in border strip: %s (%.1f%%); twin cities: %s (%.1f%%); Roraima: %s (%.1f%%).",
          format(imm_strip, big.mark = ","), 100 * imm_strip / tot_imm,
          format(imm_twin, big.mark = ","), 100 * imm_twin / tot_imm,
          format(imm_rr, big.mark = ","), 100 * imm_rr / tot_imm),
  sprintf("  top %d: %s", N_LABEL,
          paste(sprintf("%s (%s, %d)", lab_pts$name_muni, lab_pts$abbrev_state,
                        lab_pts$immigrant_2015_2023), collapse = "; "))
)
acc_path <- file.path(OUTPUT_DIR, "FigS_migration_border_map_accompanying_text.txt")
writeLines(acc, acc_path)
cat(acc, sep = "\n")
cat("\nSaved:\n  ", paste(c(pdf_path, png_path, csv_path, caption_path, acc_path), collapse = "\n  "), "\n")
