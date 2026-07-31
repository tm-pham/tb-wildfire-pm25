# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham, mui.k.pham@gmail.com
# Created: 2026-05-20
# Title: Figure 4 — attributable fraction in the exposed and attributable cases
# ---------------------------------------------------------------------------- #
# In panel B each microregion is assigned to its dominant biome (largest-
# overlap spatial join) and coloured on a biome-specific sequential ramp —
# hue encodes biome, lightness/saturation encodes AFE. The map uses the full
# 6-biome palette (Amazônia, Cerrado, Caatinga, Mata Atlântica, Pampa,
# Pantanal) so Caatinga and Pampa retain their distinct identity on the map
# even though the analysis pools them with Cerrado / Mata Atlântica
# respectively (panels C/D).
#
# Four-panel composite:
#   A — AFE by calendar year (line + 95% CI ribbon).
#   B — choropleth of AFE (%) by IBGE microregion, biome-keyed sequential
#       ramps. Hue = dominant biome (6 categories), lightness = AFE.
#   C — AFE by biome (forest plot; 80%/95% CI overlay where available),
#       biome_stratified run (merged groups).
#   D — Attributable case count by biome (forest plot; 80%/95% CI overlay
#       where available), biome_stratified run (merged groups).
# ============================================================================ #

source(here::here("code", "config", "init.R"))

library(patchwork)
suppressPackageStartupMessages({
    library(sf)
    library(geobr)
})

# ==============================================================================
# 0. CONFIG
# ==============================================================================

SPLINE_RUN_DIR <- file.path(
    PANEL_RESULTS, "spline_dlm_threshold_penalized",
    "20260603_091413_GFED_fire_penalized_poisson_exceed25_k6_lag1_24_feSY_SM_phaseFE"
)

BIOME_RUN_DIR <- file.path(
    PANEL_RESULTS, "biome_stratified",
    "20260524_222832_GFED_fire_biome_biome_exceed25_penalized_k6_lag1_24_merged3_nono2_phaseFE"
)

THRESHOLD       <- 25
COUNTERFACTUAL  <- 0

BIOME_COLORS <- c(BIOME_COLORS_6,
    "Cerrado + Caatinga"     = unname(BIOME_COLORS_6[["Cerrado"]]),
    "Mata Atlântica + Pampa" = unname(BIOME_COLORS_6[["Mata Atlântica"]])
)

# ==============================================================================
# 1. LOAD PAF RESULTS
# ==============================================================================

paf_micro  <- readRDS(file.path(SPLINE_RUN_DIR, "results",
                                "paf_by_microregion.rds"))
paf_year   <- readRDS(file.path(SPLINE_RUN_DIR, "results", "paf_by_year.rds"))
paf_biome  <- readRDS(file.path(BIOME_RUN_DIR,  "results", "paf_by_biome.rds"))
paf_global_b <- readRDS(file.path(BIOME_RUN_DIR, "results", "paf_global.rds"))

HAS_INNER_BIOME <- "paf_exposed_lo_inner" %in% names(paf_biome)

BIOME_GROUP_LEVELS <- as.character(paf_biome$group)

missing_groups <- setdiff(BIOME_GROUP_LEVELS, names(BIOME_COLORS))
if (length(missing_groups) > 0) {
    BIOME_COLORS <- c(BIOME_COLORS,
        setNames(scales::hue_pal()(length(missing_groups)), missing_groups))
}

# ==============================================================================
# 2. GEOMETRIES (cached, with offline fallback)
# ==============================================================================

geobr_cache_dir <- file.path(DATA_PROCESSED, "georeference", "geobr_cache")
dir.create(geobr_cache_dir, recursive = TRUE, showWarnings = FALSE)

GEOBR_RELEASE_BASE <-
    "https://github.com/ipeaGIT/geobr/releases/download/v1.7.0"

cached_geobr_layer <- function(name, geobr_call, urls_fallback,
                               max_retries = 3) {
    cache_path <- file.path(geobr_cache_dir, paste0(name, ".rds"))
    if (file.exists(cache_path)) {
        message("geobr cache hit: ", basename(cache_path))
        return(readRDS(cache_path))
    }
    out <- tryCatch(geobr_call(cache = TRUE), error = function(e) NULL)
    if (is.null(out)) {
        stale <- list.files(tempdir(), pattern = "\\.gpkg$", full.names = TRUE)
        if (length(stale) > 0) unlink(stale, force = TRUE)
        out <- tryCatch(geobr_call(cache = FALSE), error = function(e) NULL)
    }
    if (is.null(out)) {
        message("geobr unreachable - falling back to GitHub release URLs.")
        dest_dir <- file.path(tempdir(), paste0("geobr_fallback_", name))
        dir.create(dest_dir, showWarnings = FALSE, recursive = TRUE)
        dests <- file.path(dest_dir, basename(urls_fallback))
        for (i in seq_along(urls_fallback)) {
            ok <- FALSE
            for (attempt in seq_len(max_retries)) {
                ok <- tryCatch({
                    curl::curl_download(urls_fallback[i],
                        destfile = dests[i], quiet = TRUE, mode = "wb")
                    file.exists(dests[i]) && file.info(dests[i])$size > 0
                }, error = function(e) FALSE)
                if (ok) break
                Sys.sleep(1.5)
            }
            if (!ok) stop("Failed to download ", basename(urls_fallback[i]))
        }
        out <- if (length(dests) > 1) {
            do.call(rbind, lapply(dests, sf::st_read, quiet = TRUE))
        } else {
            sf::st_read(dests, quiet = TRUE)
        }
    }
    saveRDS(out, cache_path)
    message("geobr cache written: ", cache_path)
    out
}

state_codes_for_fallback <- c(11, 12, 13, 14, 15, 16, 17,
                              21, 22, 23, 24, 25, 26, 27, 28, 29,
                              31, 32, 33, 35,
                              41, 42, 43,
                              50, 51, 52, 53)

micro_sf <- cached_geobr_layer(
    name = "micro_region_2010_simplified",
    geobr_call = function(cache) {
        geobr::read_micro_region(year = 2010, simplified = TRUE,
                                 showProgress = FALSE, cache = cache)
    },
    urls_fallback = paste0(
        GEOBR_RELEASE_BASE, "/",
        state_codes_for_fallback, "micro_region_2010_simplified.gpkg")
)
biomes_sf <- cached_geobr_layer(
    name = "biomes_2019_simplified",
    geobr_call = function(cache) {
        geobr::read_biomes(year = 2019, showProgress = FALSE, cache = cache)
    },
    urls_fallback = paste0(GEOBR_RELEASE_BASE, "/biomes_2019_simplified.gpkg")
) %>%
    dplyr::filter(name_biome != "Sistema Costeiro")

# ==============================================================================
# 3. PANEL B — Microregion AFE map (biome-keyed sequential ramps)
# ==============================================================================
# Each microregion is assigned to its dominant biome by largest-overlap
# polygon join. Six ramps (one per biome) so Caatinga and Pampa keep their
# distinct hues even though the analysis pools them with Cerrado / Mata
# Atlântica. Pale = low AFE, deep saturated biome hue = high AFE. AFE is
# normalized globally so lightness is comparable across biomes. Microregions
# never exposed (paf_exposed = NA, undefined) are coerced to AFE = 0 and
# land at the pale end of their biome ramp.

micro_sf$code_micro  <- as.numeric(micro_sf$code_micro)
paf_micro$code_micro <- as.numeric(paf_micro$code_micro)

biomes_for_join <- biomes_sf %>%
    sf::st_make_valid() %>%
    sf::st_transform(sf::st_crs(micro_sf)) %>%
    dplyr::select(name_biome)

micro_with_biome <- sf::st_join(
    micro_sf, biomes_for_join,
    join = sf::st_intersects, largest = TRUE
)

map_dat <- micro_with_biome %>%
    dplyr::left_join(
        paf_micro %>% dplyr::select(code_micro, paf_exposed),
        by = "code_micro"
    ) %>%
    dplyr::mutate(
        afe_filled = ifelse(is.na(paf_exposed), 0, paf_exposed),
        name_biome = factor(name_biome, levels = BIOME_LEVELS_6)
    )

RAMP_LEVELS <- BIOME_LEVELS_6
RAMP_ENDPOINTS <- list(
    "Amazônia"       = c("#EAF5DC", "#0A3D0F"),
    "Cerrado"        = c("#FBF4D6", "#6B4F00"),
    "Caatinga"       = c("#F5E6D6", "#3D1F0F"),
    "Mata Atlântica" = c("#DDE9F8", "#0A2659"),
    "Pampa"          = c("#ECE0F4", "#2E1A55"),
    "Pantanal"       = c("#D9F0EE", "#00382F")
)
RAMPS <- lapply(RAMP_ENDPOINTS, function(eps) colorRampPalette(eps)(100))

afe_min <- 0
afe_max <- max(map_dat$afe_filled, na.rm = TRUE)

afe_to_hex <- function(biome, afe) {
    if (is.na(biome) || is.na(afe)) return("#D9D9D9")
    pal <- RAMPS[[as.character(biome)]]
    if (is.null(pal)) return("#D9D9D9")
    t <- (afe - afe_min) / (afe_max - afe_min)
    t <- pmin(pmax(t, 0), 1)
    pal[round(t * (length(pal) - 1)) + 1]
}

map_dat$fill_hex <- mapply(afe_to_hex,
                            as.character(map_dat$name_biome),
                            map_dat$afe_filled,
                            USE.NAMES = FALSE)

p_map <- ggplot(map_dat) +
    geom_sf(aes(fill = fill_hex), color = "white", linewidth = 0.05) +
    geom_sf(data = biomes_sf, fill = NA, color = "grey20", linewidth = 0.4) +
    scale_fill_identity() +
    theme_void(base_size = 12) +
    theme(
        plot.margin     = margin(2, 2, 2, 2),
        plot.background = element_rect(fill = "white", color = NA)
    )

# Multi-ramp legend: six short gradient bars stacked, shared AFE (%) axis.
# All six ramps share identical (afe_min, afe_max) limits so equivalent
# lightness across ramps maps to equivalent AFE magnitude. Four evenly-
# spaced ticks (0 + 3 more) make magnitudes easy to read off.
legend_breaks <- round(seq(afe_min, afe_max, length.out = 4), 1)
legend_data <- expand.grid(
    name_biome = factor(RAMP_LEVELS, levels = RAMP_LEVELS),
    afe        = seq(afe_min, afe_max, length.out = 200),
    stringsAsFactors = FALSE
)
legend_data$fill_hex <- mapply(afe_to_hex,
                                as.character(legend_data$name_biome),
                                legend_data$afe,
                                USE.NAMES = FALSE)

p_legend <- ggplot(legend_data,
                   aes(x = afe, y = name_biome, fill = fill_hex)) +
    geom_raster() +
    scale_fill_identity() +
    scale_x_continuous(breaks = legend_breaks, expand = c(0, 0)) +
    scale_y_discrete(limits = rev(RAMP_LEVELS), expand = c(0, 0)) +
    labs(x = "Microregion AFE (%)", y = NULL) +
    theme_void(base_size = 9) +
    theme(
        axis.text.x         = element_text(size = 8, color = "black",
                                           margin = margin(t = 2)),
        axis.text.y         = element_text(size = 8, color = "black",
                                           hjust = 1,
                                           margin = margin(r = 3)),
        axis.title.x        = element_text(size = 9, color = "black",
                                           margin = margin(t = 3)),
        axis.ticks.x        = element_line(color = "black", linewidth = 0.3),
        axis.ticks.length.x = unit(2, "pt"),
        plot.background     = element_rect(fill = "white", color = NA),
        plot.margin         = margin(2, 4, 2, 2)
    )

# Tag explicitly on the base map BEFORE the inset is attached. After
# `+ inset_element()` p_map becomes a patchwork; patchwork's auto-tagger
# then recurses into it and either splits the tag between map and inset
# or drops both. Pre-tagging + ignore_tag on the inset + dropping
# tag_levels from plot_annotation gives one tag covering map + legend.
p_map <- p_map + labs(tag = "B")
p_map <- p_map +
    patchwork::inset_element(
        p_legend,
        left = -0.18, bottom = 0.22, right = 0.22, top = 0.58,
        align_to = "panel",
        ignore_tag = TRUE
    )

# ==============================================================================
# 4. PANEL A — AFE by calendar year
# ==============================================================================
# Neutral black line + grey CI band so the temporal trend reads as a
# whole-country baseline against the biome-coloured Panels A, C, D.

.year_min <- max(min(paf_year$year, na.rm = TRUE), 2005)
.year_max <- max(paf_year$year, na.rm = TRUE)
.year_breaks <- unique(c(seq(.year_min, .year_max, by = 2), .year_max))

.b_y_min <- min(paf_year$paf_exposed_lo, na.rm = TRUE)
.b_y_max <- max(paf_year$paf_exposed_hi, na.rm = TRUE)
.b_y_breaks <- seq(floor(.b_y_min), ceiling(.b_y_max), by = 1)

p_year <- ggplot(paf_year, aes(x = year, y = paf_exposed)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_ribbon(aes(ymin = paf_exposed_lo, ymax = paf_exposed_hi),
                fill = "grey70", alpha = 0.45) +
    geom_line(color = "black", linewidth = 0.8) +
    geom_point(color = "black", size = 2.2) +
    scale_x_continuous(
        breaks = .year_breaks,
        limits = c(.year_min, .year_max),
        expand = expansion(mult = 0.02)
    ) +
    scale_y_continuous(breaks = .b_y_breaks) +
    labs(x = "Year", y = "Attributable fraction in the\nexposed (AFE, %)") +
    theme_project(base_size = 14) +
    theme(
        panel.grid       = element_blank(),
        panel.background = element_rect(fill = "white", color = NA),
        axis.line        = element_line(color = "black"),
        axis.ticks       = element_line(color = "black"),
        plot.background  = element_rect(fill = "white", color = NA)
    )

p_year <- p_year + labs(tag = "A")

# ==============================================================================
# 5. PANEL C — AFE by biome (forest)
# ==============================================================================

paf_biome_plot <- paf_biome %>%
    dplyr::mutate(group = factor(group, levels = BIOME_GROUP_LEVELS))

p_biome <- ggplot(paf_biome_plot,
                  aes(x = group, y = paf_exposed, color = group)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(
        aes(ymin = paf_exposed_lo, ymax = paf_exposed_hi),
        width = 0.18, linewidth = 0.8
    )
if (HAS_INNER_BIOME) {
    p_biome <- p_biome +
        geom_linerange(aes(ymin = paf_exposed_lo_inner,
                           ymax = paf_exposed_hi_inner),
                       linewidth = 2.2)
}
.c_y_min <- min(c(paf_biome$paf_exposed_lo,
                   paf_biome$paf_exposed_lo_inner), na.rm = TRUE)
.c_y_max <- max(c(paf_biome$paf_exposed_hi,
                   paf_biome$paf_exposed_hi_inner), na.rm = TRUE)
.c_y_lo  <- floor(.c_y_min   / 2) * 2
.c_y_hi  <- ceiling(.c_y_max / 2) * 2
.c_y_breaks <- seq(.c_y_lo, .c_y_hi, by = 2)

.wrap_biome_label <- function(x) gsub(" \\+ ", "\n+\n", x)

p_biome <- p_biome +
    geom_point(size = 3, shape = 21, fill = "white") +
    scale_color_manual(values = BIOME_COLORS, guide = "none") +
    scale_x_discrete(labels = .wrap_biome_label) +
    scale_y_continuous(breaks = .c_y_breaks) +
    labs(x = NULL, y = "Attributable fraction in the\nexposed (AFE, %)") +
    theme_project(base_size = 14) +
    theme(
        panel.grid       = element_blank(),
        panel.background = element_rect(fill = "white", color = NA),
        axis.line        = element_line(color = "black"),
        axis.ticks       = element_line(color = "black"),
        plot.background  = element_rect(fill = "white", color = NA)
    )

p_biome <- p_biome + labs(tag = "C")

# ==============================================================================
# 6. PANEL D — Attributable case count by biome (forest)
# ==============================================================================

HAS_INNER_AN <- "attributable_cases_lo_inner" %in% names(paf_biome)

p_an <- ggplot(paf_biome_plot,
               aes(x = group, y = attributable_cases, fill = group,
                   color = group)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_col(width = 0.6, alpha = 0.55, color = NA) +
    geom_errorbar(
        aes(ymin = attributable_cases_lo, ymax = attributable_cases_hi),
        width = 0.18, linewidth = 0.8
    )
if (HAS_INNER_AN) {
    p_an <- p_an +
        geom_linerange(aes(ymin = attributable_cases_lo_inner,
                           ymax = attributable_cases_hi_inner),
                       linewidth = 2.2)
}
.d_y_min <- min(c(0, paf_biome$attributable_cases,
                   paf_biome$attributable_cases_lo,
                   paf_biome$attributable_cases_lo_inner), na.rm = TRUE)
.d_y_max <- max(c(0, paf_biome$attributable_cases,
                   paf_biome$attributable_cases_hi,
                   paf_biome$attributable_cases_hi_inner), na.rm = TRUE)
.d_y_breaks <- pretty(c(.d_y_min, .d_y_max), n = 5)

p_an <- p_an +
    scale_fill_manual(values = BIOME_COLORS, guide = "none") +
    scale_color_manual(values = BIOME_COLORS, guide = "none") +
    scale_x_discrete(labels = .wrap_biome_label) +
    scale_y_continuous(breaks = .d_y_breaks,
                       labels = scales::label_comma()) +
    labs(x = NULL,
         y = expression(atop("Cases attributable to",
                             "wildfire-related PM"[2.5]*" exposure, N"))) +
    theme_project(base_size = 14) +
    theme(
        panel.grid       = element_blank(),
        panel.background = element_rect(fill = "white", color = NA),
        axis.line        = element_line(color = "black"),
        axis.ticks       = element_line(color = "black"),
        plot.background  = element_rect(fill = "white", color = NA)
    )

p_an <- p_an + labs(tag = "D")

# ==============================================================================
# 7. COMPOSE + SAVE
# ==============================================================================

left_col  <- p_year / p_map  + patchwork::plot_layout(heights = c(1, 2))
right_col <- p_biome / p_an  + patchwork::plot_layout(heights = c(1, 1))

composite_4panel <- left_col | right_col
composite_4panel <- composite_4panel +
    patchwork::plot_layout(widths = c(1.1, 1)) +
    patchwork::plot_annotation(
        # Tags are set explicitly per panel via `labs(tag = ...)` so the
        # inset legend (a nested patchwork) doesn't fight the auto-tagger.
        theme = theme(
            plot.tag          = element_text(face = "bold", size = 16),
            plot.tag.position = c(-0.1, 1.05),
            plot.margin       = margin(t = 18, r = 8, b = 6, l = 18)
        )
    ) &
    theme(plot.margin = margin(t = 14, r = 6, b = 6, l = 14))

output_dir <- file.path(FIGURES, "manuscript", "Figure4")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

out_file <- file.path(output_dir,
    "Fig4_AFE_microregion_year_biome.png")

ggsave(
    plot     = composite_4panel,
    filename = out_file,
    width    = 14, height = 10, dpi = FIGURE_DPI, bg = "white"
)

cat("Figure 4 composite saved to:", out_file, "\n")

# ==============================================================================
# 8. SAVE PANEL DATA AS CSV
# ==============================================================================

.fmt_pct  <- function(x) round(x, 2)
.fmt_pval <- function(p) {
    out <- ifelse(p < 0.0001, "<0.0001",
                  formatC(p, format = "f", digits = 4))
    out[is.na(p)] <- NA
    out
}

.pct_cols <- c("paf", "paf_lo", "paf_hi",
               "paf_lo_inner", "paf_hi_inner",
               "paf_exposed", "paf_exposed_lo", "paf_exposed_hi",
               "paf_exposed_lo_inner", "paf_exposed_hi_inner")

format_panel_csv <- function(df) {
    pct  <- intersect(.pct_cols, names(df))
    pval <- grep("p_value|pvalue|^p$", names(df), value = TRUE)
    if (length(pct))  df[pct]  <- lapply(df[pct],  .fmt_pct)
    if (length(pval)) df[pval] <- lapply(df[pval], .fmt_pval)
    df
}

# Panel A: yearly AFE
write.csv(
    format_panel_csv(paf_year),
    file.path(output_dir, "Fig4_panelA_yearly_paf.csv"),
    row.names = FALSE
)

# Panel B: microregion AFE + assigned biome
panel_b <- paf_micro %>%
    dplyr::left_join(
        sf::st_drop_geometry(micro_with_biome) %>%
            dplyr::select(code_micro, name_biome),
        by = "code_micro"
    )
write.csv(
    format_panel_csv(panel_b),
    file.path(output_dir, "Fig4_panelB_microregion_paf.csv"),
    row.names = FALSE
)

# Panel C: biome AFE
panel_c <- paf_biome %>%
    dplyr::select(group, n_obs, total_cases_observed, total_cases_exposed,
                  dplyr::any_of(.pct_cols),
                  significant, counterfactual, cf_type,
                  ci_level, ci_level_inner)
write.csv(
    format_panel_csv(panel_c),
    file.path(output_dir, "Fig4_panelC_biome_paf.csv"),
    row.names = FALSE
)

# Panel D: biome attributable cases
panel_d <- paf_biome %>%
    dplyr::select(group, n_obs, total_cases_observed, total_cases_exposed,
                  attributable_cases,
                  attributable_cases_lo, attributable_cases_hi,
                  attributable_cases_lo_inner, attributable_cases_hi_inner,
                  significant, counterfactual, cf_type,
                  ci_level, ci_level_inner)
write.csv(
    format_panel_csv(panel_d),
    file.path(output_dir, "Fig4_panelD_biome_attributable_cases.csv"),
    row.names = FALSE
)

interaction_path <- file.path(BIOME_RUN_DIR, "results",
                              "interaction_test_pm25.rds")
if (file.exists(interaction_path)) {
    write.csv(
        format_panel_csv(readRDS(interaction_path)),
        file.path(output_dir, "Fig4_biome_interaction_test.csv"),
        row.names = FALSE
    )
}

cat("Panel CSVs written to:", output_dir, "\n")
