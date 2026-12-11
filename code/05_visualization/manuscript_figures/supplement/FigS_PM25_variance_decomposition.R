# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-06-01
# Title: Supplementary Figure S8 - Variance decomposition of wildfire-related
#        PM2.5 absorbed by the fixed-effects structure
# ---------------------------------------------------------------------------- #
# Description:
# Two-panel supplementary figure showing how much of the variance in the
# primary exposure (monthly municipality exceedance days > 25 microg/m^3 of
# wildfire-related PM2.5) is absorbed by the model's fixed-effects (FE)
# structure, and how much identifying within-municipality variation survives.
#
#   Panel A: Cumulative R^2 contribution of each FE block, added sequentially:
#              (1) municipality
#              (2) + state x year
#              (3) + state x month
#              (4) + state x pandemic-phase
#            Stacked segments are the *marginal* R^2 added by each block; the
#            total bar height is the share of exposure variance absorbed by the
#            full FE structure. The gap from 1.0 is the residual
#            within-municipality variation that identifies the effect.
#
#   Panel B: Distribution of the residual exposure after partialling out the
#            full FE structure (the identifying variation). Annotated with the
#            residual SD and the share of the raw exposure SD it represents.
#
# The decomposition is a pure-FE feols() fit (no PM2.5 lag covariates): we are
# describing the exposure's variance geometry, not estimating the TB effect.
# ============================================================================ #

source(here::here("00_config/init.R"))

suppressPackageStartupMessages({
    library(fixest)
    library(patchwork)
    library(ggridges)
})

# ==============================================================================
# 0. CONFIG
# ==============================================================================
YEAR_START <- 2003
YEAR_END   <- 2023

PM25_SOURCE <- "GFED_fire"

# Primary exposure: monthly count of days > 25 microg/m^3 (see CLAUDE.md).
EXPOSURE_VAR   <- "days_above_25"
EXPOSURE_LABEL <- "Exceedance days > 25 microg/m^3"

panel_file <- file.path(
    DATA_PROCESSED, "panel_regression_data",
    "brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds"
)

# FE blocks, in the order they enter the model. `var` is the column name;
# `label` is the legend / axis label.
FE_BLOCKS <- list(
    list(var = "code_municip7",        label = "Municipality"),
    list(var = "state_year",           label = "State x year"),
    list(var = "state_month",          label = "State x month"),
    list(var = "state_pandemic_phase", label = "State x pandemic phase")
)

# Stacked-segment palette (sequential, light -> dark) + a grey for the residual.
BLOCK_COLORS <- c(
    "Municipality"             = "#9ecae1",
    "State x year"             = "#4292c6",
    "State x month"            = "#2171b5",
    "State x pandemic phase"   = "#084594",
    "Residual (identifying)"   = "grey80"
)

# ==============================================================================
# 1. LOAD + PREP
# ==============================================================================
d <- readRDS(panel_file)

d <- d %>%
    filter(year >= YEAR_START, year <= YEAR_END)

# state x pandemic-phase interaction (phases cross calendar years, so
# state_year cannot absorb state-specific pandemic shocks on its own).
d <- add_pandemic_phase(d, date_var = "date_month", state_var = "abbrev_state")

# Biome lookup (joined for the per-biome residual display in Panel B).
biome_lookup <- readRDS(file.path(
    DATA_PROCESSED, "biomes", "municipality_biome_lookup.rds"
))

# Keep only the columns we need and drop rows missing the exposure or any FE.
# `code_municip` is carried along (not a fixed effect) to attach biome later.
fe_vars  <- vapply(FE_BLOCKS, `[[`, character(1), "var")
keep_cols <- c(EXPOSURE_VAR, fe_vars, "code_municip")
d_fit <- d %>%
    select(all_of(keep_cols)) %>%
    tidyr::drop_na()

n_obs     <- nrow(d_fit)
n_municip <- length(unique(d_fit$code_municip7))
raw_sd    <- sd(d_fit[[EXPOSURE_VAR]])

cat(sprintf("Analytic rows: %s | municipalities: %s | raw exposure SD: %.3f\n",
            format(n_obs, big.mark = ","),
            format(n_municip, big.mark = ","), raw_sd))

# ==============================================================================
# 2. SEQUENTIAL FE ABSORPTION -> CUMULATIVE R^2
# ==============================================================================
# Fit feols(exposure ~ 1 | fe_1 + ... + fe_k) for k = 1..K and read overall R^2.
cum_r2  <- numeric(length(FE_BLOCKS))
full_fit <- NULL
for (k in seq_along(FE_BLOCKS)) {
    fe_k <- paste(fe_vars[seq_len(k)], collapse = " + ")
    fml  <- as.formula(paste0(EXPOSURE_VAR, " ~ 1 | ", fe_k))
    m    <- feols(fml, data = d_fit, notes = FALSE)
    cum_r2[k] <- fixest::r2(m, type = "r2")
    if (k == length(FE_BLOCKS)) full_fit <- m
}

# Marginal contribution of each block = increment in cumulative R^2.
marg_r2   <- diff(c(0, cum_r2))
resid_r2  <- 1 - cum_r2[length(cum_r2)]   # share NOT absorbed (identifying)

block_labels <- vapply(FE_BLOCKS, `[[`, character(1), "label")

decomp <- tibble::tibble(
    block        = c(block_labels, "Residual (identifying)"),
    marginal_r2  = c(marg_r2, resid_r2),
    cumulative_r2 = c(cum_r2, 1)
) %>%
    mutate(block = factor(block, levels = c(block_labels,
                                            "Residual (identifying)")))

cat("\nVariance decomposition (share of exposure variance):\n")
print(decomp %>% mutate(across(c(marginal_r2, cumulative_r2),
                               ~ sprintf("%.3f", .x))))

# ==============================================================================
# 3. RESIDUAL (IDENTIFYING) VARIATION
# ==============================================================================
resid_vec  <- resid(full_fit)            # response residuals after all FEs
resid_sd   <- sd(resid_vec)
sd_share   <- resid_sd / raw_sd          # fraction of raw SD surviving FEs

cat(sprintf("\nResidual within-municipality exposure SD: %.3f (%.1f%% of raw SD)\n",
            resid_sd, 100 * sd_share))

# Attach residuals to their rows and join biome. feols() returns residuals in
# input-data order, so they align row-for-row with d_fit.
resid_df <- d_fit %>%
    mutate(resid = resid_vec) %>%
    left_join(biome_lookup, by = "code_municip") %>%
    filter(biome %in% BIOME_LEVELS) %>%
    mutate(biome = factor(biome, levels = BIOME_LEVELS))

# Per-biome residual SD (the identifying variation available within each biome).
biome_resid_sd <- resid_df %>%
    group_by(biome) %>%
    summarise(residual_sd = sd(resid),
              n_obs       = n(),
              .groups     = "drop") %>%
    arrange(match(biome, BIOME_LEVELS))

cat("\nPer-biome residual (identifying) SD:\n")
print(biome_resid_sd %>% mutate(residual_sd = sprintf("%.3f", residual_sd)))

# ==============================================================================
# 4. PANEL A - stacked cumulative-R^2 bar
# ==============================================================================
# Segment labels: percentage of variance, centred in each stacked segment.
# Stacking puts the first factor level on top, so label y = 1 - cumulative
# midpoint. Dark text on the light fills (Municipality, Residual), white on
# the darker blues.
decomp_lab <- decomp %>%
    mutate(
        y_pos     = 1 - (cumsum(marginal_r2) - marginal_r2 / 2),
        pct_label = sprintf("%.1f%%", 100 * marginal_r2),
        # Dark text on the light fills (Municipality, Residual) and on tiny
        # segments whose label overflows onto the light residual area; white
        # on the larger dark-blue blocks.
        txt_col   = ifelse(
            block %in% c("Municipality", "Residual (identifying)") |
                marginal_r2 < 0.03,
            "grey15", "white")
    )

p_decomp <- ggplot(decomp, aes(x = 1, y = marginal_r2, fill = block)) +
    geom_col(width = 0.55, colour = "white", linewidth = 0.3) +
    geom_text(data = decomp_lab,
              aes(x = 1, y = y_pos, label = pct_label, colour = txt_col),
              inherit.aes = FALSE, size = 3.1, fontface = "bold") +
    scale_colour_identity() +
    scale_fill_manual(values = BLOCK_COLORS, name = NULL) +
    scale_y_continuous(
        labels = scales::percent_format(accuracy = 1),
        expand = expansion(mult = c(0, 0.02)),
        breaks = seq(0, 1, 0.2)
    ) +
    labs(
        x = NULL, y = "Share of exposure variance",
        title = "Variance absorbed by fixed-effects blocks"
    ) +
    theme_project(base_size = 11) +
    theme(
        axis.text.x  = element_blank(),
        axis.ticks.x = element_blank(),
        axis.line.x  = element_blank(),
        legend.position = "right",
        legend.key.size = unit(0.45, "cm")
    )

# ==============================================================================
# 5. PANEL B - residual (identifying) variation distribution, by biome
# ==============================================================================
# The exposure is heavily zero-inflated, so the residual distribution is a
# tall spike near 0 with a long thin right tail. Zoom the x-axis to the
# informative bulk (the tail is clipped from view, not dropped from the
# density) and note the clipped share + max so the view is honest. Ridgeline
# rows are biomes (residuals from the single global FE fit, partitioned by
# biome) so the per-biome spread of identifying variation is comparable.
RESID_XLIM <- c(-4, 12)
tail_share <- mean(resid_vec > RESID_XLIM[2] | resid_vec < RESID_XLIM[1])

annot <- sprintf("Overall residual SD = %.2f days (%.0f%% of raw SD)\n%.1f%% of mass beyond axis (max %.0f)",
                 resid_sd, 100 * sd_share, 100 * tail_share, max(resid_vec))

p_resid <- ggplot(resid_df,
                  aes(x = resid, y = biome, fill = biome)) +
    geom_vline(xintercept = 0, linewidth = 0.4, colour = "black") +
    ggridges::geom_density_ridges(
        scale = 2.2, rel_min_height = 0.005,
        colour = "grey30", linewidth = 0.25, alpha = 0.85
    ) +
    geom_text(
        data = biome_resid_sd,
        aes(x = RESID_XLIM[2], y = biome,
            label = sprintf("SD %.2f  (n %s)",
                            residual_sd, format(n_obs, big.mark = ","))),
        inherit.aes = FALSE, hjust = 1, vjust = -0.5, size = 2.7,
        colour = "grey25"
    ) +
    scale_fill_manual(values = BIOME_COLORS, guide = "none") +
    scale_y_discrete(limits = rev(BIOME_LEVELS), expand = expansion(mult = c(0.02, 0.18))) +
    coord_cartesian(xlim = RESID_XLIM) +
    labs(
        x = paste0("Residual ", EXPOSURE_LABEL,
                   "\n(after all fixed effects)"),
        y = NULL,
        title = "Identifying variation, by biome",
        subtitle = annot
    ) +
    theme_project(base_size = 11) +
    theme(plot.subtitle = element_text(size = 8, lineheight = 0.95))

# ==============================================================================
# 6. COMPOSITE
# ==============================================================================
composite <- p_decomp + p_resid +
    plot_layout(widths = c(1, 1.6)) +
    plot_annotation(
        tag_levels = "A",
        theme = theme(plot.tag = element_text(face = "bold", size = 16))
    )

# ==============================================================================
# 7. SAVE FIGURE + DATA + CAPTION
# ==============================================================================
base_name  <- "FigS_PM25_variance_decomposition"
output_dir <- file.path(FIGURES, "manuscript", "Supplementary", base_name)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

ggsave(
    plot     = composite,
    filename = file.path(output_dir, paste0(base_name, ".png")),
    width    = 10, height = 5.2, dpi = FIGURE_DPI, bg = "white"
)
cat("\nFigure saved to:",
    file.path(output_dir, paste0(base_name, ".png")), "\n")

# Underlying decomposition table
write.csv(
    decomp,
    file.path(output_dir, paste0(base_name, "_decomposition.csv")),
    row.names = FALSE
)

# Residual distribution summary (full residual vector is too large to ship)
resid_summary <- tibble::tibble(
    n_obs           = n_obs,
    n_municip       = n_municip,
    raw_exposure_sd = raw_sd,
    residual_sd     = resid_sd,
    sd_share        = sd_share,
    total_r2        = cum_r2[length(cum_r2)]
)
write.csv(
    resid_summary,
    file.path(output_dir, paste0(base_name, "_residual_summary.csv")),
    row.names = FALSE
)

# Per-biome residual SD (underlying Panel B)
write.csv(
    biome_resid_sd,
    file.path(output_dir, paste0(base_name, "_residual_sd_by_biome.csv")),
    row.names = FALSE
)

# ---- Caption ----
date_range_full <- "Jan 1, 2003 - Dec 31, 2023"
caption <- paste0(
"Figure S8. Variance decomposition of wildfire-related PM2.5 absorbed by ",
"the fixed-effects structure, Brazil, ", date_range_full, ".\n\n",

"(A) Cumulative share of the variance in the primary exposure (monthly ",
"municipality count of days with wildfire-related PM2.5 > 25 microg/m^3) ",
"absorbed by each fixed-effects block as blocks are added sequentially: ",
"municipality, then state x year, then state x month, then state x ",
"pandemic-phase. Stacked segments give the marginal R^2 contributed by each ",
"block; the total coloured height is the share absorbed by the full ",
"fixed-effects structure and the grey segment is the residual ",
"within-municipality variation that identifies the effect. Shares are from a ",
"pure fixed-effects feols() fit of the exposure on the fixed effects ",
"(no lag covariates).\n\n",

sprintf(paste0(
"(B) Distribution of the residual exposure after partialling out the full ",
"fixed-effects structure, i.e. the identifying within-municipality variation ",
"(n = %s municipality-months across %s municipalities), shown as a ridgeline ",
"plot with one density per IBGE biome. Residuals are taken from the single ",
"global fixed-effects fit in (A) and partitioned by biome, so heights are ",
"comparable across biomes. The x-axis is zoomed to the informative bulk ",
"(%.1f%% of mass lies beyond it, up to a maximum of %.0f days; tail mass is ",
"retained in each density, not dropped). Overall, the residual SD is %.2f ",
"exceedance days, %.0f%% of the raw exposure SD (%.2f days), confirming that ",
"substantial exposure variation survives fixed-effects absorption, ",
"concentrated in the fire-prone Amazonia and Cerrado biomes.\n"),
        format(n_obs, big.mark = ","),
        format(n_municip, big.mark = ","),
        100 * tail_share, max(resid_vec),
        resid_sd, 100 * sd_share, raw_sd)
)
writeLines(caption, file.path(output_dir, paste0(base_name, "_caption.txt")))

cat("\nDecomposition + caption written to:", output_dir, "\n")
