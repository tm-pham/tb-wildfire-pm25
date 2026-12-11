# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Title: Fig S - Proportion of bacteriologically-confirmed TB cases among
#        notified cases, under both sensitivity-analysis confirmation rules
# ---------------------------------------------------------------------------- #
# Description:
#   Descriptive companion to FigS_bac_confirmed_sensitivity.R. Shows the annual
#   share of bacteriologically-confirmed cases among notified TB cases, Brazil
#   overall and by state, 2003-2023, under the two rules used in the
#   sensitivity analyses (reviewer comment R2-3):
#
#     Culture or Xpert        = positive sputum culture (CULTURA_ES == 1)
#                             | positive other-material culture (CULTURA_OU == 1)
#                             | rapid molecular Xpert MTB/RIF detectable
#                               (TEST_MOLEC in {1,2})
#     Culture, Xpert or smear = the above
#                             | positive sputum smear, 1st sample (BACILOSC_E == 1)
#                             | positive smear of other material (BACILOSC_O == 1)
#
#     (A) Brazil overall: case-weighted national share (sum of confirmed cases
#         divided by sum of notified cases each year).
#     (B) By state: small-multiple time series, one panel per state.
#
#   The rules match BAC_INCLUDE_FIELDS in 09_prepare_bac_confirmed_panel_data.R.
#   As in that script: new and relapse cases only (TB_ENTRY_TYPES), NA on a
#   confirmation field is treated as "not confirmed" (conservative), municipality
#   is coalesce_municip(ID_MN_RESI, ID_MUNIC_2, ID_MUNICIP), and the case date is
#   the diagnosis date (DT_DIAG). BACILOS_E2 is excluded from both rules (v4-only
#   field that drops to ~0 from 2015).
#
# Output (OUTPUT_DIR; default FIGURES/manuscript/Supplementary/FigS_bac_confirmed):
#   FigS_bac_confirmed_proportion.{pdf,png}
#   FigS_bac_confirmed_proportion_brazil.csv  (one row per rule x year)
#   FigS_bac_confirmed_proportion_state.csv   (one row per rule x state x year)
#   FigS_bac_confirmed_proportion_caption.txt
# ============================================================================ #

source(here::here("00_config/init.R"))
suppressPackageStartupMessages(library(patchwork))

# ==============================================================================
# CONFIGURATION
# ==============================================================================
# Confirmation rules -- keep in sync with BAC_INCLUDE_FIELDS in
# 09_prepare_bac_confirmed_panel_data.R.
RULE_CULTURE_XPERT <- "Culture or Xpert"
RULE_SMEAR         <- "Culture, Xpert or smear"
BAC_RULES <- setNames(
  list(c("CULTURA_ES", "CULTURA_OU", "TEST_MOLEC"),
       c("CULTURA_ES", "CULTURA_OU", "TEST_MOLEC", "BACILOSC_E", "BACILOSC_O")),
  c(RULE_CULTURE_XPERT, RULE_SMEAR)
)

if (!exists("YEAR_START")) YEAR_START <- 2003
if (!exists("YEAR_END"))   YEAR_END   <- 2023
if (!exists("OUTPUT_DIR")) OUTPUT_DIR <- file.path(FIGURES, "manuscript",
                                                   "Supplementary",
                                                   "FigS_bac_confirmed")

panel_file <- file.path(DATA_PROCESSED, "panel_regression_data",
                        "brazil_tb_pm25_GFED_fire_collapsed_analysis_data.rds")

# Teal = culture/Xpert, as for the bac-confirmed curve in
# FigS_bac_confirmed_sensitivity.R. Pair checked for colour-vision separation.
RULE_COLORS <- setNames(c(COLOR_HIGHLIGHT, "#6A3D9A"), names(BAC_RULES))
RULE_SHAPES <- setNames(c(21, 24), names(BAC_RULES)) # fillable: white fill, colored outline

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 1. LOAD RAW TB DATA, RESTRICT SAMPLE, FLAG CONFIRMATION UNDER EACH RULE
# ==============================================================================
analytic_codes <- unique(as.numeric(as.character(readRDS(panel_file)$code_municip)))
cat(sprintf("Analytic sample: %d municipalities\n", length(analytic_codes)))

tb <- readRDS(TB_DATA)
tb <- tb[as.character(tb$TRATAMENTO) %in% TB_ENTRY_TYPES, ]
tb <- tb %>%
  mutate(
    diag_date    = as.Date(DT_DIAG, format = "%Y-%m-%d"),
    year         = as.integer(format(diag_date, "%Y")),
    code_municip = as.numeric(coalesce_municip(ID_MN_RESI, ID_MUNIC_2, ID_MUNICIP))
  ) %>%
  filter(!is.na(diag_date), !is.na(code_municip),
         year >= YEAR_START, year <= YEAR_END,
         code_municip %in% analytic_codes)
tb$code_state <- tb$code_municip %/% 10000

# NA -> not confirmed.
field_positive <- function(field) {
  if (field == "TEST_MOLEC") tb[[field]] %in% c(1, 2)
  else                       (tb[[field]] == 1) %in% TRUE
}
rule_flags <- lapply(BAC_RULES, function(fields) {
  Reduce(`|`, lapply(fields, field_positive))
})

cat(sprintf("New + relapse cases in sample %d-%d: %s\n",
            YEAR_START, YEAR_END, format(nrow(tb), big.mark = ",")))
for (rule in names(rule_flags)) {
  cat(sprintf("  %-24s %s confirmed (%.1f%%)\n", rule,
              format(sum(rule_flags[[rule]]), big.mark = ","),
              100 * mean(rule_flags[[rule]])))
}

# ==============================================================================
# 2. AGGREGATIONS (case-weighted per year, long by rule)
# ==============================================================================
tb_long <- bind_rows(lapply(names(rule_flags), function(rule) {
  data.frame(rule = rule, code_state = tb$code_state, year = tb$year,
             bac_confirmed = rule_flags[[rule]])
})) %>%
  mutate(rule = factor(rule, levels = names(BAC_RULES)))

brazil_ts <- tb_long %>%
  group_by(rule, year) %>%
  summarise(bac_confirmed_cases = sum(bac_confirmed),
            total_cases         = dplyr::n(), .groups = "drop") %>%
  mutate(proportion = bac_confirmed_cases / total_cases)

state_ts <- tb_long %>%
  group_by(rule, code_state, year) %>%
  summarise(bac_confirmed_cases = sum(bac_confirmed),
            total_cases         = dplyr::n(), .groups = "drop") %>%
  left_join(state_table, by = "code_state") %>%
  mutate(proportion = bac_confirmed_cases / total_cases,
         name_state = factor(name_state, levels = sort(unique(name_state))))

# ==============================================================================
# 3. PLOTS (project style: white bg, no grid, black axes, plain non-bold text)
# ==============================================================================
year_breaks <- seq(YEAR_START, YEAR_END, by = 4)

theme_prop <- theme_classic(base_size = 16) +
  theme(
    panel.grid       = element_blank(),
    axis.line        = element_line(colour = "black"),
    axis.title.y     = element_text(size = 17, face = "plain", margin = margin(r = 8)),
    axis.text        = element_text(size = 16, face = "plain"),
    strip.background = element_blank(),
    strip.text       = element_text(size = 15, face = "plain"),
    plot.margin      = margin(10, 12, 6, 12)
  )

y_lab <- "Bacteriologically confirmed\n(% of notified TB cases)"
rule_scales <- list(
  scale_color_manual(values = RULE_COLORS, name = NULL),
  scale_shape_manual(values = RULE_SHAPES, name = NULL)
)

# ---- Panel A: Brazil overall ----
p_brazil <- ggplot(brazil_ts, aes(x = year, y = proportion, color = rule, shape = rule)) +
  geom_line(linewidth = 1.4) +
  geom_point(size = 4, stroke = 1.3, fill = "white") +
  rule_scales +
  scale_x_continuous(breaks = year_breaks, expand = expansion(mult = 0.02)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     breaks = seq(0, 1, by = 0.25), limits = c(0, 1),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = y_lab) +
  theme_prop +
  theme(
    legend.position             = "inside",
    legend.position.inside      = c(0.01, 0.99),
    legend.justification.inside = c(0, 1),
    legend.background           = element_blank(),
    legend.key                  = element_blank(),
    legend.text                 = element_text(size = 16),
    legend.key.height           = unit(0.85, "cm"),
    legend.key.width            = unit(1.1, "cm")
  )

# ---- Panel B: by state ----
p_states <- ggplot(state_ts, aes(x = year, y = proportion, color = rule)) +
  geom_line(linewidth = 1.1) +
  facet_wrap(~ name_state, ncol = 7, axes = "all_x") +
  scale_color_manual(values = RULE_COLORS, guide = "none") +
  scale_x_continuous(breaks = year_breaks[c(1, 3, 5)], expand = expansion(mult = 0.06)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     breaks = seq(0, 1, by = 0.5), limits = c(0, 1),
                     expand = expansion(mult = c(0, 0.04))) +
  labs(x = NULL, y = y_lab) +
  theme_prop +
  theme(axis.text = element_text(size = 14),
        strip.text = element_text(size = 14, face = "plain"),
        strip.clip = "off",
        panel.spacing.x = unit(14, "pt"))

# ==============================================================================
# 4. COMPOSE + SAVE (plain non-bold panel tags; no in-plot titles)
# ==============================================================================
composite <- p_brazil / p_states +
  plot_layout(heights = c(1, 2)) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.tag = element_text(face = "plain", size = 18),
                  plot.background = element_rect(fill = "white", color = NA))
  )

pdf_path <- file.path(OUTPUT_DIR, "FigS_bac_confirmed_proportion.pdf")
png_path <- file.path(OUTPUT_DIR, "FigS_bac_confirmed_proportion.png")
ggsave(pdf_path, composite, width = 15, height = 12, device = cairo_pdf, bg = "white")
ggsave(png_path, composite, width = 15, height = 12, dpi = 300, bg = "white")

# ==============================================================================
# 5. CSV OUTPUTS
# ==============================================================================
write.csv(brazil_ts,
          file.path(OUTPUT_DIR, "FigS_bac_confirmed_proportion_brazil.csv"),
          row.names = FALSE)
write.csv(state_ts[, c("rule", "code_state", "abbrev_state", "name_state", "year",
                       "bac_confirmed_cases", "total_cases", "proportion")],
          file.path(OUTPUT_DIR, "FigS_bac_confirmed_proportion_state.csv"),
          row.names = FALSE)

# ==============================================================================
# 6. CAPTION (results-free: describes the figure and the rules)
# ==============================================================================
caption <- c(
  paste0(
    "Figure S. Annual proportion of bacteriologically confirmed cases among ",
    "notified TB cases (new and relapse) across the analytic sample of Brazilian ",
    "municipalities, Jan 1, ", YEAR_START, " – Dec 1, ", YEAR_END, ", under ",
    "the two case definitions used in the bacteriologically confirmed sensitivity ",
    "analyses. Under the culture or Xpert definition (teal), a case is confirmed ",
    "if it is positive on any of: sputum culture (CULTURA_ES = 1), culture of ",
    "other (extra-pulmonary) material (CULTURA_OU = 1), or the rapid molecular ",
    "Xpert MTB/RIF assay (TEST_MOLEC = detectable, rifampicin-sensitive or ",
    "-resistant). The culture, Xpert or smear definition (purple) additionally ",
    "counts a positive sputum smear on the first sample (BACILOSC_E = 1) or a ",
    "positive smear of other material (BACILOSC_O = 1). Missing values on a ",
    "confirmation field are counted as not confirmed. Aggregation is case-weighted ",
    "(sum of confirmed cases divided by sum of notified cases within each year ",
    "and scope). (A) Brazil overall: national case-weighted proportion by calendar ",
    "year. (B) One small multiple per state, showing the case-weighted proportion ",
    "across municipalities in that state."
  )
)
caption_path <- file.path(OUTPUT_DIR, "FigS_bac_confirmed_proportion_caption.txt")
writeLines(caption, caption_path)

cat("\n==============================================================\n")
cat("Saved:\n  ", paste(c(pdf_path, png_path, caption_path), collapse = "\n  "), "\n")
cat("==============================================================\n")
