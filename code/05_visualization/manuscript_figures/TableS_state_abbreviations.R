# ============================================================================ #
# Project: TB air pollution
# Author: Thi Mui Pham
# Created: 2026-06-14
# Title: Supplementary table — Brazilian state abbreviations and full names
# ---------------------------------------------------------------------------- #
# Description:
# Reference supplementary table mapping the two-letter state abbreviations used
# throughout the figures and tables to the full state names. Built from the
# canonical `state_table` (code/00_config/georeference.R), which is ordered
# North -> South (West -> East) and blocked into the five IBGE macro-regions.
# States are grouped by macro-region with bolded section-header rows, mirroring
# the layout of TableS1_PM25_summary_by_state.R.
#
# Output (TABLES/manuscript/TableS_states/):
#   TableS_state_abbreviations.{csv,rds,docx}
# ============================================================================ #

# Setup ------------------------------------------------------------------------
source(here::here("00_config/init.R"))

# ==============================================================================
# 1. Assign each state to its IBGE macro-region
# ==============================================================================
# These blocks reproduce the blank-line groupings in georeference.R, i.e. the
# five official IBGE macro-regions. Within each region the canonical
# North->South ordering of `state_table` is preserved.
region_members <- list(
    "North"        = c("AC", "AM", "RR", "RO", "PA", "AP", "TO"),
    "Northeast"    = c("MA", "PI", "CE", "RN", "PB", "PE", "AL", "SE", "BA"),
    "Central-West" = c("MT", "MS", "GO", "DF"),
    "Southeast"    = c("MG", "ES", "RJ", "SP"),
    "South"        = c("PR", "SC", "RS")
)

region_lookup <- stack(region_members)                 # values, ind (factor)
region_of <- setNames(as.character(region_lookup$ind), region_lookup$values)

states <- state_table %>%
    transmute(
        region       = region_of[abbrev_state],
        abbreviation = abbrev_state,
        state        = name_state
    ) %>%
    mutate(region = factor(region, levels = names(region_members))) %>%
    arrange(region)

# ==============================================================================
# 2. Build the formatted table (region section-header rows + state rows)
# ==============================================================================
# Section-header row: region name in the abbreviation column, empty state cell.
header_row <- function(label) {
    tibble::tibble(abbreviation = label, state = "")
}

table_states <- purrr::map_dfr(
    levels(states$region),
    function(reg) {
        dplyr::bind_rows(
            header_row(reg),
            states %>%
                filter(region == reg) %>%
                select(abbreviation, state)
        )
    }
)

# ==============================================================================
# 3. Write CSV + RDS + DOCX
# ==============================================================================
out_dir <- file.path(TABLES, "manuscript", "TableS_states")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

out_csv <- file.path(out_dir, "TableS_state_abbreviations.csv")
write.csv(table_states, out_csv, row.names = FALSE, fileEncoding = "UTF-8")

out_rds <- file.path(out_dir, "TableS_state_abbreviations.rds")
saveRDS(table_states, out_rds)

# ---- DOCX (flextable + officer) ----
# Section-header rows are those with an empty state cell.
header_rows <- which(table_states$state == "")

ft <- flextable::flextable(table_states) |>
    flextable::set_header_labels(
        abbreviation = "Abbreviation",
        state        = "State") |>
    flextable::bold(i = header_rows, j = 1, part = "body") |>
    flextable::bold(part = "header") |>
    flextable::align(j = 1, align = "left", part = "all") |>
    flextable::align(j = 2, align = "left", part = "all") |>
    flextable::padding(padding.top = 1, padding.bottom = 1, part = "all") |>
    flextable::fontsize(size = 9, part = "all") |>
    flextable::font(fontname = "Times New Roman", part = "all") |>
    flextable::border_remove() |>
    flextable::hline_top(border = officer::fp_border(width = 1.2),
                         part = "header") |>
    flextable::hline_bottom(border = officer::fp_border(width = 1.2),
                            part = "header") |>
    flextable::hline_bottom(border = officer::fp_border(width = 1.2),
                            part = "body") |>
    flextable::autofit()

out_docx <- file.path(out_dir, "TableS_state_abbreviations.docx")

title <- paste0(
    "Table S. Abbreviations and full names of the 27 Brazilian federative ",
    "units (states and the Federal District).")
caption <- paste0(
    "Two-letter abbreviations are the official IBGE codes used throughout the ",
    "figures and tables of this manuscript. States are grouped by IBGE ",
    "macro-region (North, Northeast, Central-West, Southeast, South) and ",
    "ordered approximately North to South within each region; the Federal ",
    "District (DF) is listed under the Central-West region.")

title_fp   <- officer::fp_text(font.family = "Times New Roman",
                               font.size = 11, bold = TRUE)
caption_fp <- officer::fp_text(font.family = "Times New Roman",
                               font.size = 10)
title_par   <- officer::fpar(officer::ftext(title,   prop = title_fp))
caption_par <- officer::fpar(officer::ftext(caption, prop = caption_fp))

doc <- officer::read_docx() |>
    officer::body_add_fpar(title_par) |>
    officer::body_add_fpar(caption_par) |>
    flextable::body_add_flextable(value = ft)
print(doc, target = out_docx)

# ==============================================================================
# 4. Console report
# ==============================================================================
cat("\n✓ State-abbreviation table written to:\n",
    "  ", out_csv,  "\n",
    "  ", out_rds,  "\n",
    "  ", out_docx, "\n", sep = "")
print(table_states, n = Inf)
