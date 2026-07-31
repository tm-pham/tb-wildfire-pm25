# ============================================================================ #
# Package loading
# ---------------------------------------------------------------------------- #
# Packages are not installed automatically. Anything missing is reported by
# name so it can be installed in one call.
# ============================================================================ #

# Attached on startup: needed to source code/functions/ and run the scripts.
attached_packages <- c(
    "arrow",
    "colorspace",
    "cowplot",
    "curl",
    "data.table",
    "dplyr",
    "fixest",
    "geobr",
    "ggplot2",
    "ggthemes",
    "here",
    "lubridate",
    "mgcv",
    "patchwork",
    "purrr",
    "scales",
    "sf",
    "splines",
    "tibble",
    "tidyr"
)

# Needed, but only ever called as pkg::fun(). Deliberately NOT attached:
# MASS::select() would mask dplyr::select().
namespaced_packages <- c(
    "MASS",
    "matrixStats",
    "stringr"
)

# Loaded only where used, so a missing one is a warning rather than an error:
#   Rcpp        compiles code/functions/row_quantile_fast.cpp when the lag
#               helpers first build a rolling-quantile lag. Needs a working C++
#               toolchain, but is not required to redraw the figures.
#   spdep       Moran's I by distance band in spatial_diagnostics.R, used to
#               choose the Conley cutoff.
#   flextable,
#   officer     Table 1 .docx export; the .csv and .rds outputs are written
#               regardless.
#   readxl      reads the IBGE population workbook in the data-preparation
#               step.
#   terra,
#   exactextractr
#               area-weighted zonal extraction of the GFED PM2.5 grids in the
#               data-preparation step. Both need system GDAL/PROJ, so they are
#               not required just to redraw the figures.
optional_packages <- c(
    "Rcpp",
    "spdep",
    "flextable",
    "officer",
    "readxl",
    "terra",
    "exactextractr"
)

required_packages <- c(attached_packages, namespaced_packages)

missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
    stop(
        "Missing required R packages: ",
        paste(missing_packages, collapse = ", "),
        "\nInstall with: install.packages(c(",
        paste0('"', missing_packages, '"', collapse = ", "), "))",
        call. = FALSE
    )
}

missing_optional <- optional_packages[
    !vapply(optional_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_optional) > 0) {
    warning(
        "Optional R packages not installed: ",
        paste(missing_optional, collapse = ", "),
        ". Scripts that use them will fail; the main figures will not.",
        call. = FALSE
    )
}

suppressPackageStartupMessages({
    invisible(lapply(attached_packages, library, character.only = TRUE))
})
