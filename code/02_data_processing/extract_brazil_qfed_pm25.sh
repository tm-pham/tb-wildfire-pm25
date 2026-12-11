#!/bin/bash
# ==============================================================================
# Extract Brazil-extent fire-attributed PM2.5 from QFED NetCDF files
#
# Mirrors extract_brazil_firepm25.sh (GFED). The QFED bundle is distributed as
# a single zip archive. Once unzipped, the layout is assumed to be yearly
# global NetCDFs (same shape as GFED's Global/ folder) — one .nc or .tar.gz
# per year, containing a global 0.25° daily PM2.5 grid. If the zip already
# contains Brazil-cropped files, nothing needs to be done; this script is a
# no-op in that case.
#
# NOTE on assumptions (verify after unzipping):
#   - Input files are named like qfed_firepm25_{YEAR}.nc (or .nc.tar.gz).
#     Adjust INPUT_PATTERN below if the actual names differ.
#   - Grid is global 0.25° lon/lat (identical to GFED). If QFED uses a
#     different resolution, update LON_FIRST/LON_STEP/LAT_FIRST/LAT_STEP.
#
# Input:  {YEAR}qfedfirepm25.nc.tar.gz OR qfed_firepm25_{YEAR}.nc (Global)
# Output: brazil_qfed_firepm25_{YEAR}.nc (Brazil bounding box only)
#
# Requirements: cdo, nco (ncks), tar, unzip
# Install:
#   macOS:         brew install cdo nco
#   Ubuntu/Debian: sudo apt install cdo nco
#   HPC:           module load cdo nco
# ==============================================================================

# --- Configuration -----------------------------------------------------------
QFED_ROOT="${TB_PROJECT_ROOT:?set TB_PROJECT_ROOT to the repository root}/data/raw/QFED_fire_sourced_PM2.5"
INPUT_DIR="${QFED_ROOT}/Global"
OUTPUT_DIR="${QFED_ROOT}/Brazil"
TEMP_DIR="${OUTPUT_DIR}/tmp"

# Adjust if filename pattern differs (e.g. "qfed_firepm25_YEAR.nc" vs
# "YEARqfedfirepm25.nc.tar.gz"). The loop below tries both.
TAR_PATTERN="YEARqfedfirepm25.nc.tar.gz"
NC_PATTERN="qfed_firepm25_YEAR.nc"

START_YEAR=2000
END_YEAR=2023

# Brazil bounding box (same as GFED)
LON_MIN=-74
LON_MAX=-34
LAT_MIN=-34
LAT_MAX=6

# Grid parameters (ASSUMED same as GFED — verify with `ncdump -h` on a QFED file)
# lon: -179.75 to 180.00, step 0.25, nlon=1440
# lat: -90.00 to 90.00,   step 0.25, nlat=721
LON_FIRST=-179.75
LON_STEP=0.25
LAT_FIRST=-90.0
LAT_STEP=0.25

# --- Setup -------------------------------------------------------------------
mkdir -p "$OUTPUT_DIR" "$TEMP_DIR"

# Check for required tools
MISSING=0
for tool in cdo ncks; do
    if ! command -v "$tool" &> /dev/null; then
        echo "ERROR: $tool not found."
        MISSING=1
    fi
done
if [[ $MISSING -eq 1 ]]; then
    echo "Install missing tools:"
    echo "  macOS:         brew install cdo nco"
    echo "  Ubuntu/Debian: sudo apt install cdo nco"
    echo "  HPC:           module load cdo nco"
    exit 1
fi

# --- If the zip is still present and no Global/ folder exists, unzip it -----
ZIP_FILE=$(find "$QFED_ROOT" -maxdepth 1 -name "*.zip" -type f | head -n 1)
if [[ -n "$ZIP_FILE" && ! -d "$INPUT_DIR" ]]; then
    echo "Found zip: $ZIP_FILE"
    echo "Unzipping into $QFED_ROOT ..."
    unzip -q "$ZIP_FILE" -d "$QFED_ROOT"
    echo "Contents after unzip:"
    ls -la "$QFED_ROOT"
fi

if [[ ! -d "$INPUT_DIR" ]]; then
    echo "ERROR: Expected $INPUT_DIR to exist after unzip."
    echo "  Inspect $QFED_ROOT and update INPUT_DIR in this script to match."
    exit 1
fi

# --- Compute index ranges for Brazil -----------------------------------------
LON_IDX_MIN=$(echo "($LON_MIN - ($LON_FIRST)) / $LON_STEP" | bc)
LON_IDX_MAX=$(echo "($LON_MAX - ($LON_FIRST)) / $LON_STEP" | bc)
LAT_IDX_MIN=$(echo "($LAT_MIN - ($LAT_FIRST)) / $LAT_STEP" | bc)
LAT_IDX_MAX=$(echo "($LAT_MAX - ($LAT_FIRST)) / $LAT_STEP" | bc)

echo "=============================================="
echo "QFED Fire PM2.5 — Brazil Extraction"
echo "=============================================="
echo "Input dir:  $INPUT_DIR"
echo "Output dir: $OUTPUT_DIR"
echo "Years:      $START_YEAR–$END_YEAR"
echo "Bounding box: lon [${LON_MIN}, ${LON_MAX}], lat [${LAT_MIN}, ${LAT_MAX}]"
echo "Index ranges: lon [${LON_IDX_MIN}, ${LON_IDX_MAX}], lat [${LAT_IDX_MIN}, ${LAT_IDX_MAX}]"
echo "=============================================="
echo ""

# --- Loop over years ---------------------------------------------------------
SUCCESS=0
FAIL=0

for YEAR in $(seq $START_YEAR $END_YEAR); do

    OUTFILE="${OUTPUT_DIR}/brazil_qfed_firepm25_${YEAR}.nc"

    # Skip if output already exists
    if [[ -f "$OUTFILE" ]]; then
        echo "[${YEAR}] Output exists, skipping."
        SUCCESS=$((SUCCESS + 1))
        continue
    fi

    # Find input file: try tar.gz first, then plain .nc, then anything containing the year.
    TAR_CANDIDATE="${INPUT_DIR}/${TAR_PATTERN/YEAR/$YEAR}"
    NC_CANDIDATE="${INPUT_DIR}/${NC_PATTERN/YEAR/$YEAR}"

    SOURCE_NC=""
    EXTRACTED_FROM_TAR=0

    if [[ -f "$TAR_CANDIDATE" ]]; then
        echo -n "[${YEAR}] Extracting $(basename "$TAR_CANDIDATE")... "
        tar -xzf "$TAR_CANDIDATE" -C "$TEMP_DIR" 2>/dev/null
        SOURCE_NC=$(find "$TEMP_DIR" -name "*.nc" -type f | head -n 1)
        EXTRACTED_FROM_TAR=1
    elif [[ -f "$NC_CANDIDATE" ]]; then
        SOURCE_NC="$NC_CANDIDATE"
        echo -n "[${YEAR}] Using $(basename "$SOURCE_NC")... "
    else
        # Fallback: any .nc or .tar.gz with this year in its name
        SOURCE_NC=$(find "$INPUT_DIR" -maxdepth 1 -name "*${YEAR}*.nc" -type f | head -n 1)
        if [[ -z "$SOURCE_NC" ]]; then
            TAR_FALLBACK=$(find "$INPUT_DIR" -maxdepth 1 -name "*${YEAR}*.tar.gz" -type f | head -n 1)
            if [[ -n "$TAR_FALLBACK" ]]; then
                echo -n "[${YEAR}] Extracting $(basename "$TAR_FALLBACK")... "
                tar -xzf "$TAR_FALLBACK" -C "$TEMP_DIR" 2>/dev/null
                SOURCE_NC=$(find "$TEMP_DIR" -name "*.nc" -type f | head -n 1)
                EXTRACTED_FROM_TAR=1
            fi
        fi
    fi

    if [[ -z "$SOURCE_NC" || ! -f "$SOURCE_NC" ]]; then
        echo "[${YEAR}] WARNING: No matching input file found in $INPUT_DIR"
        FAIL=$((FAIL + 1))
        continue
    fi

    echo -n "cropping to Brazil... "

    ncks -O \
        -d lon,${LON_IDX_MIN},${LON_IDX_MAX} \
        -d lat,${LAT_IDX_MIN},${LAT_IDX_MAX} \
        "$SOURCE_NC" "$OUTFILE" 2>/dev/null

    if [[ $? -eq 0 && -f "$OUTFILE" ]]; then
        IN_SIZE=$(du -h "$SOURCE_NC" | cut -f1)
        OUT_SIZE=$(du -h "$OUTFILE" | cut -f1)
        echo "done (${IN_SIZE} → ${OUT_SIZE})"
        SUCCESS=$((SUCCESS + 1))
    else
        echo "FAILED (ncks error)"
        FAIL=$((FAIL + 1))
        rm -f "$OUTFILE"
    fi

    # Clean up extracted files (if any)
    if [[ $EXTRACTED_FROM_TAR -eq 1 ]]; then
        rm -rf "${TEMP_DIR:?}"/*
    fi

done

# --- Clean up ----------------------------------------------------------------
rmdir "$TEMP_DIR" 2>/dev/null

echo ""
echo "=============================================="
echo "Complete: ${SUCCESS} succeeded, ${FAIL} failed"
echo "Output files in: $OUTPUT_DIR"
echo "=============================================="
