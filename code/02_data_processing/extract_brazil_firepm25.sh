#!/bin/bash
# ==============================================================================
# Extract Brazil-extent fire-attributed PM2.5 from GFED global NetCDF files
#
# These files have a "generic" grid type because the time variable is stored
# as string. We fix this by writing a proper grid description file and using
# CDO's -setgrid operator, OR by using index-based selection.
#
# Input:  {YEAR}gfedfirepm25.nc.tar.gz (global, ~1.3 GB each)
# Output: brazil_firepm25_{YEAR}.nc (Brazil bounding box only)
#
# Requirements: cdo, nco (ncks), tar
# Install:
#   Ubuntu/Debian: sudo apt install cdo nco
#   macOS:         brew install cdo nco
#   HPC:           module load cdo nco
# ==============================================================================

# --- Configuration -----------------------------------------------------------
INPUT_DIR="${TB_PROJECT_ROOT:?set TB_PROJECT_ROOT to the repository root}/data/raw/GFED_fire_sourced_PM2.5/Global"   # <-- EDIT: directory with .tar.gz files
OUTPUT_DIR="${TB_PROJECT_ROOT:?set TB_PROJECT_ROOT to the repository root}/data/raw/GFED_fire_sourced_PM2.5/Brazil"            # <-- EDIT: where cropped files go
TEMP_DIR="${OUTPUT_DIR}/tmp"

START_YEAR=2000
END_YEAR=2023

# Brazil bounding box
LON_MIN=-74
LON_MAX=-34
LAT_MIN=-34
LAT_MAX=6

# Grid parameters (from ncdump -h inspection)
# lon: -179.75 to 180.00, step 0.25, nlon=1440
# lat: -90.00 to 90.00, step 0.25, nlat=721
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
    echo "  Ubuntu/Debian: sudo apt install cdo nco"
    echo "  macOS:         brew install cdo nco"
    echo "  HPC:           module load cdo nco"
    exit 1
fi

# --- Compute index ranges for Brazil -----------------------------------------
# Convert lon/lat bounds to 0-based grid indices
# lon index = (lon - lon_first) / lon_step
# lat index = (lat - lat_first) / lat_step
# ncks uses 0-based indices; we need min and max index for each dimension

LON_IDX_MIN=$(echo "($LON_MIN - ($LON_FIRST)) / $LON_STEP" | bc)
LON_IDX_MAX=$(echo "($LON_MAX - ($LON_FIRST)) / $LON_STEP" | bc)
LAT_IDX_MIN=$(echo "($LAT_MIN - ($LAT_FIRST)) / $LAT_STEP" | bc)
LAT_IDX_MAX=$(echo "($LAT_MAX - ($LAT_FIRST)) / $LAT_STEP" | bc)

echo "=============================================="
echo "GFED Fire PM2.5 — Brazil Extraction"
echo "=============================================="
echo "Input dir:  $INPUT_DIR"
echo "Output dir: $OUTPUT_DIR"
echo "Years:      $START_YEAR–$END_YEAR"
echo "Bounding box: lon [${LON_MIN}, ${LON_MAX}], lat [${LAT_MIN}, ${LAT_MAX}]"
echo "Index ranges: lon [${LON_IDX_MIN}, ${LON_IDX_MAX}], lat [${LAT_IDX_MIN}, ${LAT_IDX_MAX}]"
echo ""
echo "Using ncks for index-based spatial cropping"
echo "(bypasses CDO generic grid issue)"
echo "=============================================="
echo ""

# --- Loop over years ---------------------------------------------------------
SUCCESS=0
FAIL=0

for YEAR in $(seq $START_YEAR $END_YEAR); do

    TARFILE="${INPUT_DIR}/${YEAR}gfedfirepm25.nc.tar.gz"
    OUTFILE="${OUTPUT_DIR}/brazil_firepm25_${YEAR}.nc"

    # Skip if output already exists
    if [[ -f "$OUTFILE" ]]; then
        echo "[${YEAR}] Output exists, skipping."
        SUCCESS=$((SUCCESS + 1))
        continue
    fi

    # Check input exists
    if [[ ! -f "$TARFILE" ]]; then
        echo "[${YEAR}] WARNING: Input file not found: $TARFILE"
        FAIL=$((FAIL + 1))
        continue
    fi

    echo -n "[${YEAR}] Extracting archive... "

    # Extract .nc file from tar.gz into temp directory
    tar -xzf "$TARFILE" -C "$TEMP_DIR" 2>/dev/null

    # Find the extracted .nc file
    NC_FILE=$(find "$TEMP_DIR" -name "*.nc" -type f | head -n 1)

    if [[ -z "$NC_FILE" ]]; then
        echo "FAILED (no .nc file found in archive)"
        FAIL=$((FAIL + 1))
        rm -rf "${TEMP_DIR:?}"/*
        continue
    fi

    echo -n "cropping to Brazil... "

    # Use ncks (from NCO) for index-based hyperslab extraction
    # ncks -d dim,min,max selects a range along a dimension
    # This works regardless of grid type since it operates on raw indices
    ncks -O \
        -d lon,${LON_IDX_MIN},${LON_IDX_MAX} \
        -d lat,${LAT_IDX_MIN},${LAT_IDX_MAX} \
        "$NC_FILE" "$OUTFILE" 2>/dev/null

    if [[ $? -eq 0 && -f "$OUTFILE" ]]; then
        IN_SIZE=$(du -h "$NC_FILE" | cut -f1)
        OUT_SIZE=$(du -h "$OUTFILE" | cut -f1)
        echo "done (${IN_SIZE} → ${OUT_SIZE})"
        SUCCESS=$((SUCCESS + 1))
    else
        echo "FAILED (ncks error)"
        FAIL=$((FAIL + 1))
        rm -f "$OUTFILE"
    fi

    # Clean up extracted file
    rm -rf "${TEMP_DIR:?}"/*

done

# --- Clean up ----------------------------------------------------------------
rmdir "$TEMP_DIR" 2>/dev/null

echo ""
echo "=============================================="
echo "Complete: ${SUCCESS} succeeded, ${FAIL} failed"
echo "Output files in: $OUTPUT_DIR"
echo "=============================================="
