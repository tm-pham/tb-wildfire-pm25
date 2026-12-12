#!/bin/bash
# ==============================================================================
# Generic SLURM job for one model fit (template).
#
# The long penalized distributed-lag fits were run on a SLURM cluster, one fit
# per job. Each job runs one R script from code/ with its settings passed as
# environment variables, for example:
#   sbatch --job-name=thr15 \
#          --export=ALL,RSCRIPT=04_analysis/threshold/01_spline_DLM/run_spline_threshold_penalized.R,THRESHOLD=15 \
#          code/00_chpc_scripts/run_fit.slurm
# The README lists the script and settings of every analysis.
#
# Set the partition, account and limits for your cluster. A national
# municipality-level fit needs about 50-110 GB of memory and runs for 6 h
# (Apple M4 Pro) to 40 h (older cluster nodes) with nthreads = 1.
# TB_PROJECT_ROOT is the repository root (code + data). TB_OUTPUT_ROOT is where
# output/ is written (defaults to TB_PROJECT_ROOT).
# ==============================================================================
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=110G
#SBATCH --time=72:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
##SBATCH --partition=<partition>
##SBATCH --account=<account>

set -euo pipefail

: "${RSCRIPT:?RSCRIPT not set (pass via sbatch --export)}"
: "${TB_PROJECT_ROOT:?set TB_PROJECT_ROOT to the repository root}"
export TB_OUTPUT_ROOT="${TB_OUTPUT_ROOT:-${TB_PROJECT_ROOT}}"
export PM25_SOURCE="${PM25_SOURCE:-GFED_fire}"

echo "Job ${SLURM_JOB_ID:-local} (${SLURM_JOB_NAME:-}) on $(hostname), started $(date)"
echo "Script: ${RSCRIPT}"
env | grep -E '^(PM25_SOURCE|BAC_RULE|THRESHOLD|RUN_STAGE_C|STAGE_B_REF_RUN|DROP_GENEXPERT|EXCLUDE_NEVER_EXPOSED|MIGRATION_SPEC|SEASON_SPLIT|LOCAL_FIRE_SCALE|DISTANT_SEED|MAX_LAG|SEX_FIT_ORDER)=' || true

# module load R   # if your cluster uses environment modules
R --version | head -1

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

# here::here() roots at code/ (code.Rproj), so launch from there.
# source() parses the whole script before it runs.
cd "${TB_PROJECT_ROOT}/code"
Rscript -e "source('${RSCRIPT}')"

echo "Job finished: $(date)"
