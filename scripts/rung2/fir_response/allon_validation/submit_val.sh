#!/bin/bash
#SBATCH --job-name=gt_colour_val
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=%x_%A_%a.out
# The validation simulations (validate_sim.jl) as an array of 40 tasks:
#   sbatch --account=<account> --array=1-40 --export=ALL,GT_ROOT=<checkout>,GEO=<geometry.arrow>,VAL_DIR=<dir> submit_val.sh
set -euo pipefail
: "${GT_ROOT:?GaiaTwin checkout}" "${GEO:?geometry.arrow}" "${VAL_DIR:?output directory}"
export JULIA_DEPOT_PATH=/scratch/$USER/julia_depot GAIATWIN_SPECLIB=<project-data>/spectral-libs/phoenix-aces-cat
export GAIATWIN_PASSBANDS=<project-data>/spectral-libs/gaia-passbands GAIATWIN_SED=phoenix GAIATWIN_REQUIRE_SED=1 OPENBLAS_NUM_THREADS=1 JULIA_PKG_GC_AUTO=false
mkdir -p "$VAL_DIR"; cd "$GT_ROOT"
julia +1.12 --heap-size-hint=12G --project=scripts scripts/rung2/fir_response/allon_validation/validate_sim.jl "$GEO" "$VAL_DIR/val_$SLURM_ARRAY_TASK_ID.arrow" $SLURM_ARRAY_TASK_ID 40
