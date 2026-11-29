#!/bin/bash
#SBATCH --job-name=gt_mp_transit
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=03:00:00
#SBATCH --output=%x_%A_%a.out
# Per-transit multi-peak probability on the v3gridG22 grid, same streams as the response table (export_mp_transit.jl).
# One task per (G node, dG chunk): task id = (gi - 1) * NCHUNK + chunk.
#   trial:  sbatch --account=<account> --time=00:30:00 --export=ALL,TRIAL_REF=<table.arrow> submit_mp_transit.sh
#   full:   sbatch --account=<account> --array=1-200 submit_mp_transit.sh          (NCHUNK = 8)
set -euo pipefail
: "${GT_ROOT:?set GT_ROOT to the GaiaTwin checkout whose scripts/ environment runs the model (5231fe3 behaviour)}"
: "${MP_SCRIPT:?set MP_SCRIPT to export_mp_transit.jl}"
: "${GAIATWIN_SPECLIB:?set GAIATWIN_SPECLIB}"; : "${GAIATWIN_PASSBANDS:?set GAIATWIN_PASSBANDS}"
export GAIATWIN_SED=phoenix GAIATWIN_REQUIRE_SED=1 JULIA_NUM_THREADS=1
NCHUNK=${NCHUNK:-8}
cd "$GT_ROOT"
J="julia ${JULIA_CHANNEL:-+1.12} --project=scripts $MP_SCRIPT"
if [[ -n "${TRIAL_REF:-}" ]]; then
    $J trial "$TRIAL_REF"
else
    : "${OUT_DIR:?set OUT_DIR}"
    id=$SLURM_ARRAY_TASK_ID; gi=$(( (id - 1) / NCHUNK + 1 )); ch=$(( (id - 1) % NCHUNK + 1 ))
    $J "$OUT_DIR/mp_transit_G$(printf '%02d' $gi)_c$ch.arrow" $gi $ch $NCHUNK
fi
