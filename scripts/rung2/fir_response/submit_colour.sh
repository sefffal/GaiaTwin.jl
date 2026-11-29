#!/bin/bash
#SBATCH --job-name=gt_resp_colour
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=12:00:00
#SBATCH --output=%x_%A_%a.out
# Colour-branch base response table (export_response_colour.jl). Task id k -> G index 1 + (k-1) % 25, dG chunk 1 + (k-1) ÷ 25 of NCHUNK.
#   trial: sbatch --account=<account> --time=01:30:00 --array=1-6 --export=ALL,TRIAL=1 submit_allon.sh (TRIAL_G per task from TRIAL_GS)
#   full:  sbatch --account=<account> --array=1-$((25*NCHUNK)) --export=ALL,NCHUNK=<n>,OUT_DIR=<dir> submit_allon.sh
set -euo pipefail
: "${GT_ROOT:?GaiaTwin response-colour checkout}"
export JULIA_DEPOT_PATH=${JULIA_DEPOT_PATH:-/scratch/$USER/julia_depot}
export GAIATWIN_SPECLIB=${GAIATWIN_SPECLIB:?set GAIATWIN_SPECLIB}
export GAIATWIN_PASSBANDS=${GAIATWIN_PASSBANDS:?set GAIATWIN_PASSBANDS}
export GAIATWIN_SED=phoenix GAIATWIN_REQUIRE_SED=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 JULIA_PKG_GC_AUTO=false
export GAIATWIN_COMMIT=${GAIATWIN_COMMIT:-$(git -C "$GT_ROOT" rev-parse --short HEAD)}
cd "$GT_ROOT"
J="julia +1.12 --heap-size-hint=10G --project=scripts scripts/rung2/fir_response/export_response_colour.jl"
k=$SLURM_ARRAY_TASK_ID
if [[ -n "${TRIAL:-}" ]]; then
    IFS=':' read -ra GS <<< "${TRIAL_GS:?}"
    TRIAL_G=${GS[$((k-1))]} /usr/bin/time -v $J trial
else
    gi=$(( 1 + (k-1) % 25 )); ch=$(( 1 + (k-1) / 25 ))
    f="$OUT_DIR/resp_colour_G$(printf '%02d' $gi)_c$(printf '%02d' $ch).arrow"
    [[ -s "$f" ]] && { echo "exists: $f"; exit 0; }
    /usr/bin/time -v $J "$f.tmp" $gi $ch ${NCHUNK:?} && mv "$f.tmp" "$f"
fi
