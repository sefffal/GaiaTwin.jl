#!/bin/bash
#SBATCH --job-name=gt_resp_rev
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=%x_%A_%a.out
# Reverse response columns (reverse_sweep.jl). Task k -> G index 1 + (k-1) % 24, dG chunk 1 + (k-1) ÷ 24 of NCHUNK.
#   trial: sbatch --account=<account> --time=01:00:00 --array=1 --export=ALL,GT_ROOT=<checkout>,TRIAL=1,TRIAL_G=5.5:13:19 submit_reverse.sh
#   full:  sbatch --account=<account> --array=1-$((24*NCHUNK)) --export=ALL,GT_ROOT=<checkout>,NCHUNK=<n>,OUT_DIR=<dir> submit_reverse.sh
set -euo pipefail
: "${GT_ROOT:?GaiaTwin response-colour checkout}"
export JULIA_DEPOT_PATH=${JULIA_DEPOT_PATH:-/scratch/$USER/julia_depot}
export GAIATWIN_SPECLIB=${GAIATWIN_SPECLIB:?set GAIATWIN_SPECLIB}
export GAIATWIN_PASSBANDS=${GAIATWIN_PASSBANDS:?set GAIATWIN_PASSBANDS}
export GAIATWIN_SED=phoenix GAIATWIN_REQUIRE_SED=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 JULIA_PKG_GC_AUTO=false
: "${GAIATWIN_COMMIT:?the GaiaTwin commit of GT_ROOT (not a git checkout on fir)}"
cd "$GT_ROOT"
J="julia +1.12 --heap-size-hint=5G --project=scripts scripts/rung2/fir_response/reverse/reverse_sweep.jl"
k=$SLURM_ARRAY_TASK_ID
if [[ -n "${TRIAL:-}" ]]; then
    /usr/bin/time -v $J trial
else
    gi=$(( 1 + (k-1) % 24 )); ch=$(( 1 + (k-1) / 24 ))
    f="$OUT_DIR/rev_G$(printf '%02d' $gi)_c$(printf '%02d' $ch).arrow"
    [[ -s "$f" ]] && { echo "exists: $f"; exit 0; }
    /usr/bin/time -v $J "$f.tmp" $gi $ch ${NCHUNK:?} && mv "$f.tmp" "$f"
fi
