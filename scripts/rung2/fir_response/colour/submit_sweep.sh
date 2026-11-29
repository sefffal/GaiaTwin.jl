#!/bin/bash
#SBATCH --job-name=gt_colour_sweep
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --time=12:00:00
#SBATCH --output=%x_%A_%a.out
# The colour subgrid (colour_sweep.jl): task k = line k of $COMBOS (one "c1:c2" BP-RP pair per line).
#   sbatch --account=<account> --array=1-25 --export=ALL,GT_ROOT=<checkout>,COMBOS=<file>,OUT_DIR=<dir>,GAIATWIN_COMMIT=<sha> submit_sweep.sh
# A pair with the blue node (-0.047) needs ~9000 image tables: GAIATWIN_PSF2D_MAX=9000, HEAP=38G, --mem=44G.
set -euo pipefail
: "${GT_ROOT:?}" "${COMBOS:?}" "${OUT_DIR:?}" "${GAIATWIN_COMMIT:?}"
export JULIA_DEPOT_PATH=/scratch/$USER/julia_depot GAIATWIN_SPECLIB=<project-data>/spectral-libs/phoenix-aces-cat
export GAIATWIN_PASSBANDS=<project-data>/spectral-libs/gaia-passbands GAIATWIN_SED=phoenix GAIATWIN_REQUIRE_SED=1
export OPENBLAS_NUM_THREADS=1 JULIA_PKG_GC_AUTO=false COLOUR_AXIS=bprp GAIATWIN_PSF2D_MAX=${GAIATWIN_PSF2D_MAX:-4500}
mkdir -p "$OUT_DIR"; cd "$GT_ROOT"
/usr/bin/time -v julia +1.12 -t 4 --heap-size-hint=${HEAP:-16G} --project=scripts scripts/rung2/fir_response/colour/colour_sweep.jl "$OUT_DIR" "$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$COMBOS")"
