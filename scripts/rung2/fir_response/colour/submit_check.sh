#!/bin/bash
#SBATCH --job-name=gt_colour_check
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=01:30:00
#SBATCH --output=%x_%j.out
set -euo pipefail
: "${GT_ROOT:?GaiaTwin response-colour checkout}"
export JULIA_DEPOT_PATH=${JULIA_DEPOT_PATH:-/scratch/$USER/julia_depot}
export GAIATWIN_SPECLIB=${GAIATWIN_SPECLIB:?set GAIATWIN_SPECLIB}
export GAIATWIN_PASSBANDS=${GAIATWIN_PASSBANDS:?set GAIATWIN_PASSBANDS}
export GAIATWIN_SED=phoenix GAIATWIN_REQUIRE_SED=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 JULIA_PKG_GC_AUTO=false
cd "$GT_ROOT"
/usr/bin/time -v julia +1.12 --heap-size-hint=10G --project=scripts "$@"
