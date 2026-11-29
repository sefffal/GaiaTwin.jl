#!/bin/bash
#SBATCH --job-name=gt_allon
#SBATCH --array=1-4
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=%x_%A_%a.out
# Full DR3 scorecard of rung2_wfe with every dormant effect on (see FIR_BUNDLE.md). One scorecard stage per task.
#   sbatch --account=<account> scripts/rung2/fir_allon/submit.sh        (trial: add --array=3 --export=ALL,MODEL=default)
set -euo pipefail
: "${GT_ROOT:?set GT_ROOT to the GaiaTwin checkout (branch rung2-optics)}"; : "${GAIATWIN_DATA:?set GAIATWIN_DATA to the regression data}"
: "${GAIATWIN_SPECLIB:?}"; : "${GAIATWIN_PASSBANDS:?}"; : "${OUT:?set OUT to the output directory}"
export GAIATWIN_REQUIRE_SED=1 JULIA_NUM_THREADS=1 MODEL="${MODEL:-allon}" STAGE="$SLURM_ARRAY_TASK_ID"
[[ "$MODEL" == "allon" ]] && export GAIATWIN_PSF2D_MAX="${GAIATWIN_PSF2D_MAX:-12000}"
mkdir -p "$OUT"; cd "$GT_ROOT"
julia "${JULIA_CHANNEL:-+1.12.1}" --project=scripts scripts/rung2/scorecard.jl "$OUT/sc_${MODEL}_stage${STAGE}.csv"
