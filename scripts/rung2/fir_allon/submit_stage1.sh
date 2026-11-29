#!/bin/bash
#SBATCH --job-name=gt_allon_s1
#SBATCH --array=1-18
#SBATCH --cpus-per-task=1
#SBATCH --mem=40G
#SBATCH --time=04:00:00
#SBATCH --output=%x_%A_%a.out
# Stage 1 (R1, R2, R4) of the all-on scorecard as 18 independent, resumable chunks (see FIR_BUNDLE.md).
# Tasks 1-2: R1 sample, chunks 1-2 of 2. Tasks 3-18: R2/R4 sample, chunks 1-16 of 16 (contiguous in temperature).
#   sbatch --account=<account> scripts/rung2/fir_allon/submit_stage1.sh        (trial: --array=10 --time=01:30:00)
set -euo pipefail
: "${GT_ROOT:?set GT_ROOT to the GaiaTwin checkout (branch rung2-optics)}"; : "${GAIATWIN_DATA:?set GAIATWIN_DATA to the regression data}"
: "${GAIATWIN_SPECLIB:?}"; : "${GAIATWIN_PASSBANDS:?}"; : "${OUT:?set OUT to the output directory}"
export GAIATWIN_REQUIRE_SED=1 JULIA_NUM_THREADS=1 MODEL="${MODEL:-allon}" GAIATWIN_PSF2D_MAX="${GAIATWIN_PSF2D_MAX:-15000}"
T=$SLURM_ARRAY_TASK_ID; cd "$GT_ROOT"
if (( T <= 2 )); then PART=r1; K=$T; N=2; else PART=r2; K=$((T - 2)); N=16; fi
julia "${JULIA_CHANNEL:-+1.12.1}" --project=scripts scripts/rung2/stage1_chunk.jl "$OUT/stage1_$MODEL" $PART $K $N
