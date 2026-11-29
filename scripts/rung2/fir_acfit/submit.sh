#!/bin/bash
#SBATCH --job-name=gt_acfit
#SBATCH --array=1-32
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=%x_%A_%a.out
# Across-scan profile fit of GaiaTwin rung2_wfe (see FIR_BUNDLE.md). One design point per task.
# The account comes from the command line:  sbatch --account=<account> --array=1 submit.sh
# Trial first (array task 1; compare with the reference in FIR_BUNDLE.md), then --array=2-32.
# JULIA_CHANNEL picks the Julia version (default +1.12.1; fir has +1.12.6).
set -euo pipefail
: "${GT_ROOT:?set GT_ROOT to the GaiaTwin checkout}"; : "${GAIATWIN_DATA:?set GAIATWIN_DATA to the regression data}"
: "${OUT:?set OUT to the output directory}"
export GAIATWIN_EQUAL_SED=1 JULIA_NUM_THREADS=1
cd "$GT_ROOT"
julia "${JULIA_CHANNEL:-+1.12.1}" --project=scripts scripts/rung2/fir_acfit/fit_eval.jl scripts/rung2/fir_acfit/design.csv "$SLURM_ARRAY_TASK_ID" "$OUT"
