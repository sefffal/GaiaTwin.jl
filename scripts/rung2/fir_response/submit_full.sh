#!/bin/bash
#SBATCH --job-name=gt_resp_full
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=%x_%A_%a.out
# FULL per-field-of-view response table of rung2_wfe (behaviour of commit 5231fe3); see FIR_BUNDLE_FULL.md.
#   trial (one task):  sbatch --account=<account> --time=00:30:00 --export=ALL,TRIAL_REF=<sub.arrow> scripts/rung2/fir_response/submit_full.sh
#   full table:        sbatch --account=<account> --array=1-25 scripts/rung2/fir_response/submit_full.sh
set -euo pipefail
: "${GT_ROOT:?set GT_ROOT to the GaiaTwin checkout (branch refsbc-table)}"
: "${GAIATWIN_SPECLIB:?set GAIATWIN_SPECLIB to the phoenix-aces-cat directory}"; : "${GAIATWIN_PASSBANDS:?set GAIATWIN_PASSBANDS to the gaia-passbands directory}"
export GAIATWIN_SED=phoenix GAIATWIN_REQUIRE_SED=1 JULIA_NUM_THREADS=1
cd "$GT_ROOT"
J="julia ${JULIA_CHANNEL:-+1.12.1} --project=scripts scripts/rung2/fir_response/export_response_wfe_full.jl"
if [[ -n "${TRIAL_REF:-}" ]]; then
    $J trial "$TRIAL_REF"
else
    : "${OUT_DIR:?set OUT_DIR to the output directory (on scratch)}"
    $J "$OUT_DIR/resp_wfe_full_G$(printf '%02d' "$SLURM_ARRAY_TASK_ID").arrow" "$SLURM_ARRAY_TASK_ID"
fi
