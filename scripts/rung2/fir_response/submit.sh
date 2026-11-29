#!/bin/bash
#SBATCH --job-name=gt_resp_fov
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --output=%x_%j.out
# Per-field-of-view response sub-table of rung2_wfe at the behaviour of commit 5231fe3 (see FIR_BUNDLE.md).
#   sbatch --account=<account> scripts/rung2/fir_response/submit.sh
set -euo pipefail
: "${GT_ROOT:?set GT_ROOT to the GaiaTwin checkout (branch refsbc-table)}"; : "${OUT:?set OUT to the output file (.arrow)}"
: "${GAIATWIN_SED:?set GAIATWIN_SED to phoenix or blackbody: the SAME colours as the data being fitted}"
export JULIA_NUM_THREADS=1
cd "$GT_ROOT"
julia "${JULIA_CHANNEL:-+1.12.1}" --project=scripts scripts/rung2/fir_response/export_response_wfe.jl "$OUT"
