#!/bin/bash
#SBATCH --job-name=gt_testset
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=24:00:00
#SBATCH --output=%x_%A_%a.out
# One test-set chunk per array task (scripts/testset/run_chunk.jl; README.md "Regenerate"), Julia threads = cores:
# the threads share GaiaTwin's image tables and simulate a cone's catalogue sources in parallel.
#   sbatch --account=<account> --array=0-<NCHUNK-1> --export=ALL,TS_ROOT=...,TS_IN=...,TS_OUT=...,NCHUNK=... slurm_chunk.sh
# With PILOT_IDS="id id ..." (space-separated groups split by ':'), task k runs the k-th group instead of a chunk.
set -euo pipefail
: "${TS_ROOT:?GaiaTwin-testset checkout}"; : "${TS_IN:?inputs dir}"; : "${TS_OUT:?chunk output dir}"
export JULIA_DEPOT_PATH=${JULIA_DEPOT_PATH:-/scratch/$USER/julia_depot}
export GAIATWIN_SPECLIB=${GAIATWIN_SPECLIB:?set GAIATWIN_SPECLIB}
export GAIATWIN_PASSBANDS=${GAIATWIN_PASSBANDS:?set GAIATWIN_PASSBANDS}
export GAIATWIN_REQUIRE_SED=1 OPENBLAS_NUM_THREADS=1 GAIATWIN_PSF2D_MAX=${GAIATWIN_PSF2D_MAX:-20000}
# GaiaTempest's production response table, the colour table (sha256 1ddd7b21...7e019; the neighbours' pull in the parallax
# interim that sizes the cone)
export GAIATEMPEST_RESPONSE_TABLE=${GAIATEMPEST_RESPONSE_TABLE:-/scratch/$USER/simtest3/tables/response_wfe_fov_colour_G22dG15_cv1_mp2_g1_det2_col1_rev1.arrow}
NT=${SLURM_CPUS_PER_TASK:-1}
# TS_JULIA_ARGS: extra julia flags, e.g. --heap-size-hint=105G. The image-table cache is live data (GAIATWIN_PSF2D_MAX
# tables of 2.2 MB each); the hint makes the GC collect the catalogue pass's garbage before the job's memory limit.
K=$SLURM_ARRAY_TASK_ID
cd "$TS_ROOT/scripts/testset"
if [[ -n "${PILOT_IDS:-}" ]]; then
    IFS=':' read -ra G <<< "$PILOT_IDS"
    /usr/bin/time -v julia +1.12 -t $NT ${TS_JULIA_ARGS:-} --project=. run_chunk.jl "$TS_IN" "$TS_OUT" "$K" 9999 20261126 ${G[$K]}
else
    /usr/bin/time -v julia +1.12 -t $NT ${TS_JULIA_ARGS:-} --project=. run_chunk.jl "$TS_IN" "$TS_OUT" "$K" "${NCHUNK:?}" 20261126
fi
