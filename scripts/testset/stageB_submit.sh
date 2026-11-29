# Stage B of the v2 regeneration: the 71 widest cones (not run).
# Inputs on fir: /scratch/$USER/simtest2/inputs3 (field.arrow -> field_final.arrow holds the full uncapped cones),
# code: /scratch/$USER/simtest2/src/GaiaTwin-testset (sync the sim-testset checkout first if it changed).
ssh fir 'cd /scratch/$USER/simtest2/run4 && sbatch --account=<account> --job-name=ts2_B --array=0-23 \
  --cpus-per-task=32 --mem=150G --time=24:00:00 \
  --export=ALL,TS_ROOT=/scratch/$USER/simtest2/src/GaiaTwin-testset,TS_IN=/scratch/$USER/simtest2/inputs3,TS_OUT=/scratch/$USER/simtest2/run4/chunksB,NCHUNK=24,GAIATWIN_PSF2D_MAX=30000,TS_IDS_FILE=/scratch/$USER/simtest2/inputs3/stageB_ids.txt \
  /scratch/$USER/simtest2/src/GaiaTwin-testset/scripts/testset/slurm_chunk.sh'
# then: rsync fir:/scratch/$USER/simtest2/run4/chunksB, rename stars_00XX -> stars_10XX (and the other prefixes),
# put them beside stage A's chunks and re-run merge_products.jl, summary.py and the loader check.
