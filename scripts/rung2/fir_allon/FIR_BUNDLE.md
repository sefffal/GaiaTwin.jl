# fir bundle: DR3 scorecard with every dormant effect switched on

**Why.** Rule: physically real effects are on at their best-estimate size; DR3 only bounds
the sizes. Each option on its own was scored on the notebook and is neutral to slightly better on every test
(sum of d/tol over all tests: default 150.5, brighter-fatter + charge transfer 147.4, gate noise 149.2, slow drift
with template lag 150.2, field-dependent wavefront 150.4). All of them together need about 10,000 image tables
(9 CCDs x 3 rows x 2 fields of view x 4 drift levels x template variant x star temperature), which does not fit the
notebook's memory or one core in reasonable time (stopped after 98 CPU-minutes without finishing the first stage).

**What.** `scripts/rung2/scorecard.jl` with `MODEL=allon`, split into its four stages (array tasks 1-4:
R1/R2/R4; R3; R5; H1), image-table cache raised to 12,000 tables (about 26 GB).

**Cost.** Unknown to within a factor of a few: the default takes 27 core-minutes in total; all-on is dominated by
building tables, my estimate is 2 to 6 core-hours per stage for stages 1 and 4 and under an hour for 2 and 3.
`submit.sh` asks for 4 tasks x 1 core x 32 GB x 8 h. Trial first (one task, minutes).

**Run.**
```
export GT_ROOT=/scratch/$USER/GaiaTwin-rung2-optics      # git clone -b rung2-optics; scripts/Manifest.toml as before
export GAIATWIN_DATA=<regression data, 438 MB; needs phot_dr3.arrow>
export GAIATWIN_SPECLIB=<project-data>/spectral-libs/phoenix-aces-cat
export GAIATWIN_PASSBANDS=<project-data>/spectral-libs/gaia-passbands
export OUT=/scratch/$USER/gt_allon JULIA_CHANNEL=+1.12.6
# trial: stage 3 of the DEFAULT model; must print "R5 survival: 27/30  sum d/tol 18.7"
sbatch --account=<account> --array=3 --time=01:00:00 --export=ALL,MODEL=default scripts/rung2/fir_allon/submit.sh
# then the real run
sbatch --account=<account> scripts/rung2/fir_allon/submit.sh
```
Send back the four `sc_allon_stage*.csv` files and the `.out` logs (each ends with the pass counts and sum d/tol).

**Reference (default model, notebook, 2026-11-16).** R1 35/39 (15.1), R2 regime 14/16 (7.8), R2 twins 5/5 (1.8),
R4 28/35 (23.1), R3 regime 13/13 (8.4), R3 large dG 9/20 (40.8), R5 27/30 (18.7), H1 20/32 (34.8).

## Stage 1 revised (2026-11-17): independent, resumable chunks

**What went wrong before.** Stage 1 gives every star its own component temperatures, so the number of distinct image
tables is about 30,000 (not 10,000), and the cache empties completely when it reaches its limit. At a limit of 12,000
it rebuilt tables forever. Both failed runs (32 GB, then 120 GB for 8 h) were this.

**Measured (notebook, 2026-11-17).**
- Time per table: 0.47 s on the notebook core, 2.07 MB each (901 x 601 single precision).
- Default model: 4 tables for the whole R1 sample; 76 to 144 tables per third of the R2 sample.
- All-on, 29 stars of one primary-temperature bin: 3,548 tables in 19.6 min (the run time IS the table building;
  the count was flattening: 3,375 after 25 stars).
- Expected per R2 chunk of 16 (about 537 stars, two or three primary-temperature bins plus the cooler secondaries):
  6,000 to 10,000 tables = 12 to 21 GB and 50 to 80 min of building, plus a few minutes of fitting.
  R1 chunks: under 2,000 tables, about 15 min each.
- Total: about 16 to 22 core-hours for the 18 tasks (the chunks rebuild tables they share; that duplication is the
  price of independence).

**Safeguards.** Each chunk appends one row per star as it finishes and prints a progress line every 25 stars with
the number of tables in the cache. A rerun of the same task skips stars already written. If the table count in the
log ever DROPS, the cache limit was hit (15,000 here, about 31 GB): stop that task and tell me; do not let it run.

**Validation.** On the default model the chunked route plus merge reproduces the monolithic stage exactly:
R1 35/39 (15.1), R2 regime 16/16 (7.4), R2 twins 5/5 (1.7), R4 28/35 (23.1). (R2 is 16/16, not the 14/16 quoted
above, because commit 2697349 added the bright single-star excess to the R2 comparison.)

**Run** (same environment variables as above; `OUT` on scratch):
```
# trial: one mid-temperature chunk; watch the progress lines; expect "chunk done" within about 80 min
sbatch --account=<account> --array=10 --time=01:30:00 scripts/rung2/fir_allon/submit_stage1.sh
# then all 18 (task 10 resumes and finishes at once)
sbatch --account=<account> scripts/rung2/fir_allon/submit_stage1.sh
# merge (minutes, 8 GB, can run on a login node or ARC):
MODEL=allon julia $JULIA_CHANNEL --project=scripts scripts/rung2/stage1_chunk.jl $OUT/stage1_allon merge $OUT/sc_allon_stage1.csv
```
Send back `$OUT/stage1_allon/` (the per-star rows, a few MB), `sc_allon_stage1.csv` and the logs.

## Reference for the default model from 2026-11-18 (commit d0ab505 and later)

The default changed on 2026-11-18 (central-peak rule in the fit; across-scan conflict distance 515 mas). Compare the
all-on result with THESE numbers, not the earlier ones:
R1 35/39 (15.1), R2 regime 16/16 (7.1), R2 twins 5/5 (1.7), R4 27/35 (22.6), R3 regime 13/13 (2.4),
R3 large dG 7/20 (41.9), R5 29/30 (13.2), H1 20/32 (34.6). Sum of d/tol 138.6 (was 150.1).
The trial for the staged script (stage 3 of the default) must now print "R5 survival: 29/30  sum d/tol 13.2".

**Update 2026-11-19 (commit f8d01a0).** R2 is now weighted by the model's five-parameter acceptance probability, so
the stage-1 reference for the default is: R1 35/39 (15.1), R2 regime 15/16 (7.0), R2 twins 5/5 (1.7),
R4 27/35 (22.6). Stages 2-4 are unchanged from the numbers above. Deploy the branch head.
