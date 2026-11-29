# fir bundle: FULL per-field-of-view response table (replaces the merged v3 + sub-table file)

**What.** `export_response_wfe_full.jl` tabulates GaiaTwin `rung2_wfe` (wavefront optics, PHOENIX colours, model
behaviour of commit 5231fe3: this branch is 5231fe3 plus scripts, no source change) on the whole
response_rung2_ref_v3 grid: 20 G x 24 dG x 73 rho_al x 45 rho_ac = 1,576,800 cells, 16 transits x 9 CCDs per cell
and per field of view. Same columns and conventions as the sub-table (see FIR_BUNDLE.md); no `wfe` flag is needed
any more because every cell is the wavefront model.

**Exact on the sub-table's cells.** Cells that are nodes of the sub-table grid use the sub-table's own random
streams, so the full table is identical to `response_wfe_fov_sub.arrow` there, value for value. Verified on ARC:
the trial below gave "TRIAL PASSED: 504 values identical to the sub-table" (36 cells x 14 columns at G = 7,
dG 0, 1, 3). `merge_full.py` repeats the check on all 72,450 cells after the run.

**Cost.** About 20 core-hours in total: an array of 20 tasks (one per G node), 1 core, 8 GB requested (under 2 GB
used), 50-70 min each for G >= 5 and less for G > 13; the saturated nodes (G 2-4.5) may take up to about twice
that. `submit_full.sh` asks for 4 h per task. The trial is one task of under 5 min.

**Deployment (scratch) and colours.** The spectra are required; the script stops if they are missing.
```
export GT_ROOT=/scratch/$USER/GaiaTwin-refsbc-table           # git clone -b refsbc-table, scripts/Manifest.toml as before
export JULIA_CHANNEL=+1.12.6
export GAIATWIN_SPECLIB=<project-data>/spectral-libs/phoenix-aces-cat
export GAIATWIN_PASSBANDS=<project-data>/spectral-libs/gaia-passbands
export OUT_DIR=/scratch/$USER/gt_resp_full
```
**1. Trial, one task.** Must end with `TRIAL PASSED` (exit 0); any `MISMATCH` line means stop and tell me.
```
sbatch --account=<account> --time=00:30:00 --export=ALL,TRIAL_REF=<path>/response_wfe_fov_sub.arrow scripts/rung2/fir_response/submit_full.sh
```
**2. Full table.**
```
sbatch --account=<account> --array=1-20 scripts/rung2/fir_response/submit_full.sh
python3 scripts/rung2/fir_response/merge_full.py $OUT_DIR $OUT_DIR/response_wfe_fov_full.arrow <path>/response_wfe_fov_sub.arrow
```
The merge fails unless all 20 pieces are complete and the sub-table check reports 0 differing values.

**What this table is and is not.**
- It is the model of 5231fe3, the one the sub-table and the gate test used. The development branch has since
  changed its default (sharper across-scan core plus wings, 10 nm coma, 5 % halo, veto slope). A table on that
  default would not reproduce the sub-table; say so if that is what is wanted instead.
- At 5231fe3 the image tables reach 1.8 arcsec along scan and 3.6 arcsec across scan and there is no halo, so a
  secondary beyond about 1.8 arcsec along scan adds no light to the primary's window: the response there is the
  single-star value (c_frac 0, c_var = c_var_iso). The v3 table's separable profile had wings further out.
- The model has only been compared with DR3 for G of about 6 and fainter. The nodes G 2-5.75 run without error
  but are saturated-star extrapolation (for example G 2, dG 0, 50 mas: c_var 23 mas^2).
- Exact twins (dG 0) beyond about 125 mas lock onto either star, so c_var there is large (about 1000 mas^2 at
  200 mas); that is the model's behaviour, not noise in the table.
- p_sm is the on-board layer at 5231fe3, as in the sub-table.

**Versioned input (added after planning's reply).** `merge_full.py` writes `table_version`, `gaiatwin_model_commit`
(5231fe3), `gaiatwin_export_commit`, `sed_source`, `grid`, `validated_G_range` and `limits` into the merged table's
metadata. A reader should refuse a table whose `gaiatwin_model_commit` or `sed_source` differs from the simulator
it is being tested against. Run the merge from a checkout at the latest refsbc-table (the array itself does not
need redeploying).

## Noise-cancelled rebuild (table version .../cv1)

**Why.** With 16 transits per cell the plain mean carries Monte Carlo noise of sigma_AL/4 in every cell, and the
same noise draws are reused at every G node. The export now also simulates, for every transit, the single star
with the SAME seed (same sub-pixel phases, same noise draws) and stores the difference: `c_frac_cv*` and its
standard error `c_frac_se*`. Where the secondary adds little light the noise cancels (ARC test, G 7: standard
error 0.002 to 0.1 sigma_AL instead of 0.25 for responses below 0.15 mas; exactly 0 beyond 2.9 arcsec). Strong
blends keep their intrinsic scatter, but there the response is many times its error.

**Cost.** Twice the first build: 20 tasks of about 30 min on fir, about 10 core-hours. Trial first (under 5 min):
it must print `TRIAL PASSED` against the existing full table (the raw columns are unchanged, value for value).
```
sbatch --account=<account> --time=00:30:00 --export=ALL,TRIAL_REF=<path>/response_wfe_fov_full.arrow scripts/rung2/fir_response/submit_full.sh
OUT_DIR=/scratch/$USER/gt_resp_cv sbatch --account=<account> --array=1-20 scripts/rung2/fir_response/submit_full.sh
python3 scripts/rung2/fir_response/merge_full.py $OUT_DIR $OUT_DIR/response_wfe_fov_cv_merged.arrow <path>/response_wfe_fov_sub.arrow
python3 scripts/rung2/fir_response/finalize_cv.py $OUT_DIR/response_wfe_fov_cv_merged.arrow <path>/response_wfe_fov_full.arrow $OUT_DIR/response_wfe_fov_full_cv1.arrow
```
`finalize_cv.py` refuses to write unless the raw columns equal the previous full table everywhere and the
noise-cancelled far field is exactly zero; it prints, per G, the fraction of cells still above sigma_AL/10.
`zero_far_field.py` is the interim post-process (version .../far0) of the first build.

## Allon rebuild (table version .../63c57f1-allon/.../v3gridG22dG15ac30/cv1/mp2/det2, 2026-11-28)

**Model.** The test set v2's model (`allon_cell.jl` `twin_model`, verbatim from scripts/testset/simulate.jl; src/ as at
sim-testset 63c57f1). Every cell through `GaiaTwin.simulate` (on-board window centring, window priority, CCD rows,
time-dependent defocus with transit dates uniform over DR4, G_VPU scatter), 5800 K / log g 4.5 both components.
**One pass, all columns** (`export_response_allon.jl`): 64 transits per field of view, pair and same-seed single
star: c_frac (noise-cancelled), c_frac_raw, c_frac_se, c_var*, c_var_iso, sigma_c_twin*, c_dvar*, p_mp (per window),
p_mp_transit[_fov1/2] (any AF window, correlation simulated), p_sm. Grid: G 25 nodes as G22, dG 0-15 (34 nodes),
rho_ac every 30 mas to 1500 (the AF window's AC edge), 100 mas to 3000.
**Run.** fir array of 100 tasks (25 G x 4 dG chunks, `submit_allon.sh`), 384 core-h; `merge_allon.py`; then
scripts/onground/sm_components.jl (32 phases, 4.7 min on 8 threads) and export_detection.jl with the det2 fit
(unchanged: the test set uses the same constants). Validation (`allon_validation/`): geometry.jl -> validate_sim.jl
(fir, 40 tasks, 19 core-h) -> compare.jl.
**Far field.** On this model the noise-cancelled shift at rho_al >= 2900 mas is not exactly 0 (the blend's total
flux sets the G_VPU/gate draw and the calibration unit's bias): <= 0.05 sigma_iso at G >= 14.5, <= 0.03 sigma_iso
at G 5-10, larger at the saturated nodes G 2-4.5 and 0.5 sigma_iso (0.02 mas) at G 12-13. Recorded in `far_field`.

## Response-colour rebuild (branch response-colour, 2026-11-28)

**Model.** The allon model with the far-field rules of f16133b (src/ipd/watershed2d.jl, src/ladder.jl,
src/onboard/centring.jl): the AF gate (G_VPU draw), the AC smear and the calibration unit's flux see the secondary
only on transits where the VPU saw one object (the centring's `merged` rule: not resolved on board and not a separate
SM peak); the template colour is the source's catalogue colour, the secondary weighted by its mean BP/RP-window
fraction (`xp_fraction` about the window centre, the test set's photometry rule). Before, the blend's total flux and
whole-secondary colour entered at any separation, so a secondary 3″ away (no light in the window) moved the primary's
centroid (up to 0.05 σ at G ≥ 14.5, large at saturated G 2-4.5). That was a simulator artefact: the gate is chosen
on board from the magnitude of the detected object, the template from the source's own photometry. Check
(colour/farfield_check.jl, G 2-21, equal and mixed colours): pair minus same-seed single star exactly 0 at
rho_al ≥ 2900 mas, in centroid and IPD flux. **The test set must be regenerated from this branch's src/ (commit
f16133b or later on response-colour) for table and test set to agree.**

**Base table** (export_response_colour.jl, submit_colour.sh, merge_colour_base.py): the allon grid and columns, 5800 K
both stars, plus the IPD flux
- `g_frac`: (fitted G flux of the pair − same-seed single star) / f, mean of CCDs, transits and both fields of view =
  the fraction of the secondary's G flux in the primary's amplitude (the catalogue G's mean of transit fluxes);
- `g_frac_se`; `g_frac_rev`: the fraction of the brighter star's flux in the fainter star's own window (window
  priority and truncation acting), over the transits not lost (0 where all are), 16 transits per field of view, 0 for a
  fainter star beyond G 21.5.

**Colour** (colour/): a sweep per (BP−RP of the primary, of the secondary) pair, nodes −0.047, 0.77, 1.666, 2.6, 3.6
(PHOENIX spectra of the MIST main-sequence stars of those colours, 10044-2886 K), on 14 G × 11 dG nodes and 114 cells
along and across scan, 32 transits, seeds common to all colours (colour_sweep.jl, submit_sweep.sh); merge_colour.py
fits per node c = (a/s) c_base(rho_al/s, rho_ac/s_ac), p_mp = p_mp_base(dG + d_mp), p_sm = p_sm_base(dG + d_sm),
g = a_g g_base(rho_al/s_g, rho_ac/s_ac,g) against the base table and writes the parameters into the table's metadata
(colour_G, colour_dG, colour_bprp, colour_params, colour_values). A separation scale for the probabilities was tried
and rejected: it stretches the window edges, which stay put; the contrast offset (a broader PSF lowers the
secondary's peak like a fainter secondary) does better.

**Order.** base array → merge_colour_base.py → nearfield_diff.py (against the allon base) → scripts/onground/
sm_components.jl (32 phases) → export_detection.jl (the det2 fit, unchanged) → colour sweep → merge_colour.py →
reverse sweep → reverse/merge_reverse.py (table version .../g1/det2/col1/rev1) → allon_validation (geometry.jl,
validate_sim.jl via submit_val.sh, compare.jl).

**Reverse columns** (reverse/: reverse_sweep.jl, submit_reverse.sh, merge_reverse.py): the fainter star of a pair as
the owner of its own window, the brighter star's light pulling it, on the same model and cell_sim as g_frac_rev
(base colour 5800 K / 5800 K):
- `c_frac_rev`: the noise-cancelled along-scan offset of the fainter star's own-window IPD centroid towards the
  brighter star, / rho_al, over the transits its window is not lost to the brighter star's (window priority);
- `p_mp_transit_rev`: the per-transit multi-peak probability of that window, same transits.
G is the BRIGHTER star (the table's primary), as for g_frac_rev; 0 where the fainter star is fainter than G 21.5.
GaiaTempest (table-colour) reads them for brighter catalogued neighbours and brighter resolved companions
(`centroid_frac_rev`, `ipd_multipeak_prob_rev`), which before had window loss, detection and RVS fates only.

Approximations (cheap by design; a full rebuild follows the DR4 tuning):
- grid: every G (to 21.5) and dG node of the table, but a coarse (rho_al, rho_ac) subgrid of its nodes (22 x 13:
  rho_al 0-3000 with 20-200 mas steps, rho_ac 0, 300 ... 900, 990, 1050, 1110, 1170, 1260, 1500, 1800, 2400, 3000),
  32 transits per field of view, interpolated multilinearly onto the table's grid. Check (merge_reverse.py, on the
  sweep's own g_frac_rev against the full-grid column): |difference| 90th percentile 0.0013 at the subgrid's nodes
  (Monte Carlo alone) and 0.0100 off them; rms interpolation error 0.021 (G 13-22: rms 0.0049 on nodes, 0.0125 off;
  G 6-13: 0.013, 0.024; G 2-6: 0.034, 0.041). A first run on 16 G x 13 dG nodes had a G/dG interpolation error of
  0.165 rms (8x worse), so the G and dG axes were made complete (10.3 core-h);
- cells where every transit lost the fainter star's window take the nearest kept cell's value (GaiaTempest applies
  the loss through its own conflict box); the rho_al = 0 row takes the 20 mas row's fraction;
- pooled over the fields of view (no per-FoV mirror); base colour only (the colour parameters are fitted for the
  brighter star's window); read at |dG| held at the table's top (15);
- the parameterisation shift = c_rev x rho_al vanishes at rho_al = 0. The validation set's three brighter-companion
  stars show the simulator moving a G 17.8 star's own-window centroid by 5-10 mas when a G 13.0 star sits 3.3" across
  scan and ~50 mas along scan (|z| up to 35): beyond the table's AC extent (3000 mas) and not proportional to rho_al.
  Not modelled; for the rebuild: a larger AC extent for the reverse columns and a tabulated shift rather than a fraction.

**Validation (2026-11-29, table response_wfe_fov_colour_G22dG15_cv1_mp2_g1_det2_col1_rev1.arrow; compare.jl on the
40-task validation set simulated on this model; driver-scratch/colour/compare_colour_rev.txt).**
- centroid, G 13-19: chi2/N 1.02 at the table colours (sim_tab), 1.22 with the stars' own SEDs and the colour
  parameters (sim_col), 2.62 with the own SEDs and no colour parameters (the allon table: 2.65). G <= 13: 130 / 69
  (the allon table: 130 / 69; a bright-end table-vs-simulator gap the colour work does not touch);
- multi-peak: loglik/N -0.0123 (sim_tab), -0.0124 (sim_col; colour off -0.0128); test-set flags -0.0113;
- IPD flux: star-mean G error rms 0.0007 mag (own SEDs), 0.0005 (table colours), max 0.006 mag;
- reverse (the 3 stars with dG < 0, 253 transits): multi-peak loglik/N -0.0126 with p_mp_transit_rev, -0.110 without;
  centroid chi2/N 22.8 vs 22.9 without (the residual is the beyond-extent AC effect above).

**Colour fit by pair (merge_colour.py report; chi2 per cell of the sweep's shift against the colour-mapped base, in
sigma_iso^2; driver-scratch/colour/colour_fit_summary.txt).** With the blue node (BP-RP -0.047) the red-primary /
blue-secondary pairs (3.6 / -0.047, an M dwarf with a white dwarf) are still the worst fitted: median chi2/cell 0.107 vs
0.050 for equal colours over all nodes (2.1x), 0.674 vs 0.116 at G 13-19 (5.8x); the means, dominated by a few
knife-edge cells, 1648 vs 29 (57x). The colour parameters take the red/blue median at G 13-19 from 19.0 (no colour) to
0.67. Blue primary / red secondary (-0.047 / 3.6) is not worse than equal colours (0.043 median). A finer node between
2.6 and 3.6 or between -0.05 and 0.77 was not added (to be decided).

**Near field after the far-field rules** (colour/nearfield_diff.py, new base vs allon, same seeds;
driver-scratch/colour/nearfield_diff.txt): no change at G 5-7 and G >= 14.5 (|dshift| <= 0.074 sigma_iso, the old
far-field residual), multi-peak and p_sm unchanged there. The changes sit where gates act: G 3 (17 % of near-field cells
move > 0.1 sigma_iso, 5.7 % > 0.5; up to 6.5 mas, near-equal pairs dG <= 0.25), G 4-4.5 (<= 0.54 sigma), G 8-13 (G 12:
16 % > 0.1 sigma, 2.7 % > 0.5 sigma, max 2.0 mas; multi-peak up to 0.74 at G 12, 0.66 at G 13, 0.38 at G 10; dG <= 3.5,
rho_al 30-800 mas, the pairs whose blend crosses a gate boundary). Far field (rho_al >= 2900 mas): the noise-cancelled
shift is exactly 0 at every G (merge_colour_base.py requires < 1e-6 mas).

**Cost.** Base array 439.7, production colour sweep 96.5 + blue-node reruns 37.8, mini sweep 42.1, validation 12.8,
reverse 13.1 (trial, coarse run 2.7, full-axis run 10.3), checks 0.2: 642 core-h on fir.
