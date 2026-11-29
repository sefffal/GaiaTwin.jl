# fir bundle: per-field-of-view response sub-table (matched arm of the reference-SBC gate test)

**What.** `export_response_wfe.jl` tabulates the response of GaiaTwin `rung2_wfe`, model behaviour of commit
5231fe3 (this branch, `refsbc-table`, is 5231fe3 plus these scripts; no source change), on the sub-grid
G {6, 6.3, 6.5, 7, 8} x dG {0, 0.05, 0.1, 0.25, 0.5, 1, ..., 5} x rho_al 0-250 mas (23 nodes) x all 45 rho_ac nodes:
72,450 cells, every one a node of response_rung2_ref_v3, so there is no seam inside G 6-8, dG 0-5, rho_al 0-250.
16 transits x 9 CCDs per cell and per field of view.

**Columns.** The v3 columns (pooled over both fields of view) plus `c_frac_fov1`, `c_frac_fov2`, `c_var_fov1`,
`c_var_fov2`, `sigma_c_twin_fov1`, `sigma_c_twin_fov2`. Use: the signed response of a transit is the column of that
transit's field of view (`sim.fov`) when rho_al > 0, and the OTHER field of view's column at |rho_al| when
rho_al < 0. The pooled `c_frac` has no field-of-view signal; the shift is inside its `c_var`.
Example (G 7, dG 0, rho_al 50 mas): c_frac_fov1 0.4805, c_frac_fov2 0.5198, pooled 0.5001; pooled c_var 1.0 mas^2
against 0.002-0.003 mas^2 within one field of view.

**Star colours: must match the data.** `GAIATWIN_SED=phoenix` needs the two small file sets (150 kB) and the
variables below; `GAIATWIN_SED=blackbody` needs them absent. The script stops if the request and the files
disagree, and writes the choice into the table metadata (`sed_source`). The earlier across-scan fit on fir ran on
blackbody colours without saying so; do not repeat that.
```
rsync $GAIATWIN_PROJECT/gaia/spectral-libs/phoenix-aces-cat/phoenix_sed_5nm.tsv  <dir A>/
rsync $GAIATWIN_PROJECT/gaia/spectral-libs/gaia-passbands/GAIA3.{G,Gbp,Grp}.dat   <dir B>/
export GAIATWIN_SPECLIB=<dir A> GAIATWIN_PASSBANDS=<dir B>
```

**Cost.** About 21 million fits: 45-60 min on one core, under 2 GB (smoke test on ARC: 12 cells in 0.2 min
including start-up). `submit.sh` asks for 1 core, 8 GB, 3 h.

**Run.**
```
export GT_ROOT=<checkout of refsbc-table> OUT=<dir>/response_wfe_fov_sub.arrow JULIA_CHANNEL=+1.12.6 GAIATWIN_SED=<phoenix|blackbody>
sbatch --account=<account> scripts/rung2/fir_response/submit.sh
python3 scripts/rung2/fir_response/merge_into_v3.py <response_rung2_ref_v3.arrow> $OUT <dir>/response_rung2_v3_wfe_fov.arrow
```
Smoke test first if wanted (12 cells, under a minute after start-up):
`julia +1.12.6 --project=scripts scripts/rung2/fir_response/export_response_wfe.jl /tmp/smoke.arrow smoke`

**Notes.** p_sm in the sub-table is the model's on-board layer at 5231fe3 (the separable stand-in), identical in
kind to v3. Exact twins (dG 0) above about 125 mas lock onto either star; within 250 mas this affects only the last
few rho_al nodes and shows up as a large c_var.
