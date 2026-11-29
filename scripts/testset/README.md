# GaiaTwin DR4 test set: the generator

The scripts that build the simulated Gaia DR4 test set in `$GAIATWIN_PROJECT/dr4/sim-testset/`: ~2000
real Gaia DR3 hosts within 100 pc, companion systems from the demographics paper's population model, GaiaTwin's
highest-fidelity simulation to DR4-like products. The full documentation (population model, host selection,
fidelity settings, seeds, realised mix, cluster usage) is the test set's own README:
`$GAIATWIN_PROJECT/dr4/sim-testset-v2/README.md` (v2, current: field sources simulated as targets, no
image cap, DR4 multipeak flag, RVS window model, observable-only cones; v1 at `../sim-testset`).

| step | script | where |
|---|---|---|
| host candidates (ARI TAP) | `fetch_hosts.py` | ARC |
| host selection | `select_hosts.py` | ARC |
| Epochalypse id list | `dump_ids.jl` | fir |
| scan-law map | `scanlaw_match.py` | ARC |
| scan-law extraction | `extract_scanlaw.jl` | fir |
| field cones (ARI TAP) | `fetch_field.py`, `field_to_arrow.py` | ARC |
| wider cones for v2 (observable-sized) | `fetch_field_ext.py` | ARC |
| truth | `truth.jl`, `make_truth.jl` | ARC (2 min) |
| population check | `check_population.jl` | ARC |
| simulation | `simulate.jl`, `run_chunk.jl`, `slurm_chunk.sh` | fir (SLURM array) |
| cones before a run (host pass + entries within 10″) | `cones.jl` | fir |
| merge | `merge_products.jl` | ARC |
| interim and cones of existing products (no re-simulation) | `reinterim.jl` | ARC |
| pilot v1/v2 comparison | `pilot_compare.py` | ARC |
| cost probes | `bench_field.jl`, `prof_field.jl` | fir |
| summary | `summary.py` | ARC |

Environment: `Project.toml` here, with GaiaTwin from this checkout (`../..`) and GaiaTempest from a sibling checkout
(the Manifest's path; branch `plx-interim-cap` or later, `../../../GaiaTempest-interim`): the generator includes
GaiaTempest's test-set loader (`driver/bench/testset_source.jl`) and sizes each cone with its `testset_interim`, the
parallax interim the loader checks (`plx_interim` of the five-parameter fit of the host's abscissae with its
catalogued neighbours' pull removed, GaiaTempest's response table: `GAIATEMPEST_RESPONSE_TABLE`). Julia 1.12.6; run
the simulation with `julia -t <cores>`.

The cone (simulate.jl `star_cone`, step 5): the host pass, then the catalogue entries within the 10″ floor (and every
resolved companion), whose interim sizes R = max(10″, 1.25 ρ_max(ϖ̂ + 5 σ_int)); then the rest of the catalogue within
R, and the stored interim (`plx_5p`, `plx_err_5p`, `chi2red_5p`, `plx_interim`, `plx_interim_sigma`, `rho_max_mas`)
is the loader's on the whole cone, which R must cover (an error otherwise).

## v3: spacecraft physics (attitude, source universe, other field of view, micro-clanks)

Enabled by `TESTSET_V3_DIR` (a directory holding the four inputs below) and `GAIATWIN_SCANLAW` (the commanded
scanning law as `.npy`, `scripts/attitude/convert_scanlaw.py`). Without them the generator is v2.1.

| input | script | what |
|---|---|---|
| `scanlaw_v3.arrow` | `scanlaw_v3.jl` | every host's own transits from the attitude (+ the release's gap list); time at Gaia, CCD row, ζ, and the other-FoV direction of each transit. Replaces the Epochalypse scan law, which is a different realisation of the scanning law (`scripts/attitude/README.md`) |
| `ofov.arrow` | `fetch_ofov.py`, `scripts/universe/to_arrow.py` | real DR3 sources about each host transit's other-FoV direction: all G within 20″, G < 18 within 80″ (`pid` = 0-based row of `scanlaw_v3.arrow`) |
| `bright_g13.arrow` | `scripts/universe/fetch_bright.py` | full-sky DR3 G < 13, for gates from bright stars on the same CCD (either field of view) |
| `counts_hp6_g05.arrow` | `scripts/universe/fetch_counts.py` (or `_sliced.py`) | DR3 counts per HEALPix-6 pixel and 0.5-mag bin: the synthetic sky about every other target's other-FoV direction, wherever no real source was fetched |

Physics added to every target's GaiaTwin windows (host, companions, field sources): the other field of view's
sources CCD by CCD (own telescope, ~1″/CCD across-scan drift, own smear), window conflicts with their own windows,
gates, and the micro-clank attitude residual (common to co-temporal sources); BP/RP transit photometry takes their
light; the host's RVS window takes them with their own fates (own window → deblended / failed; catalogued bright →
contaminated; else blended), replacing v2's random 10.5 % `rv_deblended` label.

New host columns (DR4-like observables): per transit `t_gaia` (AF7 crossing, TCB at Gaia − JD 2455197.5),
`ccd_row`, `zeta` (rad), `n_ofov_det` (other-FoV sources with their own on-board window within 20 AC px and 20 ms at
AF1: DR4's onboard_detection records that differ in the FoV bit); per CCD `ccd_acq_flags` (0x80 window missing,
0x10 samples eliminated, 0x04 gated by another star); the detections `ofov_transit` (index into the transit
arrays), `ofov_G`, `ofov_al`, `ofov_ac` (AF1, mas). Host truth: `n_ofov_light`, `ofov_ids`, `ccd_attitude` (mas),
`gate_ids`, `n_universe_real`, `n_universe_synthetic`.

## Host masses: the IMF and the selection (branch `testset-kroupa`, 2026-11-28)

**The IMF.** Every host's initial mass is drawn from GaiaTempest's host prior itself, `GaiaTempest.HostMassPrior` (the
Kroupa 2001 IMF: dN/dm ∝ m^-α with α = 0.3 below 0.08 M☉, 1.3 on 0.08-0.5 M☉, 2.3 above, continuous at the breaks;
GaiaTempest's `KROUPA_BREAKS` / `KROUPA_SLOPES` / `_kroupa`, from the alive grid's floor to 8 M☉), so the test set and
the fit use one IMF, one function and one set of constants. `truth.jl` ("HOST IMF"):
`host_imf(mg)` builds it on the merged alive grid exactly as GaiaTempest's `PhotometricModel` default does, and each
host pool draws from it truncated to the pool's range by inversion of its cdf (`draw_host_imf`): the MIST pool
(`host_prior`, M_HBURN to the MIST top), the low-mass pool on the merged grid (`host_prior_low`, 0.01-0.6 M☉) and the
white-dwarf progenitors (`host_prior_wd`, 0.83-8 M☉). Before this branch the three pools had their own hand-written
Kroupa samplers; the MIST and white-dwarf ones had Kroupa's slopes, but the low-mass pool used α = 1.3 below 0.08 M☉
(Kroupa's 0.08-0.5 slope; Kroupa 2001 has 0.3 there), 8× more prior weight at 0.01 M☉ relative to 0.08 M☉ than the IMF.
`check_host_imf.jl` draws 10⁶ masses per pool and compares them with GaiaTempest's default prior (KS and histogram
ratio); its output for this commit is in the commit message. **The test set has not been regenerated with this
change** (it will be, batched with other generator changes): `sim-testset-v2` is still the 41255ff draw.

Running the generator now needs a GaiaTempest with this prior (branch `host-kroupa`, from `simplify` 92653986). Note
for that regeneration: `truth.jl`'s `merged_grid` and `load_physics` were written against the GaiaTempest of the v2
build (an `IsochroneGrid` with Hipparcos `MHp` fields, the ultracool table at `GaiaTempest-wducd/data/`, neither on
disk now); current GaiaTempest's `load_isochrone_grid` already returns the merged grid (the same blend), so those two
functions need porting before `make_truth.jl` runs. `check_host_imf.jl` uses only the parts that run today.

**The prior and the selection.** The hosts are real 100 pc DR3 sources, selected on their observed parallax and
magnitude (`select_hosts.py`); the IMF is the prior of each host's photometric posterior draw (absolute G and BP − RP
under the IMF, age and [Fe/H] priors), not the mass distribution of the sample. The sample's host masses are
therefore the IMF times the selection, and the selection acts only through observables the draw conditions on. GaiaTempest
does the same: its host posterior is the IMF times the photometric and astrometric likelihoods of the same observables,
with no selection factor on the host (selection on the data alone drops out of p(M | data)); its detection and
catalogue terms (`DetectionFates`, the response table, `catalogue_resolution_logprob`) model whether companions and
field sources are detected and catalogued given the host, not whether the host is in the sample. Nothing counts the
selection twice, provided neither side replaces the IMF with the selected sample's mass function (GaiaTempest
docs/host-branches.md, "Prior and selection").

**Host ages and [Fe/H]** (branch `testset-age`, GaiaTempest branch
`age-prior`, docs/host-branches.md §4b). Every host pool draws the system's age (a white dwarf's total age, progenitor
lifetime + cooling age) from a constant star-formation history, uniform in linear age over GaiaTempest's span
`AGE_SPAN_YR` = 10^7-1.38·10^10 yr (`draw_log_age`), and [Fe/H] from N(−0.05, 0.22) truncated to GaiaTempest's [Fe/H]
prior support (−1.75, 0.5) (`draw_feh`). Before: log age U(8.0, 10.13) (no host younger than 100 Myr) and [Fe/H]
clamped to the grid's ends. The fit proposes ages under an interim uniform in log age over the same span and publishes
its posteriors under the prior uniform in linear age, so the test set's age distribution is the fit's published prior
and every truth is inside the interim. Its [Fe/H] is not the fit's (U(−1.75, 0.5), to become a population
hyperparameter): the test-set scoring reweights each posterior to the generator's distribution with GaiaTempest's
`reweight_prior(draws, testset_logprior)` (`testset_logprior` in truth.jl) before any calibration check.
`check_host_age.jl` compares 10⁶ draws of each with GaiaTempest's densities. Running the generator needs a GaiaTempest
with `AGE_SPAN_YR` (branch `age-prior`). **Not regenerated here** (batched later).
