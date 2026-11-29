# DR3 regression suite (rung 1)

These are the calibration targets of the GaiaTempest `fwdmodel/` layer, ported to
GaiaTwin. It runs only when `GAIATWIN_DATA` is set.

| id | target | in-regime tolerance | known failures (`@test_broken`) |
|---|---|---|---|
| R1 | `ipd_frac_multi_peak` vs (ρ, ΔG), ORB6 + DR3 pairs + isolated | provisional: ±max(10 pct-pts, 3 SEM) for ρ 0.12–2.5″, ΔG < 4 | F5: ΔG > 4 at 0.2–0.5″ |
| R2 | median log₁₀ UEVA excess vs (ρ, ΔG) | **±0.3 dex** for ΔG 1–4, ρ 0.05–1″ | F3: twins below 0.1″ |
| R3 | Paper II sep₅₀ per G₁ bin | **±0.25″** for ΔG ≤ 4 (mid, faint), ΔG ≤ 2 (bright) | F1: bright ΔG ≥ 4; all bins ΔG ≥ 6 |

The R2 and R3 tolerances for DR3 were set on 2026-11-01. R1 has no agreed
tolerance yet.

Each target also has a **port** check. Rung 1 must reproduce the binned v1 Python
predictions (`v1py_*` columns) to within 3 pct-pts, 0.15 dex and 0.1″
respectively. The sub-pixel sampling phases come from a different RNG than
numpy's, so this check is statistical. The exact check is `test/parity`.

## Ladder scorecard (`ladder_scores.jl`)

The scorecard scores any `TwinModel` on the same targets. It uses MIST ΔG labels
(`mist_dg.py`), the DR3 astrometric span (from 2014-08-22), and no
`maximum.accumulate` envelope on the contrast curves. It recomputes the DR3 bin
statistics from the samples, because relabelling ΔG moves stars between bins.

Each model has a committed baseline, `targets/baseline_<tag>.csv`, recording
pass or fail for each bin:
- A bin that passed must keep passing.
- A bin that failed is `@test_broken`. If a change fixes it, the suite reports
  "Unexpected Pass": update the baseline in the same PR, and give the
  before/after counts in the PR description.

Rewrite the baselines with `GAIATWIN_WRITE_BASELINE=1`. To score only some
models, set `GAIATWIN_LADDER=rung2_e3,…`. The full suite takes about 13 minutes
on one core, because the E3 models simulate per-CCD noisy windows.

| model | R1 | R2 regime | R2 twins < 0.1″ | R3 regime | R3 large ΔG | R4 | R5 |
|---|---|---|---|---|---|---|---|
| `rung1_v1` | 31/39 | 8/16 | 0/5 | 13/13 | 5/20 | — | 10/30 |
| `rung1p5_e1` (E1) | 32/39 | 11/16 | 0/5 | 13/13 | 5/20 | — | 6/30 |
| `rung1p5_e2` (E2) | 32/39 | 11/16 | 0/5 | 13/13 | 5/20 | 24/35 | 6/30 |
| `rung2_e3` (E3) | 37/39 | 6/16 | 0/5 | 13/13 | 5/20 | 26/35 | — |
| `rung2_e3_nomask` (diagnostic) | 37/39 | 7/16 | 0/5 | 13/13 | 5/20 | 20/35 | — |
| `rung2_e3b` (E3b, data weights) | 37/39 | **12/16** | 0/5 | 13/13 | 5/20 | 24/35 | 6/30 |
| `rung1p5_e4` (E4) | 32/39 | 11/16 | 0/5 | 13/13 | 6/20 | 24/35 | 27/30 |
| **`rung2_ref` (E3b + E4, reference)** | 37/39 | 12/16 | 0/5 | 13/13 | 6/20 | 24/35 | 27/30 |

R6 (X2) is the BP/RP flux excess of the blend, ΔC* = C* − C*(primary alone), by
(ΔG, ρ), for models whose IPD returns a fitted G flux. Its provisional
tolerance is ±max(0.02, 3 SEM). `rung2_ref` and `rung2_e3b` pass 23/28.

R5 (E4) is the N14 per-transit survival of DR3-resolved secondaries
(`targets/n14_survival_vs_rho_dG.csv`, `scripts/n14/`), compared with the
model's ⟨p_sm⟩ by (ΔG, ρ). Its provisional tolerance is ±0.1.

R4 (E2): the AGIS-excluded fraction 1 − n_good/n_obs, for ρ × ΔG, for pairs by
primary G, and for isolated controls. Its provisional tolerance is
±max(0.5 pct-pt, 3 SEM). `R4scan|…` rows record the model's scan-angle
clustering of exclusions, ⟨cos 2(ψ − θ)⟩. DR3 has nothing to compare them with,
so they become targets with DR4's `used_by_agis_al`.

## Status of rung 1 (v1 calibration), 2026-11-01

| check | result |
|---|---|
| port R1 / R2 / R3 | 62/62, 47/47, 39/39 bins agree with v1 Python |
| R1 in regime | 31/42 bins within the provisional tolerance |
| R2 in regime, ±0.3 dex | **8/16 bins** |
| R3 in regime, ±0.25″ | 23/23 cells |

In-regime bins that the v1 Python reference itself fails are marked
`@test_broken`, so the suite passes while recording them. If one of them starts
passing, the suite reports "Unexpected Pass"; that means a change moved rung 1,
and it must be looked at. The margins in `check_against_reference` absorb
sampling-phase noise.

**R2 is weaker than `partial-resolution-model.md` §4.2 claims.** That document
says the blend layer tracks the DR3 median "within ~0.3 dex for ΔG 1–4 over
0.05–1″". Bin by bin, the v1 Python model passes in only 8 of 16 bins. For
ΔG 1–2.5 it is 0.6–0.9 dex too low at 0.05–0.1″, and 0.8–0.9 dex too high at
0.5–1.2″. That is the twins' F3/F4 pattern, and it extends to ΔG ≈ 2.5. The
Julia port reproduces this exactly (port 47/47), so it is a property of rung 1,
not of the port. E1–E2 (window table, AGIS hard exclusion) are where to expect
it to move.

## Data

`targets/` is committed and small. It holds the binned DR3 values, the v1 Python
predictions, the Paper II thresholds, and the Paper II primaries.

The per-star inputs, including the 128 MB DR3-window scan law, are not
committed. Rebuild them with:

```bash
python3 test/regression/prepare.py \
    $GAIATWIN_PROJECT/gaia/pop-synth/GaiaTempest-fwdmodel/fwdmodel \
    $GAIATWIN_PROJECT/gaia/GaiaTwin-regression-data
```

`prepare.py` also rewrites `targets/`. Then run:

```bash
GAIATWIN_DATA=$GAIATWIN_PROJECT/gaia/GaiaTwin-regression-data \
    julia +1.12.6 -t 14 --project=. -e 'using Pkg; Pkg.test()'
```

Per-bin results go to `test/regression/out/*_scorecard.csv`.
