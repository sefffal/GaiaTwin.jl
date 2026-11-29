# N14: transit survival of DR3-resolved secondaries

N14 asks whether the companion of a bright primary loses transits in a way that
depends on the primary's own brightness, as the bright-source veto and gate inheritance (6) would predict.

The survival is s = `astrometric_matched_transits`(secondary) /
`astrometric_matched_transits`(primary). Both sources share a scan law. s is
divided by a faint-end baseline: the same ratio for field stars 15–30″ from the
primaries, binned by their own G (`query_control.py`). The sample is the 10,550
Hipparcos primaries that have exactly one DR3 neighbour within 4″ (deduplicated:
`dr3pair_sample.parquet` repeats 1,147 primaries across its magnitude bins).

```bash
FW=$GAIATWIN_PROJECT/gaia/pop-synth/GaiaTempest-fwdmodel/fwdmodel
D=$GAIATWIN_PROJECT/gaia/GaiaTwin-regression-data
python3 scripts/n14/query_neighbours.py $FW $D/n14     # 10,550 secondaries (ESA TAP, ~10 min)
python3 scripts/n14/query_control.py $D/n14 500        # 4,000 field stars + their primaries
python3 scripts/n14/make_pairs.py $FW $D
GAIATWIN_DATA=$D julia --project=scripts scripts/n14/model.jl $FW rung1p5_e1
python3 scripts/n14/analyse.py $FW $D/n14 $D/n14
```

The outputs are copied to `test/regression/targets/n14_*.csv`.

## Result (2026-11-01)
1. **The dependence on G₁ is small, and it changes sign with ρ.** Compare
   G₁ < 6 with G₁ = 10–13 at fixed (ρ, ΔG), over the 16 cells that have both:
   - At ρ ≤ 2″ and ΔG ≤ 4, bright primaries lose *more*. Normalised survival is
     lower by 0.15–0.21 (3 cells).
   - At ρ ≥ 2″ they lose *less*. Survival is higher by 0.05–0.30 (11 cells),
     the reverse of what a veto whose reach grows with the primary's flux would
     give.

   So there is no G₁-scaled per-transit veto at 2–4″. The extra short-range
   loss for G₁ < 6 is consistent with saturation or gating near the core
   (mechanism 6).
2. **A strong loss that depends on contrast and separation, at every G₁.**

   | ΔG | normalised survival at 1.5–2″ | at 3–4″ | model ⟨p_sm⟩ at 3–4″ |
   |---|---|---|---|
   | 0–2 | 0.90 | 0.97 | 1.00 |
   | 2–4 | 0.73 | 0.94 | 1.00 |
   | 4–6 | 0.61 | 0.88 | 1.00 |
   | 6–8 | 0.30 | 0.66 | 0.98 |
   | 8–10 | 0.16 | 0.43 | 0.96 |
   | 10–15 | 0.10 | 0.19 | 0.82 |

   A ΔG = 8–10 companion at 3–4″ is matched in only ~40 % of the transits in
   which its primary is matched, against 96 % in the rung-1.5 model.
3. **What this means for F1.** The contrast deficit F1a is a per-transit loss
   that depends on ΔG and ρ but not on G₁. That is what a relative criterion
   predicts: a halo- or spike-scaled ground veto, or a detection test against
   the primary's wing. Its reach exceeds 4″ at ΔG ≳ 6. The extra deficit of the
   bright Paper II bin (F1b) is therefore *not* a per-transit loss. It must
   arise at source level (acceptance, 2p solutions, deduplication), or in the
   Paper II selection itself.

E4 fits P_veto(ΔG, ρ) to this table as its primary target, with Paper II as
the held-out check.
