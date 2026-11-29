# Per-transit source-creation detection probability (`p_det`)

What this adds to the per-field-of-view response table: a column `p_det`. It is the probability that, in one
field-of-view transit, a companion yields a detection that is **matched to a catalogue source of its own**.
GaiaTempest's catalogue-resolution model (P(resolved) = P(at least N_min = 5 transits count)) and its detection-flag
channel read it per transit. This file holds the details.

## Why
The production table (`wfe_fov_full/5231fe3/phoenix/v3grid/cv1`) has only one route to a separate detection.
`p_sm` is the sky-mapper detection × outside the E4 conflict box (|ρ_AL| > 1279 mas or |ρ_AC| > 736 mas) × the N14
veto. That has two consequences:
1. `p_sm` is 0 for every ρ < 0.74″ and along both scan axes inside the box. DR3 does resolve such pairs: near-equal
   WDS pairs have two DR3 sources in 18 % of cases at 0.3″ and 51 % at 0.4″.
2. Across scan, the sky-mapper test never detects a ΔG ≳ 5 companion on the primary's AC diffraction wing (the 0.5 m
   pupil height). This holds out to the 3″ edge, while GaiaTempest assumes an isolated detection (p = S) beyond
   the edge. At ΔG 6, ρ_AC = 3″ that is a jump from 0.07 to 0.75.

## Model (`model.jl`)
    p_det = V(G + ΔG) · S(ΔG, ρ) · [D + (1 − D) w(ρ_AL, ρ_AC)]          (det2; det1 had no V)
    D     = 1 − (1 − D_ob)(1 − D_gr)
    D_ob  = d_sm · [o + (1 − o) ε_in(G, ΔG)]       on-board: own window (o) or inside the conflict box (ε_in)
    D_gr  = ε_gr · p_mp,c                          the multi-peak (IDU) channel
    logit ε_in = e0 + e1 ΔG + e2 (G − 9)

| term | what it is | source |
|---|---|---|
| V | the companion's own on-board (VPU) detection threshold at its magnitude G + ΔG (det2, below) | GaiaTwin `onboard_detect_prob` / `VPUThreshold`, `data/calib/onground/vpu_threshold.json` |
| d_sm | the companion is a separate SM local maximum above the on-board threshold | rung2_ref `SMResolution` (E4 fit, `data/calib/e4/sm_fit.json`) with the conflict box removed. Separable SM optics (σ_AL 34.5, σ_AC 321.9 mas) as in the production table. Averaged over 32 SM sampling phases (`sm_components.jl`; with the first 8 phases it reproduces the table's `p_sm` to 7e-8 off the sub-table nodes) |
| o | the companion's window is outside the primary's conflict box | E4 box 1278.9 × 736.3 mas, 20 mas logistic edges |
| ε_in | an on-board detection inside the box (a truncated or conflicting window) still becomes a matched transit of its own source | fitted, below |
| p_mp,c | the response table's IPD multi-peak probability above its isolated-star floor (p_mp at the 3″/3″ corner of the same (G, ΔG) node) | `p_mp` column of the parent table |
| ε_gr | efficiency of the multi-peak channel | fitted, below |
| S | N14 contrast veto: floor + (1 − floor) Φ((log10 ρ″ − (ΔG − c)/a)/w) | c 3.4855, a 8.4222, w 0.3177, floor 0.1173 (`data/calib/e4/veto_fit.json`). Identical to GaiaTempest `E4_VETO`, no G slope |
| w | edge closure: 0 inside 2/3 of the extent, smoothstep to 1 at the edge | makes p_det = S on the table's edge, GaiaTempest's beyond-extent value |

The veto is **included** in `p_det`, as it was in `p_sm`.

## Calibration (`calibrate.jl` → `data/calib/onground/detection_fit.json`)
The likelihood uses DR3 data only. Rule: N_min = 5. Duplicate radius 0.18″ (DR3). p_t is read from the grid exactly
as GaiaTempest reads it (four-linear interpolation, clamped axes, S beyond the extent). Scan laws: DR3 astrometric
span (`scanlaw_dr3.arrow`, `filter(DR3, ·)`).
- **ORB6 resolved flags.** 1,209 pairs, G 2.5–11.3, ρ 0.05–6″, ΔG ≤ 9 (GaiaTwin-regression-data
  `orb6_resolved_sample.arrow`). Bernoulli with label error 0.0700549 (E4 fit), held fixed.
- **WDS near-equal pairs.** Δm ≤ 0.25, G median 9.61. Two DR3 sources in 14/460, 70/399 and 199/392 pairs at the
  rounded ρ = 0.2, 0.3 and 0.4″ (`data/calib/onground/targets/wds_near_equal_two.csv`, from
  `GaiaTwin-faint-twins-20261114/rung2/flip_test/wds_dr3_fates.csv`). The DR3 pair separations match the WDS ones
  (median `sep_two` 0.387″ in the 0.4″ row). Evaluated on the scan laws of the Paper II mid and faint primaries
  (the WDS rows carry no source id), with ρ uniform within ±0.05″.
- **N14 matched-transit survival** of DR3-resolved Hipparcos companions, ΔG < 6, ρ 0.5–2″, 8 bins
  (`test/regression/targets/n14_survival_vs_rho_dG.csv`). Model: E[K | K ≥ 5]/N weighted by P(resolved). Gaussian
  with σ² = 0.2²/n + 0.05².

**Result** (Nelder–Mead; nll 834.4, against 8,153.7 for the production `p_sm`):

| parameter | value | meaning |
|---|---|---|
| e0 | −1.727 | logit ε_in at G = 9, ΔG = 0 → ε_in = 0.151 |
| e1 | −0.495 / mag ΔG | ε_in(G 9, ΔG 3) = 0.039 |
| e2 | +0.632 / mag G | ε_in(G 6, ΔG 0) = 0.026; ε_in(G 12) = 0.54 |
| ε_gr | 0.0932 | kept: fixing it at 0 (and refitting e0–e2) costs Δnll = 9.0 |

The calibrated range is G 2.5–11.3 (ORB6) plus the WDS sample at G ≈ 9.6. For G > 12, ε_in is the extrapolated
slope (→ 0.94 at G 16, ΔG 0). The parent table already flags G < 6 as extrapolation of the saturation and gate
treatment.

What ε_gr stands for in DR3: DR3 created no sources from IDU multi-peak detections ("As of DR3, DPAC has only
considered sources that were resolved (or partially resolved) on board", Holl+2023b §3.1). The DR3 fit uses this
channel mainly for WDS at 0.2–0.3″ and for AC-separated pairs. In both places the model's SM test is too coarse:
its equal-pair resolution is 0.23″ AL (de Bruijne+2015: 0.23″, 95 %) but about 1.15″ AC (de Bruijne+2015: 0.70″).
So in DR3, ε_gr is a stand-in for on-board detections that the SM model misses. In DR4 the same channel is where
real on-ground (DIPD) source creation enters (Holl+2023b §7.7; DR4 data model `matched_multi_peak_transits`).

Tested and not adopted: the Torra+2021 §6 cross-match split rule. Within 1″ of an existing source, a cluster becomes
a source only when it holds more than 20 % of the detections. It raises N14 survival at 0.5–1″ from 0.26 to 0.39
(DR3 0.43), but the joint nll gets worse by 12 (ORB6 +9, WDS +10, N14 −7); commit f9f76d0,
`data/calib/onground/tests/detection_fit_xmsplit.json`.

## Comparison with DR3 (`compare.jl` → `tables/onground_detection_vs_dr3_v1.csv`)
| target | tolerance | production `p_sm` | `p_det` |
|---|---|---|---|
| Paper II s10/s50/s90, ΔG ≤ 4 (mid, faint), ≤ 2 (bright) | ±0.25″ (R3) | 54/69 | **69/69** |
| Paper II, larger ΔG (known open) | ±0.25″ | 48/120 | 48/120 |
| WDS P(two) at 0.2/0.3/0.4″ | ±0.05 | 1/3 (0, 0, 0) | **3/3** (0.011, 0.202, 0.504 vs 0.030, 0.175, 0.508) |
| N14 survival | ±0.1 (R5) | 28/30 | 28/30 |
| N14 2p fraction, model V < 9 lower bound ≤ DR3 + 0.05 | — | 27/30 | **30/30** |
| ORB6 resolved fraction (ΔG < 3) by G × ρ | ±max(0.1, 2 SE) | 16/18 | 15/18 |
| continuity at the table edge | 1e-3 | 28/36 | **36/36** |

Mid bin, ΔG 0 (Paper II prior 0.43/0.60/0.84″): production 0.75/0.80/0.93, `p_det` 0.32/0.62/0.84. Faint bin,
ΔG 0: `p_det` 0.26/0.37/0.73. Its G slope makes G ≈ 10.5 primaries resolve better than WDS's G 9.6 pairs.

What this does not fix, or newly misses:
- **Paper II at ΔG ≥ 4 (bright) and ≥ 8 (mid, faint).** The model resolves too easily, e.g. mid ΔG 10 s50 2.17″
  against 2.93″. This is outside the box, unchanged from production, and is an open per-source deficit. The veto floor (0.117) keeps p_t ≥ 0.117·D at any separation.
- **ΔG 2–4 inside 1″.** P(resolved) still rises steeply near 0.8–1.0″ (mid ΔG 3: 0.09 at 0.8″, 0.76 at 1.0″,
  0.99 at 1.25″). The DR3 data agree that this regime resolves poorly (ORB6: 0/33 at ΔG 3–4.5 inside 0.9″; 11 % at
  ΔG 2–3, 0.6–0.9″). Paper II's s10 = 0.56″ there is interpolation between its prior and the large-ΔG data, not a
  measurement (`targets/SOURCES.md`).
- **N14 survival at 0.5–1.5″, ΔG < 2.** DR3 0.43 and 0.75 against model 0.26 and 0.62. Independent per-transit
  detections cannot give both ORB6's low resolved fraction and N14's high survival of the survivors.
- **ORB6 at 0.7–1.0″ (G 6–8)**, 0.49 against 0.30, and at 0.30–0.45″ (G 8–13), 0.11 against 0/24. In ORB6, DR3
  resolved no pair at 0.18–0.45″ (0/145), while WDS pairs at 0.3–0.4″ are resolved. ORB6 pairs there have periods
  of decades: orbital motion during DR3 and orbit-prediction errors at the 0.15″ matching tolerance are possible
  causes, and neither is in a per-transit model.
- **The 2p fraction is not a constraint on p_t.** DR3 companions at 0.5–1.0″ (ΔG < 2) are 82 % 2p with 43 %
  per-transit survival. That many transits fill ≥ 9 visibility periods, so their 2p solutions come from the 5p
  acceptance (σ5d, blended astrometry). The model's V < 9 fraction is a lower bound (0.64).
- **The closure** moves P(resolved) by at most 0.13 (ΔG 10, 2.5″) and p_det by up to 0.745, at the edge cell
  itself (ΔG 6, ρ_AC 3″, where the SM test still fails against the AC wing). A grid extending to about 6″ would
  replace the ramp. That is cheap for this column but needs far-field values for the IPD columns.

## det2: the absolute on-board detection threshold (2026-11-27)
**The problem.** d_sm is a *relative* test: the companion's SM prominence P must clear τ = κ_SM σ_P + η_SM I_saddle,
d = Φ((P − τ)/σ_P). The E4 fit put κ_SM at its lower bound (e⁻³ = 0.0498; the bright calibration pairs constrain
η_SM, not κ_SM), so for a companion with vanishing S/N (P/σ_P → 0) d → Φ(−κ_SM) ≈ 0.48. There was no absolute
flux threshold: det1 gave p_det 0.45 for a G 23 companion of a G 19 host at 1.5″ along scan, 0.27 for G 17 + ΔG 6,
and 0.92 for a G 21.9 companion at 3.9″ of a G 16.6 host.

**The physics.** The VPU detects a source in the sky mapper, estimates G_VPU from its SM flux, confirms it in AF1,
and assigns a window only when G_VPU ≤ 20.7 (Gaia Collaboration, Prusti+2016 §7.5: "This threshold has been set to
G = 20.7 mag. The onboard magnitude estimation … has an error of ∼0.1 mag. Hence, the faint-end completeness … is not
sharp … incompleteness starting just fainter than 20 mag, whereas object detections as faint as 21 mag are present";
Cantat-Gaudin+2023 §2.4: a window only if G_onboard < 20.7 for that transit; Prusti+2016 §3.3.6: on-board deletion
of faint data rises to 100 % at G > 20.5; de Bruijne+2015 §2.2: the SM flux threshold, nominally G 20). In
GaiaTwin's detector model an isolated G 20.7 star has SM peak S/N ≈ 7, so the magnitude limit, not the S/N, sets the
faint end; the SM photon noise on G_VPU is 0.07 mag there.

**The model.** `VPUThreshold` (src/onboard/sm_resolution.jl), a field of `SMResolution`: G_VPU = G + e, e a
two-Gaussian mixture, detected if G_VPU ≤ g_lim:
V(G) = (1 − f_wide) Φ((g_lim − G)/σ_core) + f_wide Φ((g_lim − G)/σ_wide). `resolve_prob(::SMResolution, …)` =
`sm_local_resolve_prob` (the previous relative test, unchanged) × `onboard_detect_prob(on, G + dG)`.
V multiplies every channel of p_det (ε_gr stands for on-board detections the SM model misses) and the closure's edge
value (V·S, which GaiaTempest applies beyond the extent from the table's `detection_isolated_G/_p` metadata).

**Calibration** (`fit_vpu_threshold.py` → `data/calib/onground/vpu_threshold.json`). A random 300,000-row subset of
DR3 gaia_source (`gaia/dr3-prefetch/tap/nmin/random300k`), |b| > 30° (13,187 sources at 17 < G < 21 in 812 HEALPix
nside-16 pixels). K = matched_transits against the bright (15 < G < 18.5) sources of the same pixel (V relative to
them, so 1 at bright G: dead time and losses common to all magnitudes stay out), K ~ Bin(N, q V(G)) with N from the
pixel's bright K, truncated at K ≥ 5 (DR3's N_min). Moment fit in 0.125-mag bins:
g_lim **20.703**, σ_core **0.124** (Prusti: ∼0.1), σ_wide **0.557**, f_wide **0.801**, q 0.999; χ² 41.0 / 32 bins.

| G | n | ⟨K/K_ref⟩ DR3 | model (truncated) | V(G) |
|---|---|---|---|---|
| 19.94 | 484 | 0.946 ± 0.010 | 0.930 | 0.932 |
| 20.19 | 585 | 0.850 ± 0.009 | 0.857 | 0.858 |
| 20.44 | 680 | 0.736 ± 0.008 | 0.741 | 0.743 |
| 20.69 | 785 | 0.524 ± 0.006 | 0.520 | 0.519 |
| 20.94 | 790 | 0.276 ± 0.005 | 0.284 | 0.276 |

One Gaussian: g_lim 20.697, σ 0.421, χ² 101; with SM photon noise added the noise term goes to 0 (χ² 104);
logistic: centre 20.698, scale 0.255, χ² 75. Robustness of the mixture: |b| > 50° g_lim 20.77; |b| > 15° 20.72;
G < 21.25 or < 20.875: 20.70–20.71; σ_wide 0.53–0.58 throughout. Literature for comparison: Boubert & Everall 2020
(DR2, Model T, sparsest fields) θ/θ_plateau ≈ 0.96 / 0.86 / 0.71 / 0.34 at G 20 / 20.5 / 20.7 / 21 (here 0.92 / 0.70
/ 0.50 / 0.24): theirs is ≈ 0.15 mag fainter; Castro-Ginard+2026 argue Boubert's θ is inflated near the limit (the
scan counts were rebuilt from the same detections). Cantat-Gaudin+2023's catalogue-level S(G) (≥ 5 transits) at
M₁₀ = 21.0 (0.97 at 20.7, 0.73 at 21.0) is consistent: with ~45 DR3 transits, V(21.0) = 0.24 still gives K ≥ 5.
Crowding (VPU resources) is not in V: at |b| > 0° the efficiency falls from G 18.5 on.

**Before/after on the calibration data.** The DR3 calibration pairs (ORB6 G ≤ 11.3, ΔG ≤ 9; WDS G ≈ 9.6; N14 ΔG < 6)
have V = 1 to 1e-5: nll 834.389 with and without the threshold, and the refit (`calibrate.jl`, starting at det1)
returns det1's e0–e2, ε_gr unchanged. κ_SM is not refitted: it is at its bound and unconstrained by these data, and
with V in place the vanishing-S/N limit no longer depends on it. Scorecard (`compare.jl` with det1's fit as the
reference, `tables/onground_detection_vs_dr3_det2.csv`): every pass count unchanged (Paper II regime 69/69, large ΔG
48/120, WDS 3/3, N14 28/30 and 30/30, ORB6 15/18, edge 60/60 including G 17 and 19). What moves: Paper II faint bin
at ΔG 9–10 toward DR3 (ΔG 10: s50 2.20″ → 2.33″, s90 2.72″ → 4.17″, DR3 3.53″ / 5.14″; ΔG 9.5 s90 2.49″ → 2.80″) and
N14 at ΔG 8–10 by ≤ 0.011 (survival) / 0.06 (2p bound).

**What V does to p_det** (G22 table): unchanged where G + ΔG ≤ 18.5 (|Δ| ≤ 3e-5); mean ratio det2/det1 0.91, 0.69,
0.23, 0.058, 0.0075, 0 at G + ΔG = 20, 20.5, 21, 21.5, 22, 23; det2 = V · det1 to 6e-8 on every cell.

**The primary.** The table is conditional on the primary being windowed in the transit, and GaiaTempest evaluates it
on the observed transits of the target, so that conditioning is right for p_det and the detection flags. It is not
right for catalogue resolution of faint pairs: the companion can also be detected in transits where the primary was
not (V(G_primary) < 1 above G ≈ 20), and those count towards its N_min. For a G 20.5 host (V 0.70) and ΔG 1 at 2–4″,
P(resolved) is 0.57 on the observed transits against 0.85 on all scan transits (120); for G 21, ΔG 0.25: 0.32 vs
1.00; negligible for hosts brighter than G ≈ 20.3 or ΔG ≳ 1.5 at G 21. (Independent G_VPU errors assumed; if the
wide component is common to both stars of a transit, the effect is smaller.) For simulations, thin a faint source's
own transits with `onboard_detect_prob(onboard, G)`.

**ε_in at faint G.** logit ε_in = e0 + e1 ΔG + e2 (G − 9) is calibrated on G 2.5–11.3 and extrapolates to
0.94 (ΔG 0) / 0.69 (ΔG 4) at G 16 and ≥ 0.97 at G ≥ 19, against 0.43 / 0.06 at G 11.3. No data on disk constrain
it fainter than G ≈ 11.6 (the WDS sample's limit). Inside the conflict box (|ρ_AL| < 1.28″, |ρ_AC| < 0.74″) p_det
is proportional to ε_in, so at G ≳ 14 it is uncertain by up to a factor of ~2 (ΔG 0) to ~10 (ΔG 4) between the
extrapolation and a cap at the G 11.3 value. V now caps the faint end (G + ΔG > 20.7). A DR3 test: the separation
distribution of faint high-latitude DR3 pairs (dN/d log ρ at 0.4–1.3″ relative to 2–3″) at G 15–18 against G 9–11,
or DR4 per-transit presence (below).

## Build
All of it runs on this machine; no cluster is needed.

| step | command | measured |
|---|---|---|
| SM components on the parent grid | `julia +1.12.1 -t 10 --project=scripts scripts/onground/sm_components.jl <parent.arrow> <comp.arrow> 32` | 4.8 min, 10 threads, < 2 GB |
| calibration (optional, repeats the committed fit) | `julia +1.12.1 -t 14 --project=scripts scripts/onground/calibrate.jl <comp.arrow> 150` | 10 min, 14 threads, < 4 GB |
| export | `julia +1.12.1 -t 4 --project=scripts scripts/onground/export_detection.jl <parent.arrow> <comp.arrow> data/calib/onground/detection_fit.json <out.arrow>` | 36 s, 1.4 GB |
| VPU threshold fit | `python3 -W ignore scripts/onground/fit_vpu_threshold.py gaia/dr3-prefetch/tap/nmin/random300k data/calib/onground/vpu_threshold.json` | 2 min |
| scorecard | `julia +1.12.1 -t 14 --project=scripts scripts/onground/compare.jl <comp.arrow> data/calib/onground/detection_fit.json <out.csv>` | 5 min |

Built on 2026-11-24: `$GAIATWIN_PROJECT/gaia/pop-synth/refsbc_tables/response_wfe_fov_full_cv1_det1.arrow`,
`table_version = wfe_fov_full/5231fe3/phoenix/v3grid/cv1/det1`. It is the cv1 table with every column and row
unchanged, plus `p_det` and `detection_*` metadata. The SM components are at
`$GAIATWIN_PROJECT/gaia/GaiaTwin-onground-data/sm_components_cv1_ph32.arrow`. The export refuses to
overwrite a file, refuses a dirty `src/` or `scripts/onground`, and checks the grid row by row and the closure at
every edge cell.

Built on 2026-11-27 (det2): `$GAIATWIN_PROJECT/gaia/pop-synth/refsbc_tables/response_wfe_fov_full_G22_cv1_det2.arrow`,
`table_version = wfe_fov_full/5231fe3/phoenix/v3gridG22/cv1/det2`, from the G22 cv1 parent, SM components
`$GAIATWIN_PROJECT/gaia/GaiaTwin-onground-data/sm_components_G22_cv1_ph32_det2.arrow` (rebuilt on fir
with `sm_local_resolve_prob`, same 32 phase streams; d_sm equal to det1's components to 1e-29) and the det2 fit. Every
parent column is bitwise identical; only `p_det` and the `detection_*` metadata differ from det1 (new keys
`detection_threshold`, `detection_isolated_G`, `detection_isolated_p`).

## For GaiaTempest (det2)
- Read `detection_isolated_G/_p` (V of an isolated source vs its own G, JSON arrays, 0–26 in 0.02) and return
  V(G + |ΔG|) · S beyond the extent, where it returned S. det1 tables have no such key and are to be refused.

## For GaiaTempest
- **Column.** `p_det` (Float32, same grid and row order). It **includes** the ground veto S.
  `companion_detection_prob` should read `p_det` where it reads `p_sm` today. Beyond the extent it keeps returning
  `veto_survival(E4_VETO, |ΔG|, ρ)`, which is exactly the table's edge value (continuity checked to 5e-6 with
  GaiaTempest's own `load_response_table` and `companion_detection_prob`).
- **Do not replace `p_sm` elsewhere.** `rvs_fate_probs` (src/rvs-l1.jl) uses `p_sm` as "the companion has its own
  window". An in-box or on-ground detection gives no RVS window of its own, so that use stays on `p_sm`.
- **The change.** `load_response_table` must also read the column, and `companion_detection_prob` then reads it.
  For example, add a `p_det` field to `ResponseTable`, read it with `shape(t.p_det, :p_det)` (required column),
  define `companion_detect_prob(R::ResponseTable, …) = _table_interp(R.p_det, R, G, abs(dG), rho_al, rho_ac)`, and
  replace the one line in `companion_detection_prob` that calls `onboard_resolve_prob` with it. A table without
  `p_det` (cv1 and older) must then fail to load for the detection path. That is a hard error, not a fallback to
  `p_sm`.
- **Duplicate radius.** The DR3 calibration used 0.18″; GaiaTempest applies the DR4 0.12″.

## DR4 recalibration (open; data from 2026-12-02)
- Per-transit presence of the companion source: `epoch_astrometry` rows per (source, transit) of both components,
  against the primary's transits, as a function of (ρ_AL, ρ_AC, G, ΔG). This measures p_det directly, not through
  N_min. Refit ε_in(G, ΔG) and ε_gr per transit, and the veto S, including its floor.
- `matched_multi_peak_transits` (transits where the source was matched as one of > 1 DIPD peaks) separates the
  on-ground channel from the on-board one. Expect ε_gr to rise well above its DR3 stand-in value (Holl+2023b §7.7:
  resolution "vastly improved").
- `transit_proc_flags` 1/2/3 and the per-CCD `multipeak` and `blended` flags of the primary: the shape p_mp,c of the
  on-ground channel.
- `matched_semesters` and `spurious_class` (bit 3: one on-board detection without an on-ground solution; bit 4:
  spike pattern) to separate the veto's spike rejection from detection.
- The DR4 duplicate radius (0.12″, with chains) and the DR4 source-acceptance rules (online documentation
  chapter 18): N_min may differ from DR3's 5.
- A DR4 contrast curve recomputed with the Paper II method, and the WDS/ORB6 fates on DR4, as the source-level checks.
