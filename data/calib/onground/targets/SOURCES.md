# Calibration targets of the source-creation detection model (scripts/onground)

| file | content | source |
|---|---|---|
| `contrast_sensitivity_{bright,mid,faint}_model_thresholds.csv` | DR3 contrast sensitivity ("Paper II"): separations of 1/10/50/90/99 % detection vs Δmag, per primary G bin (bright G < 6, mid 6–9, faint 9–12) | copied unchanged from `$GAIATWIN_PROJECT/gaia/hip-jun26/sidecars/contrast_sensitivity/` (fit_contrast_sensitivity.py, 2026-04-21) |
| `wds_near_equal_two.csv` | WDS near-equal pairs (Δm ≤ 0.25, last-epoch ρ 0.2–0.4″ as rounded to 0.1″ by the WDS summary): number with ≥ 1 DR3 source (`n`) and with two (`n_two`), per rounded ρ; median G and Δm of the whole sample | aggregated from `$GAIATWIN_PROJECT/gaia/GaiaTwin-faint-twins-20261114/rung2/flip_test/wds_dr3_fates.csv` (column `n_src`; the 27 rows with no DR3 source are dropped) |

Provenance of the Paper II thresholds (read from fit_contrast_sensitivity.py `smooth_parameters`): a column
enters the smooth curve only when its sigmoid fit is "reliable" (s50 < 200″, k > 3, ≥ 10 non-zero bins). Those are
ΔG ≥ 10.5 (bright), ≥ 9.5 (mid) and ≥ 8.5 (faint). The bright bin adds ORB9 binaries in 2-mag bins centred near
ΔG 0, 2, 4, 6, 8. The mid and faint bins have no anchor below ΔG 5, so a prior s50 = 0.6″ at ΔG = 0 is added, and
k = 15 is assumed at ΔG = 0. Between the anchors the curves are a PCHIP interpolation. So the mid and faint
thresholds at ΔG < 8.5–9.5 are the prior joined to the large-ΔG data, not measurements.
