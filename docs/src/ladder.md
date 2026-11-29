# Fidelity ladder

Every layer has rungs of increasing fidelity, nested so that a higher rung reduces to the lower one when its extra
effects are switched off. A simulation is quoted against its configuration: an approximation that the simulator and a
pipeline share is invisible to a comparison between them.

| rung | what it is | preset |
|---|---|---|
| 0 | centroid = photocentre, Gaussian per-transit noise, plain five-parameter least squares | [`rung0`](@ref) |
| 1 | a separable symmetric polychromatic PSF fitted to a noiseless blended window; prominence multi-peak test; sky-mapper resolution with a conflict box; DR3-calibrated | [`rung1`](@ref), [`rung1_v1`](@ref) |
| 1.5 | rung 1 with the flight window table, the gate table with saturation, the full sky-mapper field, robust AGIS weights and the on-board veto | [`rung1p5`](@ref), [`rung1p5_e1`](@ref), [`rung1p5_e2`](@ref), [`rung1p5_e4`](@ref) |
| 2 | noisy windows fitted by maximum likelihood with watershed masking of secondary peaks, a template that differs from the truth | [`rung2_e3`](@ref), [`rung2_e3b`](@ref), [`rung2_ref`](@ref), [`rung2_wc`](@ref) |
| 2 (image level) | the 2-D wavefront PSF per field of view, CCD and time; the sky mapper on the same PSF; window centring at the on-board detection; window conflicts and truncation; CCD effects | [`rung2_wfe`](@ref) |

Rung 1 is frozen as a parity fixture: it reproduces an earlier Python implementation of the DR3-calibrated close-pair
simulator exactly (`test/parity`), and fixes arrive as new rungs, not as edits to it. [`with`](@ref) replaces one layer
of any preset.

## Calibration targets

The regression suite (`test/regression`, run when `GAIATWIN_DATA` points to the prepared DR3 samples) scores a
configuration against Gaia DR3:

- the fraction of windows flagged multi-peak against separation and contrast, for known binaries and isolated stars;
- the excess noise (UEVA) of binaries against separation and contrast;
- the separations at which pairs are resolved into two sources, per primary magnitude;
- epoch-photometry scatter, RVS fates and RV statistics, and the on-ground detection of faint neighbours.

Each configuration has a committed baseline of which bins pass, so a change that breaks a passing bin fails the suite.
