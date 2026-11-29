# 7. Attitude and micro-clanks

Gaia's along-scan positions are measured relative to the attitude, which DPAC reconstructs from the observations
themselves. Whatever the reconstruction misses is common to every source observed at that moment, in both fields of
view, and passes into their centroids.

## Micro-clanks

The largest high-frequency attitude disturbances are micro-clanks: small, sudden rotations of the spacecraft,
thought to be thermo-mechanical releases in the structure. GaiaTwin's [`MicroClanks`](@ref) draws them as a Poisson
process with 120 per 72 minutes above 0.3 mas (jumps of 0.3–4.3 mas; Lindegren et al. 2016, Appendix E.4), a power law
dN/dJ ∝ J⁻² down to 0.05 mas, and linear ramps of 0.05–0.5 s.

The reconstruction follows Lindegren et al. (2018, §3.2):

1. clanks are detected with probability Φ((|J| − 0.3 mas)/0.08 mas), and the detected ones are subtracted with errors
   in timing (0.03 s) and amplitude (10 % ⊕ 0.03 mas);
2. the remainder is fitted by a cubic spline with knots every 5 s to 0.2-s bins; with its own 30-s component removed
   this is the high-frequency corrective attitude q_c;
3. the primary attitude is a cubic spline with knots every 30 s fitted to the observations after q_c.

EDR3 applied no corrective attitude to WC0b windows (11.5 ≤ G < 13), which therefore see the residual of the primary
attitude alone.

![Two minutes of true attitude and its reconstruction; the residual with and without the corrective attitude; the residual in a CCD centroid for three window classes; its correlation between the CCDs of a transit](../assets/figures/attitude_clanks.png)

## What a centroid inherits

A centroid inherits the residual averaged over its CCD's integration, whose length is the gate's
([`attitude_residual`](@ref), [`ccd_attitude_residuals`](@ref)). Gated (bright) stars average over a shorter time and
see more of it. With the defaults:

- 119 clanks above 0.3 mas per 72 minutes; 11.6 % of ungated integrations are disturbed (EDR3: at least about 10 %);
- residual rms 15 µas for an ungated CCD, 36 µas in gate 8, and 0.34 mas (median 0.13 mas) without q_c (panel c);
- adjacent CCDs are anti-correlated (−0.58, panel d): a step between two integrations shows up with opposite signs,
  so a transit's nine CCDs average it down faster than 1/√9.

The process is keyed on mission time ([`AttitudeNoise`](@ref) caches 600-s blocks), so every source observed at the
same time gets the same residual: a target and its resolved companions or neighbours share it, as they do in Gaia
data. [`simulate`](@ref) adds it to the per-CCD centroids when given `attitude` and the transits' times at Gaia
(`t_gaia`). [`attitude_monitor`](@ref) emulates the co-temporal residuals of many sources, the quantity one would
use to calibrate the process against DR4.

!!! note "Calibration"
    These parameters reproduce the published orders of magnitude (EDR3's median attitude-plus-calibration excess of
    76 µas, a factor of about three where q_c is missing) but have not been fitted to DR4's co-temporal residuals.
    DR4's `centroid_pos_error_al` is the IPD's formal error, so the residual is added to the centroids, not to the
    published errors.
