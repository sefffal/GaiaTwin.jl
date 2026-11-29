# 5. Detector and windows

## Windows

Gaia does not read whole CCDs. The on-board software detects each source in the sky mapper and assigns it a window
in the astrometric field whose size and sampling depend on its on-board magnitude ([`FlightAFWindows`](@ref); Rowell
et al. 2021, Table 1):

| class | G | AF2–AF9 window |
|---|---|---|
| WC0 | ≤ 13 | 18 × 12 pixels, 2-D |
| WC1 | 13–16 | 18 samples along scan, each binned over 12 pixels across scan |
| WC2 | > 16 | 12 samples along scan, binned over 12 pixels |

A pixel is 58.9 mas along scan and 176.8 mas across. The window class follows the on-board magnitude, which scatters
about the true G (`gvpu_sigma`, larger for saturated stars). Windows can be centred on the primary or, with
[`OnboardCentring`](@ref), on the simulated on-board detection, which for a close pair sits between the components.

![One noisy AF window in each class; electrons per CCD against G with the gates; the gate table](../assets/figures/detector_windows.png)

## Gates, saturation and noise

[`GateTableDetector`](@ref) integrates a star over 4494 TDI lines (4.42 s) unless it is bright enough to saturate,
in which case the flight gate table shortens the integration to 2900, 2048, 1024, 512, 256, 128 or 16 lines (DR3
documentation, Table 1.3). The gate is the longest whose core does not saturate; the thresholds are saturation onsets
derived from the full-well capacities (Lindegren et al. 2021, Fig. 4, agrees to about 0.3 mag). Samples above the full
well (1.9 × 10⁵ e⁻ per pixel, 2.4 × 10⁵ e⁻ per binned sample) are clipped. The sky mapper always runs in gate 12.

Each sample gets photon noise, a background and the on-orbit read noise (4.48 e⁻ in AF, 10.99 e⁻ in SM; Crowley et
al. 2016). [`CCDEffects`](@ref) adds the brighter-fatter effect (`bf_al`, `bf_ac`), charge-transfer inefficiency
(empty traps met by a window, growing with the time since the last charge injection: `cti_traps`), which distorts
the image along scan as a function of the flux, full-well scatter between columns, and blooming.

A gate set by any bright star on the same TDI lines applies to every window on those lines, from either field of view:
see [other sources in the window](crowding.md).

!!! note "Simplification"
    The gate thresholds are derived rather than published flight values, and the window class uses a parametric
    on-board magnitude error. CTI is a trap model of the charge-injection phase, not a pixel-level model with the real
    illumination history; cosmic rays are not simulated.
