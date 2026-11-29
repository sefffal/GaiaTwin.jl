# 10. Photometry and RVS spectra

## RVS epoch spectra

The Radial Velocity Spectrometer disperses the light of each source along scan over 846–870 nm, at a resolving power
of about 11 500, onto three CCDs. GaiaTwin builds the window's content from the spectra of every component and
neighbour in it:

- [`RVSLibrary`](@ref) holds PHOENIX-ACES spectra on a common log-wavelength grid, convolved with the instrumental
  profile and normalised over the RVS band;
- [`composite_pixels`](@ref) adds the components' spectra, each Doppler-shifted by its velocity and scaled by its
  electrons (zero point G_RVS = 21.317, Sartoretti et al. 2023);
- [`dr4_epoch_spectrum`](@ref) samples the composite on each CCD's native pixels (0.0245 nm) with its own sub-pixel
  phase and noise, interpolates each onto the 961-bin DR4 grid and averages the three, as in DR4's
  `epoch_rvs_spectrum`, then normalises by the median of the brightest 30 % of bins.

A neighbour's spectrum falls on the window displaced along the dispersion by its along-scan offset: one along-scan
pixel is one spectral pixel, about 8.5 km s⁻¹. A source 1.2″ along scan therefore appears shifted by some 170 km s⁻¹,
and from up to about 66″ along scan part of its spectrum still overlaps the window.

![DR4-format epoch spectra at two magnitudes; a neighbour's dispersed spectrum in the window; epoch RVs of a binary with a faint and a bright secondary; epoch G of a real star with and without the other field of view](../assets/figures/spectra_rvs.png)

## Epoch radial velocities

[`rvs_epochs`](@ref) measures each epoch's RV by cross-correlating the noisy composite with a single template at the
primary's parameters, as DR3 used one template per source, and estimates its photon-noise error from the curvature of
the cross-correlation. A faint secondary leaves the primary's velocity curve (panel c, blue); a bright one blends its
lines with the primary's and damps the measured amplitude (red). [`sb2_fit`](@ref) fits two templates at once
(TodCor-like) to decide whether an epoch would be flagged double-lined, and [`rv_statistics`](@ref) computes the
DR3-style `rv_amplitude_robust` and constancy p-value.

Not every transit yields an RV. [`rvs_transit_fates`](@ref) gives, per transit, the probability of each cause in
[`RVS_FATE_CAUSES`](@ref), each tied to its DR4 flag and to whether it can depend on the companion: clean; blended with
a neighbour unknown to DPAC; deblended (a neighbour with its own window, modelled out); deblending failed; removed for
bright contamination (a catalogued source brighter than G_RVS + 3 within the contamination area); double-lined; or
lost for reasons independent of the scene (the RVS strip covers rows 4–7 only, plus instrumental losses; calibrated on
isolated DR3 stars, of whose scan-law transits 45 % give an RV). The other field of view enters through
[`strip_scene`](@ref), with the same fate rules.

!!! note "Simplification"
    Panel b adds the neighbour's whole spectrum, shifted; the test-set generator also cuts it at the window and the
    RVS filter edges. The spectrograph's own line-spread-function variations and the RVS wavelength calibration are
    not modelled; an epoch floor calibrated on isolated stars stands for them.

## Epoch photometry

[`epoch_photometry`](@ref) turns the IPD's fitted fluxes into per-CCD and per-transit G magnitudes and computes BP and
RP per transit from the aperture model; `phot_floor` sets the per-CCD calibration scatter that, added to photon and
read noise, reproduces the scatter of isolated DR3 stars. Because G is a fitted flux, neighbours in the window change
it in the same way they change the centroid (panel d: the transits with an other-field-of-view source in reach).
