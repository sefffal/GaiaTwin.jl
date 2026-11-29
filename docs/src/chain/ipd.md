# 8. Image parameter determination

Each AF window is reduced to an along-scan position, a flux and a set of flags by fitting a template. GaiaTwin's
image-level IPD, [`WatershedIPD`](@ref), does what DPAC's does in its main features:

- a maximum-likelihood fit of the single-star template (see [Optics](optics.md#The-template)) to the noisy samples,
  for the AL position and the flux (and, in 2-D windows, the AC position);
- before the fit, a watershed segmentation of the window: a secondary peak that is significant (noise threshold
  `kappa`, relative prominence `eta`) is masked, its samples excluded from the fit, and the window is flagged
  multi-peak (DR4 `ccd_proc_flags` bit 14, "non-target masked"). The fit keeps the significant peak the window was
  placed on;
- window conflicts and truncation with brighter neighbours, as on the [crowding](crowding.md) page.

[`ccd_observations`](@ref) returns the per-CCD centroids, multi-peak flags and fitted fluxes; [`simulate`](@ref)
combines them per transit.

![The fitted centroid of a pair against its along-scan separation, relative to the photocentre; the fraction of windows flagged multi-peak; the per-CCD centroid scatter of an isolated star](../assets/figures/ipd_pairs.png)

For a pair (panel a, G₁ = 13, a 2-D window of ±530 mas along scan), the response has three regimes:

- **Unresolved** (ρ ≲ 100 mas): the window holds one blended peak, and the centroid follows the photocentre, offset
  by the difference between the blend's image and the single-star template.
- **Partly resolved** (≈ 150–600 mas): the secondary is a separate, significant peak; it is masked and flagged
  (panel b), and the centroid returns to the primary, with a residual pull from the secondary's light under the
  primary's peak that is not masked.
- **Outside the window**: the secondary contributes only its wings, and, if bright enough, gets a window and a source
  of its own (decided by the on-board layer).

Between the regimes the centroid depends on the sampling phase and the noise of each CCD, so a pair near the
transition produces excess scatter rather than a fixed offset; this is where a photocentre model of the data is
furthest from Gaia's behaviour.

Panel c is the per-CCD AL precision of an isolated star: 0.07–0.13 mas for G ≤ 13, 0.18 mas at G = 15 and 2 mas
at G = 20, with the steps of the window classes and gates.

Close-pair statistics are calibrated against Gaia DR3: the fraction of windows flagged multi-peak and the excess noise
as functions of separation and contrast for known binaries, and the separations at which pairs get two sources. The
regression suite (`test/regression`) scores each configuration of the ladder against those targets.
