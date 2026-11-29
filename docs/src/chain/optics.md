# 4. Optics

## The image model

The image-level optics, [`WFEOptics`](@ref), compute the Fraunhofer diffraction pattern of Gaia's 1.45 m × 0.50 m
rectangular pupil with a low-order wavefront error ([`WFE`](@ref): defocus, coma, astigmatism and cross terms as
Legendre modes on the rectangle, in nm rms). The pattern is summed over the wavelengths of one component's spectrum,
weighted by its G-band photons, then convolved with the detector's smearing (a Gaussian for charge diffusion and TDI,
the across-scan motion during the integration, and the pixel box). Because the wavefront error is fixed in nm, its
phase scales as 1/λ, so the image is chromatic.

Every component is imaged with its own spectrum and the images are added; no blend colour is applied to the truth.
The tables are cached per (field of view, CCD, row class, spectrum, smear), [`psf2d`](@ref).

![The 2-D PSF of a 5800 K star through each telescope; the AL line-spread function at three temperatures; AL width and chromatic shift against ν_eff](../assets/figures/optics_psf.png)

The main features, with the calibrated defaults of [`rung2_wfe`](@ref):

- **Two telescopes.** The two fields of view have their own wavefronts. By default FoV 2 sees FoV 1's wavefront with
  the along-scan-odd modes reversed ([`mirror_al`](@ref)), so an AL coma of 10 nm makes the line-spread functions
  asymmetric in opposite senses and their centroids move in opposite directions with colour (panel e), while their
  widths are equal (panel d).
- **Width.** The AL FWHM is 1.80 pixels at ν_eff = 1.43 µm⁻¹ and grows towards the red. Across scan the profile has
  a sharp core and 30 % of the light in a 400-mas wing; a further 5 % sits in a scattered halo (a Lorentzian of
  half-widths 300 mas along and 870 mas across scan).
- **The focal plane.** AL defocus and coma vary linearly over the nine AF strips and the CCD rows (`ccd_coma`,
  `row_coma`, `n_rows`), so image width and asymmetry differ from CCD to CCD.
- **Time.** The image widens between decontaminations and refocusings (Rowell et al. 2021, Table 6 and Fig. 9): an AL
  defocus grows from zero after each reset (`time_defocus`; 15 nm widens the FWHM by about 3.5 %), see
  `time_wfe`.
- **Motion.** The across-scan motion of the image during an integration (up to about 0.18″ s⁻¹, over 4.4 s
  ungated) smears it across scan; a gated integration is shorter and its image sharper.

## The template

DPAC fits each window with a calibrated template, not with the truth. [`DPACTemplate`](@ref) sets what the template
knows: whether it is calibrated per field of view and per CCD, whether it carries the transit's across-scan smear,
which colour it is built for (the blend's measured ν_eff for five-parameter sources, the default colour for
six-parameter ones), and how far it lags the time-dependent widening (`lag`; the calibration follows the widening with
a delay, Rowell et al. 2021, §3.4.5). The difference between template and truth is what makes the fitted centroid of
a single star depend on its colour and on time, and what makes the centroid of a blend differ from its photocentre.

[`lsf_moments`](@ref) gives the width, centroid and skewness of an AL line-spread function; [`chromatic_coeff`](@ref)
the shift of the fitted position per unit ν_eff when a star is fitted with the default-colour template, which is the
coefficient of the pseudocolour in a six-parameter solution.

!!! note "Simplification"
    The sky mapper uses the same 2-D model with its wavefront scaled by 1.26 and 2 × 2 binned samples. For the RVS
    window only the across-scan profile is taken from the wavefront PSF at the RVS wavelengths ([`rvs_ac_cum`](@ref));
    the spectrograph's own optics are not modelled. BP and RP use aperture fractions, not images.
