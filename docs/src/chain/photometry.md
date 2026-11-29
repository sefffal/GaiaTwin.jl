# 2. Spectra and passbands

A component's spectrum enters the simulation in three ways.

**Photon rates.** The electrons a component deposits in a band are the integral of its photon spectrum, F_λ λ, times
the band's throughput. GaiaTwin uses the Gaia EDR3 passbands (Riello et al. 2021) for G, BP and RP, and the RVS band
(846–870 nm) for the spectrograph. Magnitudes are on the Vega system with the EDR3 zero points.

**Image shape.** The telescope's image depends on wavelength, so the image of a star depends on its spectrum. The
optics layer builds each component's image as the photon-weighted sum of monochromatic images over the G band
([`sed_weights`](@ref)), so a red star has a wider image than a blue one, and the two telescopes' images shift in
opposite directions with colour (see [Optics](optics.md)).

**Colour as DPAC measures it.** DPAC characterises a source's colour by its effective wavenumber ν_eff, the
photon-weighted mean of 1/λ over the BP and RP bands (Lindegren et al. 2021, §2.3), and calibrates its image
templates as a function of it. [`nu_eff`](@ref) computes it from a spectrum, [`blend_nu_eff`](@ref) for an unresolved
pair (what DPAC would measure for the blend), and [`teff_of_nu`](@ref) inverts it. Sources solved with five
astrometric parameters are fitted with the template at their measured ν_eff; six-parameter sources use the default
ν_eff = 1.43 µm⁻¹ and solve for a pseudocolour.

![EDR3 passbands with the RVS band and the G photon weights of a cool and a hot star; ν_eff against T_eff; G_RVS − G along the main sequence](../assets/figures/photometry_passbands.png)

The giant grid of the PHOENIX library covers 3500–6000 K, hence the shorter curve in panel b. G_RVS is computed from G
and G_RP with the relations of Sartoretti et al. (2023), [`grvs_from_g_rp`](@ref).

## Release photometry

- **G** is the flux of the IPD's window fit, per CCD and averaged per transit (see
  [photometry and spectra](spectra.md)). It inherits the fit's response to neighbours inside the window.
- **BP and RP** are aperture sums over the 3.5″ × 2.1″ XP windows ([`XPWindows`](@ref)): each source contributes the
  fraction of its flux inside the window ([`xp_fraction`](@ref)), which includes light from the other field of view
  at the BP and RP CCDs.
- **C\*** is the corrected flux excess of Riello et al. (2021): (I_BP + I_RP)/I_G minus its colour baseline
  ([`cstar_baseline`](@ref)), with the scatter of isolated stars ([`sigma_cstar`](@ref)).

!!! note "Simplification"
    BP and RP are aperture photometry: GaiaTwin does not yet simulate dispersed XP epoch spectra.
