# The chain

GaiaTwin follows the path of light and data through Gaia:

```
sources        stars with spectra, companions and orbits, the field around them (SkyUniverse)
  │            scanning law: the attitude, each source's transits (time, field of view, scan angle, CCD row)
  ▼
scene          per transit: every source whose light reaches the target's windows, with its offsets per CCD
optics         a pixel-integrated image of each component through its telescope, at its colour
detector       electrons per sample: gate, saturation, photon and read noise, charge transfer
on-board       detection in the sky mapper, window class and placement, conflicts with other windows
  ▼
IPD            a template fit of each AF window: centroid, flux, multi-peak flag
attitude       the reconstruction residual (micro-clanks) the centroid inherits
AGIS           the source update: weights, excess noise, five- or six-parameter solution
RVS, photometry  epoch spectra and radial velocities, epoch G and BP/RP
  ▼
release        epoch astrometry, photometry and spectra with their flags, plus the truth of every transit
```

Each layer is a Julia abstract type and each level of fidelity a concrete subtype. A [`TwinModel`](@ref) combines one
of each, so the type of a model names the rung of every layer:

| layer | abstract type | simplest | image level |
|---|---|---|---|
| optics | `AbstractOptics` | `PointSourceOptics` | `WFEOptics` |
| detector | `AbstractDetector` | `GateCapDetector` | `GateTableDetector` |
| windows | `AbstractWindows` | `AFWindows` | `FlightAFWindows` |
| on-board | `AbstractOnboard` | `IdealOnboard` | `VetoOnboard` around `SMResolution` |
| IPD | `AbstractIPD` | `Photocentre` | `WatershedIPD` |
| multi-peak | `AbstractMultipeak` | `NoMultipeak` | from the `WatershedIPD` segmentation |
| AGIS | `AbstractAGIS` | `PlainWLS` | `AGISRobust` |

Every call takes a `seed`, and every random draw comes from a stream keyed by (source, transit, CCD) and its purpose, so
a change of rung in one layer does not change the random numbers of another.

## The stages

1. [Sources and the sky](sources.md): the components of a system, their spectra and orbits, and the universe of
   other sources around them.
2. [Spectra and passbands](photometry.md): how a spectrum becomes photon rates in G, BP, RP and RVS, and the
   effective wavenumber that sets the image shape.
3. [Scanning law and transits](scanning.md): the attitude, the focal plane, and which transits a source gets.
4. [Optics](optics.md): the two telescopes' images and their dependence on colour.
5. [Detector and windows](detector.md): window classes, gates, saturation and noise.
6. [Other sources in the window](crowding.md): light from the other field of view, window conflicts and gates.
7. [Attitude and micro-clanks](attitude.md): the attitude residual each centroid inherits.
8. [Image parameter determination](ipd.md): the window fit and its biases for close pairs.
9. [Epoch astrometry and AGIS](astrometry.md): transit centroids and the source update.
10. [Photometry and RVS spectra](spectra.md): epoch spectra, radial velocities and epoch photometry.

The figures use the image-level configuration that the simulated test sets use:

```julia
rung2_wfe(ccd_coma = 0.6, row_coma = 0.4, n_rows = 3, time_defocus = 15.0,
          template = DPACTemplate(lag = 0.1),
          effects = CCDEffects(bf_al = 3e-7, bf_ac = 1e-7, cti_traps = 30.0, gvpu_sigma = 0.05, gvpu_sigma_sat = 0.3))
```

The scanning, crowding, attitude and astrometry pages use the transits of one real star, Gaia DR3
2926033267402660224 (G = 14.8, an M dwarf at Galactic latitude −11°), from the commanded scanning law of the DR3 period
(2014-07-25 to 2017-05-28), and the real Gaia DR3 sources in the other field of view of each of its transits.
