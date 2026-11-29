```@raw html
---
layout: home

hero:
  name: GaiaTwin.jl
  text: A transit-level forward model of Gaia
  tagline: From stars with spectra, through the scanning law, telescopes, detector, on-board software and data processing, to epoch astrometry, photometry and spectra in the form Gaia releases them.
  actions:
    - theme: brand
      text: Get started
      link: /getting-started
    - theme: alt
      text: Walk through the chain
      link: /chain/overview
    - theme: alt
      text: View on GitHub
      link: https://github.com/sefffal/GaiaTwin.jl

features:
  - title: Transit by transit
    details: Every field-of-view transit of a source is simulated on its own, CCD by CCD, with the scan angle, field of view, CCD row and time the scanning law gives it.
  - title: Images, not photocentres
    details: Each component is imaged with its own spectrum through the telescope it was seen by, sampled in the window class the on-board software assigns, and fitted with a template that is not the truth.
  - title: Everything else on the CCD
    details: Sources from the other field of view, window conflicts, gates set by bright stars, and micro-clanks in the attitude enter the centroids the way they enter Gaia's.
  - title: A ladder of fidelity
    details: Each layer has rungs, from photocentre-plus-noise up to pixel-level emulation, nested so that any simulation can be quoted against a stated configuration.
---
```

## What GaiaTwin is

GaiaTwin is a reference simulator of the Gaia mission: given a set of sources (stars with spectra, their companions
and orbits, and the field around them) it produces what Gaia would record and release for them. The output is at the
level of individual transits and CCDs: along-scan centroids with their errors and flags, epoch photometry, and RVS
epoch spectra and radial velocities, together with the latent truth of every transit (which component was where,
which window was lost, which neighbour contaminated it).

The intended use is validation. A pipeline that fits Gaia data with a simplified model (a photocentre with Gaussian
noise, say) can be run on GaiaTwin's output, and the difference between what it recovers and the truth GaiaTwin used
measures the cost of its simplifications. For that the simulator has to contain the effects the pipeline leaves out,
so GaiaTwin favours fidelity over speed.

## Scope

GaiaTwin emulates the published behaviour of the Gaia instruments and of DPAC's processing. It does not reproduce DPAC
bit for bit: the calibrated PSF libraries, the flight on-board parameters and the primary attitude solution are not
public, so the corresponding layers are statistical emulators whose free parameters are fitted to public Gaia DR3
diagnostics. Where a choice is a simplification it is said so on the page that describes it.

The pages under **The chain** follow one source from its spectrum to its released data products. Every figure on them
was made by calling GaiaTwin; the scripts are in `docs/figures/`.
