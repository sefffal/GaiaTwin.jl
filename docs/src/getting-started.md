# Getting started

## Installation

GaiaTwin is a Julia package (Julia ≥ 1.10).

```julia
using Pkg
Pkg.add(url = "https://github.com/sefffal/GaiaTwin.jl")
```

## Data

The lowest rungs need nothing beyond the package. The image-level model and the attitude layer read four external
data sets, located by environment variables:

| variable | content | how to obtain it |
|---|---|---|
| `GAIATWIN_SPECLIB` | PHOENIX-ACES spectra (Husser et al. 2013): 5-nm SEDs over 300–1100 nm (`phoenix_sed_5nm.tsv`) and high-resolution spectra cut to 840–880 nm for RVS | `scripts/spectral/fetch_phoenix_sed.py`, `scripts/spectral/fetch_phoenix.py` |
| `GAIATWIN_PASSBANDS` | Gaia EDR3 G, BP and RP passbands (`GAIA3.G.dat`, `GAIA3.Gbp.dat`, `GAIA3.Grp.dat`) | the SVO filter profile service |
| `GAIATWIN_SCANLAW` | the archive's `commanded_scan_law` table as a `.npy` array | `scripts/attitude/convert_scanlaw.py` |
| `GAIATWIN_REQUIRE_SED` | set to `1` to stop, rather than fall back to blackbody spectra, when the PHOENIX table is missing | — |

`GAIATWIN_PROJECT` can replace the first three: one directory holding them at the relative paths given in
`data_path` (`src/core/util.jl`).

Without the PHOENIX table the optics layer falls back to blackbody spectra and warns once; image widths and
chromatic shifts then differ from the calibrated model.

## A first simulation

A binary seen on a set of transits: the scan law gives the times, scan angles and parallax factors; the orbit gives the
secondary's offset from the primary at each transit; `simulate` returns the per-transit centroids.

```julia
using GaiaTwin

sl = CommandedScanLaw()                                   # reads GAIATWIN_SCANLAW
tr, geom = scan_transits(sl, deg2rad(101.67), deg2rad(-21.84), sl.t[1], sl.t[end])
fov = [g.fov for g in geom]

# secondary − primary offset (mas) at each transit: P = 1.3 yr, a = 14 mas, e = 0.25, i, Ω, ω, T₀
dE, dN = relative_position(t_yr(tr), 1.3, 14.0, 0.25, 50.0, 70.0, 40.0, 2016.1)
scene = PairScene(13.5, 3.0, dE, dN; teff = (5600.0, 3900.0), logg = (4.5, 4.7))

m = rung2_wfe()                                           # the image-level model
sim = simulate(m, tr, scene; seed = 1, fov)

sim.centroid        # per-transit AL centroid (mas, barycentre frame, before the 5-parameter motion)
sim.ccd_centroid    # per-CCD centroids, 9 × T
sim.photocentre     # the true photocentre, for comparison
sim.p_mp            # fraction of each transit's windows flagged multi-peak
```

`seed` keys every random stream (sampling phases, noise, on-board draws) by source, transit and CCD, so changing one
layer leaves the random draws of the others unchanged.

Swap one layer with `with`:

```julia
m2 = with(m; agis = AGISRobust(binary = true))
```

and summarise a source as a release would with `aggregate`, which runs the AGIS source update and returns the
excess noise, the number of good and bad observations and the per-transit exclusion probabilities.

The [chain](chain/overview.md) pages show each stage in turn, and the [fidelity ladder](ladder.md) lists the
preset configurations.
