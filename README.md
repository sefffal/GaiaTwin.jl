# GaiaTwin.jl

GaiaTwin is a reference forward model ("digital twin") of Gaia. It simulates, transit by transit, how Gaia saw a source and how DPAC reduced it: universe → scene → attitude → optics → detector → on-board → IPD/AGIS → release, including RVS spectra and epoch photometry. It is the reference simulation against which the GaiaTempest Gaia DR4 orbit-fitting pipeline is validated.

**Documentation:** https://sefffal.github.io/GaiaTwin.jl/dev/ walks through every stage of the chain with figures.

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/sefffal/GaiaTwin.jl")
```

The image-level model and the attitude layer read external data (PHOENIX-ACES spectra, the Gaia passbands, the commanded scanning law), located by the environment variables `GAIATWIN_SPECLIB`, `GAIATWIN_PASSBANDS` and `GAIATWIN_SCANLAW`; see [Getting started](https://sefffal.github.io/GaiaTwin.jl/dev/getting-started). `GAIATWIN_PROJECT` may instead name one directory that holds all of them in the layout of `src/core/util.jl` (`data_path`). Scripts under `scripts/` that read further inputs say so in their headers.

## Layers and rungs

There is one abstract type per layer, and each fidelity rung is a concrete subtype. A `TwinModel{...}` composes them, so its type names the rung of every layer.

| layer | abstract type | rung 0 | rung 1 (`gaiawin.py` port) |
|---|---|---|---|
| optics | `AbstractOptics` | `PointSourceOptics` | `SeparablePSF` |
| detector | `AbstractDetector` | `GateCapDetector` (unused) | `GateCapDetector` |
| windows | `AbstractWindows` | — | `AFWindows` |
| on-board | `AbstractOnboard` | `IdealOnboard` | `SMResolution` |
| IPD | `AbstractIPD` | `Photocentre` | `SinglePSFBlend` |
| multi-peak | `AbstractMultipeak` | `NoMultipeak` | `ProminenceMultipeak` |
| AGIS | `AbstractAGIS` | `PlainWLS` | `PlainWLS` (`MinRatioDownweight` variant) |

Rung 1 is frozen as a parity fixture. Fixes to it arrive as new rung-1.5 types, not as edits to rung 1.

## Usage

```julia
using GaiaTwin
m   = rung1_v1()                                   # DR3-calibrated v1 parameters
tr  = Transits(jd, psi, plx_factor)                 # scan law of one source
dE, dN = relative_position(t_yr(tr), P, a_mas, e, i, Ω, ω, T)
sim = simulate(m, tr, PairScene(G, ΔG, dE, dN); seed = source_id)
agg = aggregate(m, tr, sim; N = n_good_obs_al, NF = matched_transits)
y   = observe(sim, σ_ueva)                          # noisy epoch AL abscissae
```

Use `with(m; agis = MinRatioDownweight())` to swap one layer.

## Tests

- `test/unit`: analytic limits and conventions.
- `test/parity`: exact rung-1 parity with GaiaTempest `fwdmodel/gaiawin.py`. The comparison is driven by explicit sampling phases; the fixture comes from `test/parity/make_fixture.py`.
- `test/regression`: the DR3 calibration targets (`ipd_frac_multi_peak`, UEVA vs ρ, Paper II contrast curves), checked at the agreed tolerances. It needs `GAIATWIN_DATA`; see `test/regression/README.md`.
