# 1. Sources and the sky

## A system

A simulated system is a set of luminous components with positions over time. The simplest scene is a pair,
[`PairScene`](@ref): the primary's G, the contrast ΔG = G₂ − G₁, and the secondary's offset from the primary at each
transit (east and north, mas), with an effective temperature and surface gravity for each component. Offsets come
from an orbit, [`relative_position`](@ref) (Campbell elements in the visual-binary convention), or from any external
orbit code. Further stars, bound or not, are added to the same simulation as `others` (each with its own contrast,
offsets and spectrum).

When only a magnitude and a parallax are known, [`pair_photometry`](@ref) places both components on the solar-metallicity
MIST main sequence (Choi et al. 2016; Dotter 2016) at their absolute G and returns their G, BP, RP, T_eff, log g and
mass. Spectra are PHOENIX-ACES models (Husser et al. 2013) at the components' T_eff and log g, with optional
extinction (Cardelli et al. 1989, R_V = 3.1).

![A pair on the MIST main sequence, its PHOENIX spectra, and the paths of the primary and the photocentre about the barycentre](../assets/figures/sources_system.png)

The photocentre moves on a smaller ellipse than the primary when the secondary is luminous: its offset from the
barycentre is (β − B) times the relative orbit, with β = f/(1+f) the flux fraction and B the mass fraction of the
secondary. Gaia measures neither the primary nor the photocentre exactly, but the result of fitting a template to a
window containing both (see [IPD](ipd.md)).

!!! note "Simplification"
    In `PairScene` the mass fraction defaults to a rough main-sequence relation, q = 10^(−0.11 ΔG); pass `beta_m`
    explicitly for a given mass ratio. The test-set generator computes the position of every body from a full orbit
    model and passes the offsets in directly.

## The source universe

Everything else on the sky matters too: other stars put light in the target's windows, take its windows away, or gate
its CCD (see [other sources in the window](crowding.md)). GaiaTwin keeps these in a [`SkyUniverse`](@ref): a list of
luminous sources (position, proper motion, G, G_RVS, BP, RP, T_eff, log g) with a cell index for cone queries.

- [`gaia_universe`](@ref) seeds it with real Gaia sources from any table with the archive's column names. The
  temperature is the single-star T_eff with the source's ν_eff, from DPAC's relation between ν_eff and BP − RP
  (Lindegren et al. 2021, Eq. 3); red sources that are luminous by their parallax get log g = 2.5; G_RVS comes from
  G and G_RP (Sartoretti et al. 2023).
- [`synthetic_universe`](@ref) draws a Poisson field in a cone with a given density and luminosity function, and
  [`synthetic_sky`](@ref) covers any set of sky positions with sources drawn cell by cell (30″ cells, each from its own
  keyed random stream) from Gaia DR3's source counts per HEALPix level-6 pixel and 0.5-mag G bin ([`GaiaCounts`](@ref)).
- Universes merge with `vcat`, and `real_cover` removes synthetic sources wherever real ones were fetched, so a
  universe can be real where the data are at hand and statistically faithful elsewhere.

![The full-sky DR3 G < 13 universe; one patch in the other field of view of a transit with real sources where they were fetched and synthetic ones elsewhere; their magnitude distributions](../assets/figures/sources_universe.png)

Panel b is built as the test sets build it: real DR3 sources within 20″ of the mapped direction at all magnitudes and
within 80″ at G < 18, synthetic sources outside. In the figure the synthetic sources follow a single power law
N(<G) ∝ 10^(0.35 G) at the patch's real density; `synthetic_sky` uses the DR3 counts of the pixel instead.

Parallax displacements of universe sources are left out: they are at most a few mas, against windows of 0.7″ and an
other-field-of-view drift of about 1″ per CCD.
