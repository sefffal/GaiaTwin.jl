# 9. Epoch astrometry and AGIS

## Transit centroids

A transit's measurement is the set of its AF CCD centroids, each an along-scan position at the time the source
crossed that CCD. [`simulate`](@ref) returns them relative to the barycentre, before the five-parameter motion, as
`ccd_centroid` (9 × T), together with the per-transit mean `centroid`, the true `photocentre` and the flags. Adding a
position, proper motion and parallax along each transit's scan direction ([`design5`](@ref)) gives abscissae in the
form of DR4's epoch astrometry, where time is the barycentric time of the AF7 crossing and the scan angle is ψ.

![A binary's measured transit centroids against its true photocentre; each transit as a one-dimensional constraint on the sky; the residuals of a single-star solution](../assets/figures/astrometry_epochs.png)

The example is a G = 13.5 star with a ΔG = 3 companion on a 1.3-year orbit (14 mas relative semi-major axis), on the
103 transits of the star from the [scanning page](scanning.md). Each transit constrains only the along-scan coordinate
(panel b): the orbit is recovered from many scan directions. The transit centroids follow the photocentre to a few
hundredths of a mas, and a single-star solution leaves the orbit in its residuals, absorbed into an excess noise of
2.2 mas against a per-CCD scatter of 0.09 mas (panel c).

## The AGIS source update

DPAC's astrometric solution (AGIS; Lindegren et al. 2012) solves the attitude, the calibration and the sources
together. GaiaTwin does not solve a global AGIS: attitude and calibration errors enter as noise processes, and the
source update is emulated, as in DPAC's secondary solutions, by [`AGISRobust`](@ref) inside [`aggregate`](@ref):

- the per-CCD abscissae with their noise, plus per-transit calibration noise;
- a five-parameter (or, for six-parameter sources, five plus pseudocolour) weighted least-squares fit, iterated with
  the robust weights of Lindegren et al. (2012, Eq. 66), [`agis_weight`](@ref), and the source's excess noise ε solved
  self-consistently;
- in DR3 convention, observations with weight below 0.2 are excluded from χ² and the degrees of freedom; in DR4
  convention (`binary = true`) weights are 0 or 1 (`used_by_agis_al`);
- the acceptance rules: a five- or six-parameter solution when σ₅d,max < 1.2 mas γ(G) and there are enough
  visibility periods (Lindegren et al. 2021, §4.4), otherwise a two-parameter solution.

The outputs are the release's summary statistics (excess noise, numbers of good and bad observations, the per-transit
exclusion probability) and, per transit, the fate labels: whether its windows were flagged multi-peak, whether a
companion was detected on board in that transit, whether AGIS excluded it ([`transit_fates`](@ref)).

## DR4 data model

`src/release/dr4.jl` reads Gaia DR4 epoch-astrometry and epoch-image tables into the same structures, decodes
`transit_id` (time, field of view, CCD row, AC pixel) and the CCD- and transit-level flags
([`decode_transit_id`](@ref), [`dr4_epoch_astrometry`](@ref), [`fov_transits`](@ref), [`transit_quality`](@ref)),
so simulated and real data can be compared column by column.

!!! note "Simplification"
    The DR4 interface follows the draft data model and is to be checked against the released documentation.
    Release-level systematics (the parallax zero point, the bright-star reference-frame rotation) are not added.
