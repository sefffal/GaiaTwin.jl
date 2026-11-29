# 3. Scanning law and transits

## Attitude

Gaia spins once every six hours about an axis that precesses around the Sun at 45°, and two telescopes 106.5° apart
(the basic angle) image the sky onto one focal plane. GaiaTwin takes the attitude from the archive's
`commanded_scan_law` table (both pointings every 10 s), interpolated ([`CommandedScanLaw`](@ref),
[`attitude`](@ref)), and works in the scanning reference system of Lindegren et al. (2012): z along the spin axis,
the preceding field of view (FoV 1) at φ = +Γ/2 and the following one (FoV 2) at −Γ/2. A direction's field angles in
either field of view are η = φ − φ_f along scan and ζ = asin(u·z) across scan ([`field_angles`](@ref)). Stellar
aberration is applied; without it ζ would be off by up to 20″.

The commanded attitude differs from the real one by up to about 30″, which is irrelevant for which transits a source
gets and where it lands on the focal plane; for the simulator the commanded attitude is the attitude.

## The focal plane

![The focal plane in field angles with the origins of both fields of view; one star's transits over the DR3 period; the number of transits over the sky](../assets/figures/scanning_law.png)

The two fields of view share the along-scan origin (AF7) but not the across-scan one: the origin of FoV 1 lies in CCD
row 3 and that of FoV 2 in row 5. Measured from the times, rows and field angles of 591 435 transits forecast by the
Gaia Observation Schedule Tool (GOST), one focal-plane point has ζ₂ − ζ₁ = 0.12278°, the CCD rows are 0.09904° apart
and each spans ±0.04827°. A star crosses SM1 or SM2 (each sky-mapper strip sees one field of view), AF1–AF9, BP, RP and,
in rows 4–7, RVS1–RVS3, at 4.86 s per CCD column.

The basic angle varies by about ±1 mas (FoV 1) and ±0.2 mas (FoV 2) periodically, with jumps of tens of µas. This is
irrelevant to which sources land in a window. After DPAC's calibration it leaves a µas-level residual whose
Sun-synchronous part is degenerate with a global parallax offset (Butkevich et al. 2017): a release-level effect that
GaiaTwin does not model.

## Transits

[`scan_transits`](@ref) finds every crossing of a direction through either field of view in a time range and keeps
those that land on a CCD row. It returns a [`Transits`](@ref) (barycentric time of the AF7 crossing, the scan angle ψ
with the along-scan direction (sin ψ, cos ψ) in (α\*, δ), and the along-scan parallax factor), plus each transit's
geometry ([`TransitGeometry`](@ref): time at Gaia, field of view, scan angle, ζ, CCD row, and the direction in the
other field of view that lands on the same spot). Against GOST it reproduces ζ to 0.3″, ψ to 0.7″, the parallax factor
to 0.01 and the CCD row in 99.99 % of transits.

The commanded scanning law has no interruptions: a release's data gaps have to be removed from the transit list.
Panel c counts transits over the DR3 period without gaps; the bright bands at ecliptic latitudes near ±45° are the
regions the precession revisits most.

Transits from another source, such as a published scan-law table or a release's own epoch astrometry, can be used
directly: `Transits(jd, psi, plx_factor)` is all most of the chain needs, and [`transit_geometry`](@ref) places a
catalogued transit on the attitude when the other-field-of-view geometry is wanted.
