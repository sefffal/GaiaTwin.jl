# Attitude layer: data and validation

`src/attitude/scanlaw.jl` places transits on the spacecraft attitude, maps the other field of view onto the
focal plane, and gives per-CCD times.

**Data.** The archive's `commanded_scan_law` (10-s samples of the FoV-1 and FoV-2 pointings), converted by
`convert_scanlaw.py` to `$GAIATWIN_PROJECT/dr4/scanlaw/commanded_scan_law_dr3.npy` (DR3 table,
8 967 691 rows, scan-law time 1666.44–2704.37 = 2014-07-25 .. 2017-05-28; source
`~/scanninglaw/cog/CommandedScanLaw_001.csv`). The DR4 table (66 months) comes with DR4; convert it the same
way and point `GAIATWIN_SCANLAW` at it. The table has no gaps; the commanded attitude differs from the real one
by up to ~30″ (DR4 data model).

**Focal-plane constants, measured from 591 435 GOST transits** (`gaia/rc-ar-nearby/assembly/nearby_gost_results.csv`,
row × ζ × FoV): one focal-plane point has ζ₂ − ζ₁ = 0.12278° (all seven rows agree to 10⁻⁵°); row centres in
FoV-1 field angles 0.23574, 0.13671, 0.03768, −0.06136, −0.1604, −0.25944, −0.35849° (pitch 0.09904°); each CCD
spans ±0.04827°. This matches the data model's statement that the FoV-1 origin is in row 3 and the FoV-2 origin
in row 5 (both in AF7). Mapping the other field of view at "the same ζ" would misplace every source by 442″.

**Validation against GOST** (`validate_gost.jl`, 14 339 transits in the DR3 span; with stellar aberration from a
low-precision Earth velocity; without it ζ is off by up to ±20″):

| quantity | 1 / 16 / 50 / 84 / 99 % |
|---|---|
| t(AF7 crossing) − t(GOST) | 31.12 / 31.13 / 31.13 / 31.13 / 31.14 s (GOST's time is the AF1 reference: `REF_DT_AF7`) |
| ζ − ζ_GOST at that time | −0.14 / −0.07 / 0.05 / 0.18 / 0.27″ |
| ψ − ψ_GOST | −0.66 / −0.13 / 0.00 / 0.15 / 0.68″ |
| AL parallax factor − GOST | −0.01 / 0.00 / 0.00 / 0.00 / 0.01 |
| CCD row | 99.99 % agree |

Full transit lists (`scan_transits`) reproduce two complete GOST lists: 46 of 47 and 54 of 55 transits (the
missing ones sit on a row edge).

**Across-scan drift between the fields of view** (commanded law, 2014-08 .. 2017-05): each field of view moves
across scan at up to 0.18″/s; the difference between the two is 0.20 / 0.27 / 0.29″/s (50 / 90 / 99 %), i.e.
~1″ (5–8 AC pixels) per AF CCD and 8–11″ from AF1 to AF9.

**The test set's scan law (v1/v2, Epochalypse null set) is not consistent with the attitude**
(`check_testset_scanlaw.jl`): epochs are barycentric and file `fov` 0/1 = FoV 1/2, but 26 % of the transits put
the host at |ζ| > 0.40° (off the focal plane) and scan angles differ by up to 1.2°; per host the transit counts
match the commanded law (e.g. 37 vs 38) but only ~60 % of the transits coincide with on-plane crossings. It is a
statistically similar but different realisation, so a regenerated test set takes each host's transits from the
attitude (`scan_transits` + the release's gap list) or from the host's real DR4 epoch astrometry.
