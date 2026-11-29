"""
    Release

Release-dependent rules in one place: data span, duplicate radius,
weight function family, and so on. Only the fields the implemented rungs read
are present; more arrive with the rungs that need them.

`astro_start_jd` is where the *astrometric* span begins. For DR3 that is
2014-08-22, after the ecliptic-pole scanning (EPSL) month; rung 1 used the
photometric start 2014-07-25, which is kept as `rung1_start_jd` for parity.
"""
Base.@kwdef struct Release
    name::Symbol
    start_jd::Float64          # first transit of the release (photometry/RVS)
    astro_start_jd::Float64    # first transit used by the astrometry
    end_jd::Float64
    duplicate_radius_mas::Float64
end

const DR3 = Release(
    name = :DR3,
    start_jd = 2456863.9375,        # 2014-07-25
    astro_start_jd = 2456891.5,     # 2014-08-22 (EPSL excluded; Lindegren+2021 §2)
    end_jd = 2457901.86389,         # 2017-05-28
    duplicate_radius_mas = 180.0,
)

"""The DR3 window used by `gaiawin.py` (photometric start). Rung-1 parity only."""
const RUNG1_DR3_JD = (2456863.9375, 2457901.86389)
