# Attitude layer: the spacecraft attitude from the commanded scanning law, field angles of a
# source in either field of view, the focal-plane map between the two fields of view, and per-CCD times.
#
# Scanning reference system (Lindegren et al. 2012, §3.3 and Fig. 2): z is the spin axis, x bisects the two
# viewing directions, the preceding field of view (FoV 1) looks along φ = +Γ/2 and the following one (FoV 2)
# along φ = −Γ/2, Γ = 106.5°. The spacecraft spins positively about z, so the fields of view move towards +φ
# on the sky and a star crosses FoV 1 first, then FoV 2 Γ/ω ≈ 1.775 h later.
#
# Field angles of a direction u in field of view f: η = φ(u) − φ_f (along scan), ζ = asin(u·z) (across scan).
# The two fields of view do not share their ζ origin: the origin of FoV 1 lies in CCD row 3 and that of FoV 2
# in row 5, both in AF7 (DR4 data model, commanded_scan_law). Measured from 591 435 GOST transits (row, ζ, FoV),
# one focal-plane point has ζ₂ − ζ₁ = 0.12278°, the AF rows are 0.09904° apart and each CCD spans ±0.04827°
# (`scripts/attitude/README.md`). The along-scan origin (AF7) is common to both.
#
# GaiaTwin's offsets: r_al along the scan direction (sin ψ, cos ψ) in (α*, δ) and r_ac along (cos ψ, −sin ψ)
# (`project_al`). The scan direction is z × u, so r_al = +Δη and r_ac = −Δζ.

const BASIC_ANGLE = deg2rad(106.5)
const SPIN_RATE = deg2rad(59.9641857803 / 3600)        # rad s⁻¹ (DR4 data model, commanded_scan_law)
const ZETA_FOV_OFFSET = deg2rad(0.12278)               # ζ₂ − ζ₁ of one focal-plane point
const ROW_PITCH = deg2rad(0.09904)                     # AC distance between CCD rows
const ROW_HALF = deg2rad(0.04827)                      # AC half-width of one CCD
const ROW4_ZETA_FOV1 = deg2rad(-0.06136)               # ζ₁ of the centre of row 4
const CCD_DT = 4.86                                    # s, time between successive CCD columns (Lindegren+2018 §3.2)
const ORIGIN_COLUMN = 9                                # AF7 in the column numbering below
const REF_DT_AF7 = -31.13                              # s: GOST's transit time (the AF1 reference) relative to the AF7 crossing,
                                                       # measured against 14 339 GOST transits (scripts/attitude/validate_gost.jl)

"""Focal-plane columns in crossing order: SM1, SM2, AF1–AF9, BP, RP, RVS1–RVS3 (RVS only in rows 4–7)."""
const FP_COLUMNS = (:SM1, :SM2, :AF1, :AF2, :AF3, :AF4, :AF5, :AF6, :AF7, :AF8, :AF9, :BP, :RP, :RVS1, :RVS2, :RVS3)
const AF_COLUMNS = 3:11
const RVS_COLUMNS = 14:16

"""Time (s) at which a source that crosses the along-scan origin (AF7) at 0 crosses focal-plane column `c`."""
column_dt(c::Integer) = (c - ORIGIN_COLUMN) * CCD_DT

fov_phi(fov::Integer) = fov == 1 ? BASIC_ANGLE / 2 : -BASIC_ANGLE / 2

"""ζ offset of the other field of view at the same focal-plane point: ζ_other = ζ_fov + `zeta_shift(fov)`."""
zeta_shift(fov::Integer) = fov == 1 ? ZETA_FOV_OFFSET : -ZETA_FOV_OFFSET

"""CCD row (1–7) at across-scan field angle ζ (rad) in field of view `fov`, or 0 in a gap or off the focal plane."""
function ccd_row(zeta::Real, fov::Integer)
    z1 = fov == 1 ? zeta : zeta - ZETA_FOV_OFFSET          # in FoV-1 field angles
    x = (ROW4_ZETA_FOV1 - z1) / ROW_PITCH + 4              # rows count towards −ζ
    r = round(Int, x)
    (1 <= r <= 7 && abs(x - r) * ROW_PITCH <= ROW_HALF) || return 0
    return r
end

const V3 = NTuple{3,Float64}
@inline _dot(a::V3, b::V3) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
@inline _cross(a::V3, b::V3) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
@inline _scale(a::V3, s) = (a[1] * s, a[2] * s, a[3] * s)
@inline _add(a::V3, b::V3) = (a[1] + b[1], a[2] + b[2], a[3] + b[3])
@inline _sub(a::V3, b::V3) = (a[1] - b[1], a[2] - b[2], a[3] - b[3])
@inline _unit(a::V3) = _scale(a, 1 / sqrt(_dot(a, a)))

"""Unit vector of (α, δ) in radians."""
@inline radec_vec(ra, dec) = (s = sincos(dec); a = sincos(ra); (s[2] * a[2], s[2] * a[1], s[1]))
"""(α, δ) in radians of a unit vector, α in [0, 2π)."""
@inline vec_radec(u::V3) = (mod(atan(u[2], u[1]), 2π), asin(clamp(u[3], -1.0, 1.0)))

"""East and north unit vectors of the tangent plane at u."""
@inline function _en(u::V3)
    ra, dec = vec_radec(u)
    sa, ca = sincos(ra); sd, cd = sincos(dec)
    return (-sa, ca, 0.0), (-sd * ca, -sd * sa, cd)
end

"""Attitude at one time: the scanning reference system axes in ICRS."""
struct Attitude
    x::V3
    y::V3
    z::V3
end

"""
    CommandedScanLaw(t, ra1, dec1, ra2, dec2)
    CommandedScanLaw(path)

The commanded scanning law sampled in time (`t`: TCB at Gaia, days since JD 2455197.5; the pointings of
FoV 1 and FoV 2 in degrees), as in the archive's `commanded_scan_law` table. `path` is the `.npy` written by
`scripts/attitude/convert_scanlaw.py` (default `GAIATWIN_SCANLAW`). The actual attitude deviates from the
commanded one by up to about 30″ (DR4 data model); for the twin the commanded law *is* the attitude.
"""
struct CommandedScanLaw
    t::Vector{Float64}
    x::Vector{V3}
    z::Vector{V3}
end

function CommandedScanLaw(t::AbstractVector, ra1, dec1, ra2, dec2)
    n = length(t)
    issorted(t) || throw(ArgumentError("scan-law times must be sorted"))
    x = Vector{V3}(undef, n); z = Vector{V3}(undef, n)
    for i in 1:n
        f1 = radec_vec(deg2rad(ra1[i]), deg2rad(dec1[i]))
        f2 = radec_vec(deg2rad(ra2[i]), deg2rad(dec2[i]))
        z[i] = _unit(_cross(f2, f1))         # f1 at φ = +Γ/2, f2 at −Γ/2
        x[i] = _unit(_add(f1, f2))
    end
    return CommandedScanLaw(collect(Float64, t), x, z)
end

function CommandedScanLaw(path::AbstractString = scanlaw_path())
    isempty(path) && error("no commanded scanning law: set GAIATWIN_SCANLAW (see scripts/attitude/convert_scanlaw.py)")
    a = read_npy2(path)
    return CommandedScanLaw(view(a, :, 1), view(a, :, 2), view(a, :, 3), view(a, :, 4), view(a, :, 5))
end

"""Read a little-endian float64 2-D C-order .npy array as an (n, m) matrix."""
function read_npy2(path)
    open(path) do io
        read(io, 6) == UInt8[0x93, 'N', 'U', 'M', 'P', 'Y'] || error("not an .npy file: $path")
        major = read(io, UInt8); read(io, UInt8)
        hlen = major == 1 ? Int(read(io, UInt16)) : Int(read(io, UInt32))
        header = String(read(io, hlen))
        occursin("'<f8'", header) || error("expected float64 in $header")
        occursin("'fortran_order': False", header) || error("expected C order in $header")
        n, m = parse.(Int, match(r"'shape': \((\d+), (\d+)\)", header).captures)
        raw = Vector{Float64}(reinterpret(Float64, read(io, n * m * 8)))
        return permutedims(reshape(raw, m, n))
    end
end

covers(sl::CommandedScanLaw, t::Real) = sl.t[1] <= t <= sl.t[end]

"""Attitude at time `t` (TCB at Gaia, days since JD 2455197.5), interpolated between the 10-s samples."""
function attitude(sl::CommandedScanLaw, t::Real)
    covers(sl, t) || throw(DomainError(t, "outside the scanning law ($(sl.t[1]) – $(sl.t[end]))"))
    i = clamp(searchsortedlast(sl.t, t), 1, length(sl.t) - 1)
    dt = sl.t[i+1] - sl.t[i]
    dt * 86400 > 30 && throw(DomainError(t, "gap of $(dt * 86400) s in the scanning law"))
    w = (t - sl.t[i]) / dt
    z = _unit(_add(_scale(sl.z[i], 1 - w), _scale(sl.z[i+1], w)))
    x = _add(_scale(sl.x[i], 1 - w), _scale(sl.x[i+1], w))
    x = _unit(_sub(x, _scale(z, _dot(x, z))))
    return Attitude(x, _cross(z, x), z)
end

"""SRS longitude φ and latitude ζ of a direction."""
@inline srs_angles(A::Attitude, u::V3) = (atan(_dot(u, A.y), _dot(u, A.x)), asin(clamp(_dot(u, A.z), -1.0, 1.0)))

"""Field angles (η, ζ) in radians of direction u in field of view `fov`."""
@inline function field_angles(A::Attitude, u::V3, fov::Integer)
    φ, ζ = srs_angles(A, u)
    return rem2pi(φ - fov_phi(fov), RoundNearest), ζ
end

"""Scan position angle ψ (rad) at u: the direction in which the field of view moves, from north through east."""
function scan_angle(A::Attitude, u::V3)
    e_al = _cross(A.z, u)
    e, n = _en(u)
    return atan(_dot(e_al, e), _dot(e_al, n))
end

"""
    transit_time(sl, u, fov, t_guess; window = 0.02) -> t

Time (TCB at Gaia, days since JD 2455197.5) at which direction u crosses the along-scan origin (AF7) of field of
view `fov`, nearest to `t_guess` (any time scale within `window` days: barycentric epochs differ by ≤ 8.3 min).
Throws if no crossing lies within the window.
"""
function transit_time(sl::CommandedScanLaw, u::V3, fov::Integer, t_guess::Real; window::Real = 0.02)
    t = Float64(t_guess)
    for _ in 1:6
        η, _ = field_angles(attitude(sl, t), aberrate(u, t), fov)
        dt = η / SPIN_RATE / 86400                     # η decreases at the spin rate
        t += dt
        abs(dt) < 1e-9 && break
    end
    abs(t - t_guess) <= window || throw(DomainError(t_guess, "no FoV-$fov crossing within $window d (nearest at $(t - t_guess) d)"))
    return t
end

mjd_to_scanlaw(mjd) = mjd - 55197.0                    # JD − 2455197.5 = MJD − 55197

const C_KM_S = 299792.458
const OBLIQUITY = deg2rad(23.4393)

"""
Barycentric velocity of Gaia (km/s, ICRS) at scan-law time `t`: the Earth's orbital velocity from the
low-precision solar longitude (Astronomical Almanac), first order in the eccentricity. Gaia's motion about L2
(≲ 0.5 km/s) and the Earth–Moon wobble are left out; the error is ≲ 0.5 km/s, i.e. ≲ 0.3″ of aberration.
"""
function gaia_velocity(t::Real)
    n = t + 2455197.5 - 2451545.0
    g = deg2rad(357.528 + 0.9856003n)
    λ = deg2rad(280.460 + 0.9856474n) + deg2rad(1.915) * sin(g) + deg2rad(0.020) * sin(2g)
    e = 0.0167; v0 = 29.785
    sλ, cλ = sincos(λ)
    vx = v0 * ((1 + e * cos(g)) * sλ - e * sin(g) * cλ)
    vy = v0 * (-(1 + e * cos(g)) * cλ - e * sin(g) * sλ)
    sε, cε = sincos(OBLIQUITY)
    return (vx, vy * cε, vy * sε)
end

"""Apparent direction of u seen from Gaia at time `t` (first-order stellar aberration)."""
aberrate(u::V3, t::Real) = _unit(_add(u, _scale(gaia_velocity(t), 1 / C_KM_S)))
"""Inverse of [`aberrate`](@ref) to first order."""
unaberrate(u::V3, t::Real) = _unit(_sub(u, _scale(gaia_velocity(t), 1 / C_KM_S)))

"""
    focal_offset(A, u, fov_u, s, fov_s) -> (r_al, r_ac)

Focal-plane position (mas) of direction s seen through field of view `fov_s`, relative to direction u seen
through `fov_u`, at attitude A, in the GaiaTwin convention of u's window (`project_al`). For `fov_s ≠ fov_u`
the source is in the other telescope and lands on the same focal plane.
"""
function focal_offset(A::Attitude, u::V3, fov_u::Integer, s::V3, fov_s::Integer)
    ηu, ζu = field_angles(A, u, fov_u)
    ηs, ζs = field_angles(A, s, fov_s)
    fov_s == fov_u || (ζs -= zeta_shift(fov_u))         # into fov_u's ζ
    return (ηs - ηu) * MAS_PER_RAD, -(ζs - ζu) * MAS_PER_RAD
end

"""
    other_fov_direction(A, u, fov) -> v

The direction whose image in the other field of view falls on the focal-plane point where u is imaged in `fov`.
"""
function other_fov_direction(A::Attitude, u::V3, fov::Integer)
    η, ζ = field_angles(A, u, fov)
    fo = 3 - fov
    φ = fov_phi(fo) + η
    ζo = ζ + zeta_shift(fov)
    sφ, cφ = sincos(φ); sζ, cζ = sincos(ζo)
    return _add(_add(_scale(A.x, cζ * cφ), _scale(A.y, cζ * sφ)), _scale(A.z, sζ))
end

"""
    TransitGeometry

One field-of-view transit of a target placed on the attitude: the time at which it crosses the along-scan origin
(`t0`, TCB at Gaia, days since JD 2455197.5), the field of view, the scan angle and the across-scan field angle
from the attitude, the CCD row, and the (catalogue, i.e. unaberrated) direction in the other field of view that
lands on the target (`v`). Directions passed in are catalogue (BCRS) directions; aberration is applied inside.
"""
struct TransitGeometry
    t0::Float64
    fov::Int
    psi::Float64
    zeta::Float64
    row::Int
    v::V3
end

"""
    transit_geometry(sl, u, fov, t_guess; window) -> TransitGeometry

Place one catalogued transit of direction u (its time `t_guess` on the scan-law time axis, e.g.
`mjd_to_scanlaw(mjd)`, and its field of view) on the attitude.
"""
function transit_geometry(sl::CommandedScanLaw, u::V3, fov::Integer, t_guess::Real; window::Real = 0.02)
    t0 = transit_time(sl, u, fov, t_guess; window)
    A = attitude(sl, t0)
    ua = aberrate(u, t0)
    _, ζ = field_angles(A, ua, fov)
    return TransitGeometry(t0, fov, scan_angle(A, ua), ζ, ccd_row(ζ, fov), unaberrate(other_fov_direction(A, ua, fov), t0))
end

"""
    column_offsets(sl, g, u, s, fov_s; columns = AF_COLUMNS) -> (r_al, r_ac)

Focal-plane offsets (mas) of direction s, seen through `fov_s`, from the target u of transit g, at the time the
target crosses each focal-plane column (`FP_COLUMNS`). Across the field the two fields of view drift across scan
at different rates (up to ±0.18″/s each, 0.20″/s apart at the median), so an other-FoV source moves by about 1″
across scan per CCD relative to the target's window, which follows the target.
"""
function column_offsets(sl::CommandedScanLaw, g::TransitGeometry, u::V3, s::V3, fov_s::Integer; columns = AF_COLUMNS)
    ral = zeros(length(columns)); rac = zeros(length(columns))
    for (k, c) in enumerate(columns)
        t = g.t0 + column_dt(c) / 86400
        ral[k], rac[k] = focal_offset(attitude(sl, t), aberrate(u, t), g.fov, aberrate(s, t), fov_s)
    end
    return ral, rac
end

const AU_LIGHT_S = 499.004784

"""
Barycentric position of Gaia (AU, ICRS) at scan-law time `t`: the Earth's from the low-precision solar
coordinates (Astronomical Almanac), scaled by 1.01 for L2. Good to ~10⁻³ AU (0.5 s of light time, ~10⁻³ in a
parallax factor).
"""
function gaia_position(t::Real)
    n = t + 2455197.5 - 2451545.0
    g = deg2rad(357.528 + 0.9856003n)
    λ = deg2rad(280.460 + 0.9856474n) + deg2rad(1.915) * sin(g) + deg2rad(0.020) * sin(2g)
    R = (1.00014 - 0.01671 * cos(g) - 0.00014 * cos(2g)) * 1.01
    sλ, cλ = sincos(λ); sε, cε = sincos(OBLIQUITY)
    return (-R * cλ, -R * sλ * cε, -R * sλ * sε)     # opposite the Sun
end

"""Along-scan parallax factor at direction u for scan angle ψ at time t (DR4 epoch-astrometry convention)."""
function parallax_factor_al(u::V3, psi::Real, t::Real)
    e, n = _en(u)
    s, c = sincos(psi)
    e_al = _add(_scale(e, s), _scale(n, c))
    return -_dot(gaia_position(t), e_al)
end

"""Barycentric time (days, same origin) of an event at Gaia at time `t` for a source in direction u (Rømer delay)."""
barycentric_time(u::V3, t::Real) = t + _dot(gaia_position(t), u) * AU_LIGHT_S / 86400

const SPIN_PERIOD_D = 2π / SPIN_RATE / 86400

"""
    scan_transits(sl, ra, dec, t1, t2) -> (tr::Transits, geom::Vector{TransitGeometry})

Every field-of-view transit of the direction (`ra`, `dec`, radians) between scan-law times `t1` and `t2` that lands
on an AF row, from the attitude: one crossing per field of view per spin period, kept when the across-scan field
angle falls on a CCD row ([`ccd_row`](@ref)). `tr.jd` is the barycentric Julian date of the AF7 crossing (the
DR4 epoch-astrometry time convention), `tr.psi` and `tr.plx_factor` the scan angle and AL parallax factor.
Interruptions of the mission are not removed here (the commanded law has no gaps): apply the release's gap list.
"""
function scan_transits(sl::CommandedScanLaw, ra::Real, dec::Real, t1::Real, t2::Real)
    u = radec_vec(ra, dec)
    geom = TransitGeometry[]
    tend = min(t2, sl.t[end] - 0.01)
    for fov in 1:2
        t = max(t1, sl.t[1] + 0.01)
        while t <= tend
            # next crossing from the current phase (η decreases by 2π per spin period), refined on the attitude;
            # re-synchronised every period, since near the spin axis precession moves the crossing quickly
            η, _ = field_angles(attitude(sl, t), aberrate(u, t), fov)
            tc = t + mod(η, 2π) / SPIN_RATE / 86400
            tc > tend && break
            g = try transit_geometry(sl, u, fov, tc; window = 0.01) catch; nothing end
            if g !== nothing && g.t0 > t - 1e-6
                g.row > 0 && t1 <= g.t0 <= t2 && push!(geom, g)
                t = g.t0 + 0.1                         # well past this crossing, well before the next
            else
                t = tc + 0.1
            end
        end
    end
    sort!(geom; by = g -> g.t0)
    jd = [barycentric_time(u, g.t0) + 2455197.5 for g in geom]
    plx = [parallax_factor_al(u, g.psi, g.t0) for g in geom]
    return Transits(jd, [g.psi for g in geom], plx), geom
end
