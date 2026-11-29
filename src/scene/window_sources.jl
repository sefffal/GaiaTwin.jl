# Sources from the universe in a target's windows, CCD by CCD: the other field of view mapped through
# the attitude (and, optionally, the target's own field of view), each with its offsets at every AF CCD, its own
# across-scan smear, whether it has its own on-board window, and the gates that bright stars anywhere on the same
# CCD impose on the target's window.
#
# Physics, per transit and CCD k:
# - light: a source's image through its own telescope (`fov`), at its focal-plane offset at the time the target
#   crosses CCD k (other-FoV sources drift across scan by ~1″ per CCD relative to the window);
# - window conflict: a brighter source with its own window takes priority; full overlap removes the target's
#   window (DR4 ccd_acq_flags bit 7), partial overlap truncates a 1-D window (bit 4; never AF1 or 2-D windows);
# - gating: a star bright enough to activate a gate gates every window that shares its TDI lines on that CCD,
#   from either field of view: the target's exposure on that CCD drops to the gate's lines.

"""Julian year of a scan-law time (days since JD 2455197.5 = J2010.0 − 0.0007 yr)."""
scanlaw_year(t::Real) = 2000.0 + (t + 2455197.5 - 2451545.0) / 365.25

"""AC rate (mas/s) of the image of direction s seen through `fov` at time t, relative to the CCD (along −ζ)."""
function image_ac_rate(sl::CommandedScanLaw, s::V3, fov::Integer, t::Real; h::Real = 2.0)
    _, z1 = field_angles(attitude(sl, t - h / 86400), aberrate(s, t), fov)
    _, z2 = field_angles(attitude(sl, t + h / 86400), aberrate(s, t), fov)
    return -(z2 - z1) / (2h) * MAS_PER_RAD
end

"""
    WindowScene

What the universe puts into one target's windows over its transits: `sources[t]` is a vector of NamedTuples
(; id, G, teff, logg, fov, r_al, r_ac, smear, window, origin) with per-AF-CCD offsets (mas, the target's window
convention), the source's AC smear over one CCD integration (mas, full width), and whether it has its own
on-board window in this transit; `gate_lines` (9 × T) the exposure lines imposed by another star's gate (NaN for
none) and `gate_ids` the star that sets it (0 for none); `geom` the target's own transit geometry (its own crossing
times: pass `[g.t0 for g in ws.geom]` as `t_gaia` to `simulate`).
"""
struct WindowScene
    geom::Vector{TransitGeometry}
    sources::Vector{Vector{NamedTuple}}
    gate_lines::Matrix{Float64}
    gate_ids::Matrix{Int64}
end

Base.length(w::WindowScene) = length(w.geom)

"""
    window_scene(sl, universe, target, geom; G, rng, bright = universe, onboard = SMResolution(),
                 detector = GateTableDetector(), windows = FlightAFWindows(), other_fov = true, same_fov = false,
                 reach = (2300.0, 5100.0), dG_max = 12.0, exclude = ())

The [`WindowScene`](@ref) of a target with catalogue position `target = (; ra, dec, pmra, pmdec, epoch)` (degrees,
mas/yr, Julian year) and G magnitude `G` over the transits `geom` ([`transit_geometry`](@ref),
[`scan_transits`](@ref); each transit is re-placed for the target, so the transits of a cone's host serve every
source in the cone). Light comes from `universe` sources within `reach` = (AL, AC) mas of the window centre at
some AF CCD and no fainter than G + `dG_max`; from the other field of view when `other_fov`, from the target's own
when `same_fov` (off when its neighbours are simulated separately, e.g. the test set's cones). Gates come from
`bright` stars (any field of view, the target's CCD). `exclude`: source ids to ignore (the target itself, its
companions). Each source's own on-board window is drawn with the detection probability of `onboard` at its G.
"""
function window_scene(sl::CommandedScanLaw, universe::SkyUniverse, target, geom::Vector{TransitGeometry};
                      G::Real, rng::AbstractRNG, bright::Union{Nothing,SkyUniverse} = universe,
                      onboard::AbstractOnboard = SMResolution(), detector::AbstractDetector = GateTableDetector(),
                      windows::AbstractWindows = FlightAFWindows(), other_fov::Bool = true, same_fov::Bool = false,
                      reach = (2300.0, 5100.0), dG_max::Real = 12.0, exclude = ())
    T = length(geom); K = length(AF_COLUMNS)
    srcs = [NamedTuple[] for _ in 1:T]
    own = Vector{TransitGeometry}(undef, T)
    gl = fill(NaN, K, T); gid = zeros(Int64, K, T)
    ex = Set{Int64}(exclude)
    geo_t = af_geometry(windows, G)
    own_lines = _af_lines(detector, G)
    gate_G = _gate_onset(detector)
    for (t, g0) in enumerate(geom)
        ty = scanlaw_year(g0.t0)
        u = _target_dir(target, ty)
        g = _own_geometry(sl, u, g0)
        own[t] = g
        _strip_sources!(srcs[t], sl, universe, g, u, ty, AF_COLUMNS, reach, G + dG_max, ex, other_fov, same_fov) do i
            tint = T_CCD * min(1.0, _af_lines(detector, universe.G[i]) / 4494)
            (; tint, window = rand(rng) < onboard_detect_prob(onboard, universe.G[i]))
        end
        # gates: bright stars on the target's CCD row whose window shares TDI lines with the target's, either FoV
        (bright === nothing || g.row == 0) && continue
        for fs in (g.fov, 3 - g.fov)
            A = attitude(sl, g.t0)
            η, _ = field_angles(A, aberrate(u, g.t0), g.fov)
            ζc = ROW4_ZETA_FOV1 - (g.row - 4) * ROW_PITCH + (fs == 2 ? ZETA_FOV_OFFSET : 0.0)   # row centre in fs
            φ = fov_phi(fs) + η
            sφ, cφ = sincos(φ); sζ, cζ = sincos(ζc)
            pa = _add(_add(_scale(A.x, cζ * cφ), _scale(A.y, cζ * sφ)), _scale(A.z, sζ))
            cra, cdec = vec_radec(unaberrate(pa, g.t0))
            for i in cone_query(bright, cra, cdec, ROW_HALF + deg2rad(40 / 3600))
                (bright.id[i] in ex || bright.G[i] >= gate_G) && continue
                s = source_direction(bright, i, ty)
                lines = _af_lines(detector, bright.G[i])
                hl = (geo_t.n_al + af_geometry(windows, bright.G[i]).n_al) / 2 * PIX_AL
                for (k, col) in enumerate(AF_COLUMNS)
                    tk = g.t0 + column_dt(col) / 86400
                    Ak = attitude(sl, tk)
                    ηs, ζs = field_angles(Ak, aberrate(s, tk), fs)
                    ηu, _ = field_angles(Ak, aberrate(u, tk), g.fov)
                    ccd_row(ζs, fs) == g.row || continue
                    abs(ηs - ηu) * MAS_PER_RAD < hl || continue
                    if lines < own_lines && !(lines >= gl[k, t])
                        gl[k, t] = lines; gid[k, t] = bright.id[i]
                    end
                end
            end
        end
    end
    return WindowScene(own, srcs, gl, gid)
end

# Universe sources whose light reaches a strip's windows (columns, reach = (AL, AC) mas about the window centre at some
# column) in transit g, appended to `out`; `extra(i)` gives the source's integration time `tint` (s) and any more fields.
function _strip_sources!(extra, out, sl, universe, g, u, ty, columns, reach, Gmax, ex, other_fov, same_fov)
    ral, rac = reach
    drift = 0.3e3 * maximum(abs, column_dt.(columns))              # mas: largest relative AC drift over the strip
    rad = hypot(ral, rac + drift) / MAS_PER_RAD + deg2rad(15 / 3600)  # + proper motion over the mission
    K = length(columns)
    fovs = Int[]; other_fov && push!(fovs, 3 - g.fov); same_fov && push!(fovs, g.fov)
    for fs in fovs
        cra, cdec = vec_radec(fs == g.fov ? u : g.v)
        for i in cone_query(universe, cra, cdec, rad)
            (universe.id[i] in ex || universe.G[i] > Gmax) && continue
            s = source_direction(universe, i, ty)
            r1, c1 = column_offsets(sl, g, u, s, fs; columns)
            any(k -> abs(r1[k]) < ral && abs(c1[k]) < rac, 1:K) || continue
            x = extra(i)
            smear = _smear_level(abs(image_ac_rate(sl, s, fs, g.t0)) * x.tint)
            push!(out, (; id = universe.id[i], G = universe.G[i], grvs = universe.grvs[i], bp = universe.bp[i], rp = universe.rp[i],
                        teff = 500 * round(universe.teff[i] / 500),                     # PSF cache (see _smear_level)
                        logg = universe.logg[i], fov = fs, r_al = r1, r_ac = c1, smear, origin = universe.origin[i],
                        Base.structdiff(x, NamedTuple{(:tint,)})...))
        end
    end
    return out
end

"""
    strip_scene(sl, universe, target, geom; columns, reach, G_max, other_fov = true, same_fov = false, exclude = ())
        -> Vector{Vector{NamedTuple}}

Universe sources whose light reaches the windows of a focal-plane strip in each transit: `columns` from
`FP_COLUMNS` (`12:13` for BP/RP, `RVS_COLUMNS` for RVS), `reach` = (AL, AC) mas about the window centre at some
column, sources no fainter than `G_max`. Each source: (; id, G, grvs, bp, rp, teff, logg, fov, r_al, r_ac (one per column),
smear (AC, over an ungated 4.42-s CCD integration), origin). For RVS, a neighbour's dispersed spectrum overlaps the
window for |ρ_AL| up to ~66″ (`reach = (66_000.0, 884.0 + 3000.0)`); its own RVS window and fate are the caller's
(the on-board RVS limit is time-dependent).
"""
function strip_scene(sl::CommandedScanLaw, universe::SkyUniverse, target, geom::Vector{TransitGeometry}; columns,
                     reach, G_max::Real, other_fov::Bool = true, same_fov::Bool = false, exclude = ())
    ex = Set{Int64}(exclude)
    out = [NamedTuple[] for _ in geom]
    for (t, g0) in enumerate(geom)
        ty = scanlaw_year(g0.t0)
        u = _target_dir(target, ty)
        _strip_sources!(i -> (; tint = T_CCD), out[t], sl, universe, _own_geometry(sl, u, g0), u, ty, columns, reach,
                        G_max, ex, other_fov, same_fov)
    end
    return out
end

# A contaminant's light is imaged with a PSF from a cache keyed by spectrum and smear: its AC smear (0–0.8″) is put on
# four levels and its temperature on a 500 K grid, as the target's own smear is (`_SMEAR_LEVELS`); finer steps
# multiply the image tables without changing a contaminant's light measurably.
_smear_level(x) = x < 200 ? 100.0 : x < 400 ? 300.0 : x < 600 ? 500.0 : 700.0

# The transit geometry of this target: a transit placed for another direction (the host of a cone, minutes of arc
# away) is re-placed for the target itself, since its crossing times differ by its offset along scan / 60″ s⁻¹ and
# an other-FoV source drifts ~0.2″ s⁻¹ across scan.
_own_geometry(sl, u, g) = transit_geometry(sl, u, g.fov, g.t0; window = 0.005)

function _target_dir(target, ty)
    dt = ty - target.epoch
    d = deg2rad(target.dec) + target.pmdec * dt / MAS_PER_RAD
    r = deg2rad(target.ra) + target.pmra * dt / MAS_PER_RAD / cosd(target.dec)
    return radec_vec(r, d)
end

_af_lines(d::GateTableDetector, G) = af_lines(d, G)
_af_lines(::AbstractDetector, G) = 4494.0
_gate_onset(d::GateTableDetector) = d.gate_G[1]
_gate_onset(::AbstractDetector) = -Inf

"""
    ccd_sources(ws, G_primary) -> Vector{Vector{NamedTuple}}

The window scene's sources in the form [`ccd_observations`](@ref) takes: contrast `dG` to the primary
(magnitude `G_primary`) and per-CCD offsets.
"""
ccd_sources(ws::WindowScene, G_primary::Real) =
    [NamedTuple[(; dG = s.G - G_primary, r_al = s.r_al, r_ac = s.r_ac, teff = s.teff, logg = s.logg, fov = s.fov,
                 smear = s.smear, window = s.window) for s in v] for v in ws.sources]
