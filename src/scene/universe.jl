# Source universe: the luminous sources around the sky that can put light into a target's windows
# without belonging to its system: field stars in either field of view, bright stars that gate the CCD, faint
# stars below the catalogue limit. A universe is simulated, but can be seeded with real Gaia sources (their
# positions, motions and photometry), completed with synthetic faint sources, or be entirely synthetic.
#
# Positions are propagated linearly with the proper motion; parallax displacements (≤ ϖ, a few mas for field
# stars) are left out: they are small against the windows (0.7″ × 2.1″) and the 1″-per-CCD across-scan drift of
# an other-FoV source.

"""
    SkyUniverse(id, ra, dec, pmra, pmdec, G, teff, logg; grvs, epoch = 2016.0, origin, cell)

A catalogue of luminous sources with a cell index for cone queries. `ra`, `dec` in degrees at `epoch` (Julian
year), proper motions in mas/yr (μα* = μα cos δ), G in mag, `teff`/`logg` for the spectrum the optics images,
`grvs` the RVS magnitude (default G − 0.85, a G−RP ≈ 0.6 star; [`grvs_from_g_rp`](@ref) when RP is known), `bp`/`rp`
the BP and RP magnitudes (default those of a G−RP ≈ 0.5 dwarf: G + 0.33, G − 0.49).
`origin` marks each source `:catalogue` or `:synthetic`. `cell` (degrees) sets the index resolution.
"""
struct SkyUniverse
    id::Vector{Int64}
    ra::Vector{Float64}          # rad
    dec::Vector{Float64}         # rad
    pmra::Vector{Float64}        # mas/yr
    pmdec::Vector{Float64}
    G::Vector{Float64}
    grvs::Vector{Float64}
    bp::Vector{Float64}
    rp::Vector{Float64}
    teff::Vector{Float64}
    logg::Vector{Float64}
    origin::Vector{Symbol}
    epoch::Float64
    # cell index: sources sorted by cell, CSR offsets per (band, ra bin)
    cell::Float64                # rad
    band_start::Vector{Int}      # first cell id of each declination band
    band_nra::Vector{Int}
    offsets::Vector{Int}         # sources of cell c are order[offsets[c]:offsets[c+1]-1]
    order::Vector{Int32}
end

Base.length(u::SkyUniverse) = length(u.id)

function SkyUniverse(id, ra_deg, dec_deg, pmra, pmdec, G, teff, logg; epoch::Real = 2016.0,
                     origin = fill(:catalogue, length(id)), cell::Real = 0.1, grvs = G .- 0.85, bp = G .+ 0.33,
                     rp = G .- 0.49)
    n = length(id)
    all(length(x) == n for x in (ra_deg, dec_deg, pmra, pmdec, G, teff, logg, origin, grvs, bp, rp)) ||
        throw(DimensionMismatch("universe columns"))
    h = deg2rad(cell)
    nb = ceil(Int, π / h)
    band_nra = [max(1, floor(Int, 2π * cos(clamp(-π / 2 + (b - 0.5) * π / nb, -π / 2, π / 2)) / h)) for b in 1:nb]
    band_start = cumsum([0; band_nra[1:end-1]]) .+ 1
    ra = mod.(deg2rad.(collect(Float64, ra_deg)), 2π); dec = deg2rad.(collect(Float64, dec_deg))
    cid = [_cell_id(band_start, band_nra, nb, ra[i], dec[i]) for i in 1:n]
    order = Int32.(sortperm(cid))
    ncell = band_start[end] + band_nra[end] - 1
    counts = zeros(Int, ncell)
    for c in cid; counts[c] += 1; end
    offsets = cumsum([1; counts])
    return SkyUniverse(collect(Int64, id), ra, dec, collect(Float64, pmra), collect(Float64, pmdec),
                       collect(Float64, G), collect(Float64, grvs), collect(Float64, bp), collect(Float64, rp), collect(Float64, teff), collect(Float64, logg), collect(Symbol, origin),
                       Float64(epoch), h, band_start, band_nra, offsets, order)
end

@inline function _band(nb, dec)
    return clamp(floor(Int, (dec + π / 2) / π * nb) + 1, 1, nb)
end
@inline function _cell_id(band_start, band_nra, nb, ra, dec)
    b = _band(nb, dec)
    return band_start[b] + clamp(floor(Int, ra / (2π) * band_nra[b]), 0, band_nra[b] - 1)
end

"""
    cone_query(u, ra, dec, radius) -> Vector{Int}

Indices of the sources within `radius` (radians) of (`ra`, `dec`) (radians) at the universe's epoch; the caller
propagates to its own epoch and applies its own cut (the proper motion moves a source by ≲ 10″ over the mission:
widen `radius` by that much).
"""
function cone_query(u::SkyUniverse, ra::Real, dec::Real, radius::Real)
    nb = length(u.band_nra)
    out = Int[]
    c0 = radec_vec(ra, dec); cr = cos(radius)
    b1 = _band(nb, dec - radius); b2 = _band(nb, dec + radius)
    for b in b1:b2
        nra = u.band_nra[b]
        dlo = -π / 2 + (b - 1) * π / nb; dhi = dlo + π / nb
        cmin = min(cos(dlo), cos(dhi))
        # half-width in α of the cone in this band (all of it near the poles)
        w = (dec + radius >= π / 2 || dec - radius <= -π / 2 || cmin <= sin(radius)) ? π :
            asin(min(1.0, sin(radius) / cmin)) + 1e-9
        if w >= π
            bins = 0:nra-1
        else
            lo = floor(Int, (ra - w) / (2π) * nra); hi = floor(Int, (ra + w) / (2π) * nra)
            bins = hi - lo + 1 >= nra ? (0:nra-1) : (lo:hi)
        end
        for j in bins
            c = u.band_start[b] + mod(j, nra)
            for k in u.offsets[c]:u.offsets[c+1]-1
                i = Int(u.order[k])
                _dot(radec_vec(u.ra[i], u.dec[i]), c0) >= cr && push!(out, i)
            end
        end
    end
    return out
end

"""Direction (unit vector) of source `i` at Julian year `t_yr`, propagated linearly with its proper motion."""
function source_direction(u::SkyUniverse, i::Integer, t_yr::Real)
    dt = t_yr - u.epoch
    d = u.dec[i] + u.pmdec[i] * dt / MAS_PER_RAD
    r = u.ra[i] + u.pmra[i] * dt / MAS_PER_RAD / max(cos(u.dec[i]), 1e-6)
    return radec_vec(r, d)
end

"""
DPAC's ν_eff from BP − RP (Lindegren et al. 2021, Eq. 3): ν_eff = 1.76 − (1.61/π) atan(0.531 C), clamped to
the EDR3 range 1.24–1.72 µm⁻¹; 1.43 µm⁻¹ (the default) without a colour.
"""
nu_eff_from_bprp(c) = (c === missing || !isfinite(c)) ? 1.43 : clamp(1.76 - 1.61 / π * atan(0.531 * c), 1.24, 1.72)

"""
    gaia_universe(tbl; epoch = 2016.0, cell = 0.1)

A universe seeded with Gaia sources: any column table with `source_id`, `ra`, `dec` (deg), `pmra`, `pmdec`
(mas/yr, missing → 0), `phot_g_mean_mag`, `bp_rp` (missing → the default colour), and optionally
`phot_rp_mean_mag` (for G_RVS) and `parallax`. The spectrum is the
single star with the source's ν_eff ([`nu_eff_from_bprp`](@ref), [`teff_of_nu`](@ref), tabulated, on a 200 K grid); log g = 2.5 for
sources that are luminous (M_G < 3.5 with ϖ/σ > 5 when `parallax` is present) and red (BP − RP > 0.9), else 4.5.
Sources without a G magnitude are dropped.
"""
function gaia_universe(tbl; epoch::Real = 2016.0, cell::Real = 0.1)
    G = _ucol(tbl, :phot_g_mean_mag)
    keep = findall(g -> g !== missing && isfinite(g), G)
    v(name, default) = (x = _ucol(tbl, name); x === nothing ? fill(default, length(keep)) :
                        [(y = x[i]; y === missing || !isfinite(y) ? default : Float64(y)) for i in keep])
    bprp = v(:bp_rp, NaN); plx = v(:parallax, NaN); rp = v(:phot_rp_mean_mag, NaN)
    Gk = Float64.(G[keep])
    grvs = [isfinite(rp[k]) ? grvs_from_g_rp(Gk[k], rp[k]) : Gk[k] - 0.85 for k in eachindex(keep)]
    bp = v(:phot_bp_mean_mag, NaN)
    for k in eachindex(keep)            # BP from RP + colour where only those are given; defaults where missing
        isfinite(bp[k]) || (bp[k] = isfinite(rp[k]) && isfinite(bprp[k]) ? rp[k] + bprp[k] : Gk[k] + 0.33)
        isfinite(rp[k]) || (rp[k] = isfinite(bprp[k]) ? bp[k] - bprp[k] : Gk[k] - 0.49)
    end
    logg = [(isfinite(plx[k]) && plx[k] > 0 && G[keep[k]] + 5 * log10(plx[k] / 100) < 3.5 && bprp[k] > 0.9) ? 2.5 : 4.5
            for k in eachindex(keep)]
    # T_eff(ν_eff) tabulated once per log g (a root-find through the SED library per source is far too slow for
    # millions of sources) and quantised to 200 K, the grid the image model caches its PSFs on
    nus = collect(range(1.24, 1.72; length = 97))
    tab = Dict(lg => [teff_of_nu(x; logg = lg) for x in nus] for lg in (2.5, 4.5))
    function tq(nu, lg)
        x = clamp((nu - nus[1]) / (nus[2] - nus[1]), 0.0, length(nus) - 1.0)
        i = min(floor(Int, x), length(nus) - 2); w = x - i
        t = (1 - w) * tab[lg][i+1] + w * tab[lg][i+2]
        return 200 * round(t / 200)
    end
    teff = [tq(nu_eff_from_bprp(bprp[k]), logg[k]) for k in eachindex(keep)]
    return SkyUniverse(Int64.(_ucol(tbl, :source_id)[keep]), v(:ra, NaN), v(:dec, NaN), v(:pmra, 0.0), v(:pmdec, 0.0),
                       Gk, teff, logg; epoch, cell, grvs, bp, rp)
end
_ucol(tbl, name::Symbol) = name in propertynames(tbl) ? getproperty(tbl, name) : nothing

"""
    synthetic_universe(rng, ra, dec, radius; density, G_min, G_max, slope = 0.35, teff = 4500, epoch, first_id)

Synthetic field sources in a cone (radians): a Poisson number with `density` sources per square degree in
[G_min, G_max], magnitudes from the cumulative law N(<G) ∝ 10^(slope·G), uniform on the sky, at rest, with one
spectrum (`teff`, log g 4.5) or a vector of temperatures to draw from. Ids count down from `first_id` (negative,
so they never collide with Gaia ids).
"""
function synthetic_universe(rng::AbstractRNG, ra::Real, dec::Real, radius::Real; density::Real, G_min::Real,
                            G_max::Real, slope::Real = 0.35, teff = 4500.0, epoch::Real = 2016.0,
                            first_id::Integer = -1, cell::Real = 0.1)
    area = 2π * (1 - cos(radius)) * (180 / π)^2
    n = _poisson(rng, density * area)
    c0 = radec_vec(ra, dec)
    a = abs(c0[3]) < 0.9 ? (0.0, 0.0, 1.0) : (1.0, 0.0, 0.0)
    e1 = _unit(_cross(a, c0)); e2 = _cross(c0, e1)
    ras = zeros(n); decs = zeros(n); Gs = zeros(n)
    lo, hi = 10^(slope * G_min), 10^(slope * G_max)
    for k in 1:n
        cr = 1 - rand(rng) * (1 - cos(radius)); sr = sqrt(1 - cr^2); ϕ = 2π * rand(rng)
        d = _add(_scale(c0, cr), _add(_scale(e1, sr * cos(ϕ)), _scale(e2, sr * sin(ϕ))))
        r, dd = vec_radec(d); ras[k] = rad2deg(r); decs[k] = rad2deg(dd)
        Gs[k] = log10(lo + rand(rng) * (hi - lo)) / slope
    end
    te = teff isa Number ? fill(Float64(teff), n) : [Float64(rand(rng, teff)) for _ in 1:n]
    return SkyUniverse(collect(Int64, first_id:-1:first_id-n+1), ras, decs, zeros(n), zeros(n), Gs, te, fill(4.5, n);
                       epoch, origin = fill(:synthetic, n), cell)
end

function _poisson(rng, λ)
    λ <= 0 && return 0
    λ > 50 && return max(0, round(Int, λ + sqrt(λ) * randn(rng)))
    L = exp(-λ); k = 0; p = 1.0
    while true
        p *= rand(rng)
        p < L && return k
        k += 1
    end
end

"""Merge universes (ids must not collide)."""
function Base.vcat(us::SkyUniverse...; cell::Real = rad2deg(first(us).cell))
    ep = first(us).epoch
    all(u -> u.epoch == ep, us) || throw(ArgumentError("universes at different epochs"))
    cat(f) = reduce(vcat, [getfield(u, f) for u in us])
    allunique(cat(:id)) || throw(ArgumentError("source ids collide"))
    return SkyUniverse(cat(:id), rad2deg.(cat(:ra)), rad2deg.(cat(:dec)), cat(:pmra), cat(:pmdec), cat(:G),
                       cat(:teff), cat(:logg); epoch = ep, origin = cat(:origin), cell, grvs = cat(:grvs), bp = cat(:bp),
                       rp = cat(:rp))
end

# ------------------------------------------------------------------------------------------------------------------
# A synthetic sky seeded with Gaia's counts: sources generated lazily per sky cell, keyed by the cell, so the same
# position always holds the same synthetic sources whoever asks; density and luminosity function from DR3 counts per
# HEALPix pixel and G bin.
# ------------------------------------------------------------------------------------------------------------------

"""
    GaiaCounts(hp, g, n; level = 6, dg = 0.5)

Gaia source counts per nested HEALPix pixel (`level`) and G bin [g, g + dg) (`scripts/universe/fetch_counts.py`:
DR3, level 6, 0.5 mag). [`count_density`](@ref) gives sources per square degree per bin at a position.
"""
struct GaiaCounts
    level::Int
    dg::Float64
    g0::Float64
    nbin::Int
    dens::Dict{Int,Vector{Float64}}          # per pixel: sources per deg² in each bin
end

function GaiaCounts(hp, g, n; level::Integer = 6, dg::Real = 0.5)
    g0 = floor(minimum(g) / dg) * dg
    nbin = round(Int, (maximum(g) - g0) / dg) + 1
    area = 41252.96124941928 / (12 * 4^level)
    d = Dict{Int,Vector{Float64}}()
    for (p, gi, ni) in zip(hp, g, n)
        v = get!(() -> zeros(nbin), d, Int(p))
        v[round(Int, (gi - g0) / dg) + 1] += ni / area
    end
    return GaiaCounts(Int(level), Float64(dg), g0, nbin, d)
end

"""Nested HEALPix pixel of colatitude θ and longitude φ (radians) at `level` (Górski et al. 2005)."""
function ang2pix_nest(level::Integer, θ::Real, φ::Real)
    nside = 1 << level
    z = cos(θ); za = abs(z)
    tt = mod(φ, 2π) / (π / 2)                 # in [0, 4)
    if za <= 2 / 3
        temp1 = nside * (0.5 + tt); temp2 = nside * (z * 0.75)
        jp = floor(Int, temp1 - temp2); jm = floor(Int, temp1 + temp2)
        ifp = jp ÷ nside; ifm = jm ÷ nside
        face = ifp == ifm ? (ifp | 4) : ifp < ifm ? ifp : ifm + 8
        ix = jm & (nside - 1); iy = nside - (jp & (nside - 1)) - 1
    else
        ntt = min(3, floor(Int, tt)); tp = tt - ntt
        tmp = nside * sqrt(3 * (1 - za))
        jp = min(nside - 1, floor(Int, tp * tmp)); jm = min(nside - 1, floor(Int, (1 - tp) * tmp))
        if z >= 0
            face = ntt; ix = nside - jm - 1; iy = nside - jp - 1
        else
            face = ntt + 8; ix = jp; iy = jm
        end
    end
    ipf = 0
    for b in 0:level-1
        ipf |= ((ix >> b) & 1) << (2b) | ((iy >> b) & 1) << (2b + 1)
    end
    return face * nside^2 + ipf
end

"""Sources per square degree in each G bin at (ra, dec) (radians); the bins' lower edges are `g0 + (k−1) dg`."""
function count_density(gc::GaiaCounts, ra::Real, dec::Real)
    p = ang2pix_nest(gc.level, π / 2 - dec, ra)
    return get(gc.dens, p, zeros(gc.nbin))
end

const _SYN_TEFF = (3500.0, 4500.0, 5500.0, 6500.0)       # quantised: the image model caches PSFs by spectrum
const _SYN_TEFF_P = (0.30, 0.35, 0.25, 0.10)
const _SYN_BPG = (1.15, 0.55, 0.33, 0.19)                 # BP − G, G − RP, G − G_RVS of dwarfs at those temperatures
const _SYN_GRP = (1.05, 0.65, 0.47, 0.36)
const _SYN_GRVS = (1.55, 0.95, 0.70, 0.55)

"""
    synthetic_sky(gc, centres, radius; cell = 30.0, G_max = 21.5, seed = 0, real_cover = nothing, first_id = -10^12)

A synthetic universe covering the sky cells (`cell` arcsec) that touch any disc of `radius` (radians) around the
`centres` (unit vectors). Each cell's sources are drawn from its own keyed stream with the Gaia density and
luminosity function at its centre (`gc`), uniform in the cell, G uniform within each 0.5-mag bin up to `G_max`, at
rest, with one of four spectra. `real_cover(dir, G) -> Bool` removes synthetic sources where real ones were fetched
(e.g. within 20″ of a fetched patch centre at any G). Ids are negative and unique per cell.
"""
function synthetic_sky(gc::GaiaCounts, centres::AbstractVector, radius::Real; cell::Real = 30.0, G_max::Real = 21.5,
                       seed::Integer = 0, real_cover = nothing, epoch::Real = 2016.0)
    h = deg2rad(cell / 3600)
    nb = ceil(Int, π / h)
    cells = Set{Tuple{Int,Int}}()
    for c in centres
        ra, dec = vec_radec(c)
        b1 = clamp(floor(Int, (dec - radius + π / 2) / π * nb) + 1, 1, nb)
        b2 = clamp(floor(Int, (dec + radius + π / 2) / π * nb) + 1, 1, nb)
        for b in b1:b2
            dlo = -π / 2 + (b - 1) * π / nb
            nra = max(1, floor(Int, 2π * cos(clamp(dlo + 0.5π / nb, -π / 2, π / 2)) / h))
            cmin = min(cos(dlo), cos(dlo + π / nb))
            w = cmin <= sin(radius) ? π : asin(min(1.0, sin(radius) / cmin)) + 1e-12
            if w >= π
                for j in 0:nra-1; push!(cells, (b, j)); end
            else
                lo = floor(Int, (ra - w) / (2π) * nra); hi = floor(Int, (ra + w) / (2π) * nra)
                for j in lo:hi; push!(cells, (b, mod(j, nra))); end
            end
        end
    end
    id = Int64[]; ras = Float64[]; decs = Float64[]; Gs = Float64[]; te = Float64[]; qs = Int[]
    kmax = floor(Int, (G_max - gc.g0) / gc.dg) + 1
    for (b, j) in cells
        dlo = -π / 2 + (b - 1) * π / nb; dhi = dlo + π / nb
        nra = max(1, floor(Int, 2π * cos(clamp(dlo + 0.5π / nb, -π / 2, π / 2)) / h))
        rlo = 2π * j / nra; rhi = 2π * (j + 1) / nra
        area = (sin(dhi) - sin(dlo)) * (rhi - rlo) * (180 / π)^2
        dens = count_density(gc, (rlo + rhi) / 2, (dlo + dhi) / 2)
        rng = Xoshiro(hash((UInt64(seed), b, j, :synthetic_sky)))
        k0 = 0
        for k in 1:min(kmax, gc.nbin)
            n = _poisson(rng, dens[k] * area)
            for _ in 1:n
                r = rlo + rand(rng) * (rhi - rlo)
                d = asin(sin(dlo) + rand(rng) * (sin(dhi) - sin(dlo)))
                Gk = gc.g0 + (k - 1 + rand(rng)) * gc.dg
                Gk > G_max && continue
                k0 += 1
                real_cover !== nothing && real_cover(radec_vec(r, d), Gk) && continue
                x = rand(rng); q = 1
                while q < length(_SYN_TEFF) && x > sum(_SYN_TEFF_P[1:q]); q += 1; end
                push!(id, -(Int64(b) * 100_000_000 + Int64(j) * 1000 + k0)); push!(ras, rad2deg(r)); push!(decs, rad2deg(d))
                push!(Gs, Gk); push!(te, _SYN_TEFF[q]); push!(qs, q)
            end
        end
    end
    n = length(id)
    return SkyUniverse(id, ras, decs, zeros(n), zeros(n), Gs, te, fill(4.5, n); epoch, origin = fill(:synthetic, n),
                       bp = Gs .+ [_SYN_BPG[q] for q in qs], rp = Gs .- [_SYN_GRP[q] for q in qs],
                       grvs = Gs .- [_SYN_GRVS[q] for q in qs])
end
