"""
    Transits(jd, psi, plx_factor)

FoV transits of one source from the scan law (GOST / epochalypse tables).
`psi` is the scan position angle: the along-scan (AL) unit vector is
(sin ψ, cos ψ) in (α*, δ), the DR4 epoch-astrometry convention.
"""
struct Transits
    jd::Vector{Float64}
    psi::Vector{Float64}
    plx_factor::Vector{Float64}
    function Transits(jd, psi, plx)
        length(jd) == length(psi) == length(plx) || throw(DimensionMismatch("transit columns"))
        new(collect(Float64, jd), collect(Float64, psi), collect(Float64, plx))
    end
end

Base.length(tr::Transits) = length(tr.psi)

"""Cut a transit list to a release window (`astro=true`: the astrometric span)."""
function Base.filter(rel::Release, tr::Transits; astro::Bool = true)
    lo = astro ? rel.astro_start_jd : rel.start_jd
    k = findall(j -> lo <= j <= rel.end_jd, tr.jd)
    return Transits(tr.jd[k], tr.psi[k], tr.plx_factor[k])
end

t_yr(tr::Transits) = 2000.0 .+ (tr.jd .- 2451545.0) ./ 365.25

"""Five-parameter AL design matrix [ϖ factor, sin ψ, cos ψ, Δt sin ψ, Δt cos ψ]."""
function design5(tr::Transits; t_ref = 2016.0)
    dt = t_yr(tr) .- t_ref
    s, c = sin.(tr.psi), cos.(tr.psi)
    return hcat(tr.plx_factor, s, c, dt .* s, dt .* c)
end

"""AL and AC components of an (α*, δ) offset at scan angle ψ."""
@inline function project_al(dE, dN, psi)
    s, c = sincos(psi)
    return dE * s + dN * c, dE * c - dN * s
end

# Field of view of a transit from the transit times alone. The two telescopes are 106.5° apart and the spin
# period is 6 h, so a source seen by the preceding field of view (1) is seen by the following one (2) 1.775 h
# later, and by the preceding one again 4.225 h after that. Gaps in a scan-law table are 1.776 h (1 → 2),
# 4.228 h (2 → 1) or 6.00 h (same field of view) to within a few seconds.
const FOV_GAP_PF = 1.776 / 24      # days
const FOV_GAP_FP = 4.228 / 24
const FOV_GAP_SPIN = 6.004 / 24

"""
    fov_from_times(jd; tol = 0.1 h) -> Vector{Int}

Field of view (1 = preceding, 2 = following) of every transit, from the gaps between consecutive transit
times; 0 where it cannot be told (a transit with no neighbour within a spin period, or a chain made only of
6-h gaps).
"""
function fov_from_times(jd::AbstractVector; tol::Real = 0.1 / 24)
    n = length(jd); fov = zeros(Int, n)
    n == 0 && return fov
    o = sortperm(jd)
    near(dt, g) = abs(dt - g) < tol
    # link consecutive transits: +1 = other field of view next, 0 = same, nothing = no link
    i = 1
    while i <= n
        j = i                                          # chain i..j of linked transits
        rel = [0]                                      # parity relative to the first of the chain
        first_fov = 0
        while j < n
            dt = jd[o[j+1]] - jd[o[j]]
            if near(dt, FOV_GAP_PF)
                first_fov == 0 && (first_fov = isodd(rel[end]) ? 2 : 1)   # transit j is preceding
                push!(rel, rel[end] + 1)
            elseif near(dt, FOV_GAP_FP)
                first_fov == 0 && (first_fov = isodd(rel[end]) ? 1 : 2)   # transit j is following
                push!(rel, rel[end] + 1)
            elseif near(dt, FOV_GAP_SPIN)
                push!(rel, rel[end])
            else
                break
            end
            j += 1
        end
        if first_fov != 0
            for (k, r) in enumerate(rel)
                fov[o[i+k-1]] = isodd(r) ? 3 - first_fov : first_fov
            end
        end
        i = j + 1
    end
    return fov
end
fov_from_times(tr::Transits; kw...) = fov_from_times(tr.jd; kw...)
