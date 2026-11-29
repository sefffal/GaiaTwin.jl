# Scene, X1: per-component G/BP/RP from the solar-metallicity
# MIST main sequence (data/scene/mist_ms_feh0.csv, scripts/build_mist_ms.py).
# Rung 1.5: band magnitudes are taken from the isochrone, not integrated from an
# SED; the SED route (needed for RVS) comes with RVS rung 2.

struct MISTSequence
    lm::Vector{Float64}
    MG::Vector{Float64}
    MBP::Vector{Float64}
    MRP::Vector{Float64}
    MV::Vector{Float64}
    Teff::Vector{Float64}
    logg::Vector{Float64}
end

const _MIST = Ref{Union{Nothing,MISTSequence}}(nothing)

function mist_sequence()
    _MIST[] === nothing || return _MIST[]
    path = joinpath(dirname(dirname(@__DIR__)), "data", "scene", "mist_ms_feh0.csv")
    l = readlines(path); h = split(l[1], ',')
    col(name) = [parse(Float64, split(r, ',')[findfirst(==(name), h)]) for r in l[2:end]]
    _MIST[] = MISTSequence(col("log_mass"), col("MG"), col("MBP"), col("MRP"), col("MV"), col("Teff"), col("logg"))
end

# linear interpolation of y at x on a monotone (either direction) grid, clamped
function _interp_mono(x, xs, ys)
    if xs[1] > xs[end]
        xs, ys = reverse(xs), reverse(ys)
    end
    x <= xs[1] && return ys[1]
    x >= xs[end] && return ys[end]
    i = searchsortedlast(xs, x)
    t = (x - xs[i]) / (xs[i+1] - xs[i])
    return (1 - t) * ys[i] + t * ys[i+1]
end

"""
    ms_colour_mags(M_G) -> (; MG, MBP, MRP, log_mass, in_range)

Main-sequence BP and RP absolute magnitudes at absolute G (clamped to the grid,
0.1–5 M☉; `in_range = false` outside it, e.g. giants).
"""
function ms_colour_mags(MG)
    s = mist_sequence()
    in_range = minimum(s.MG) <= MG <= maximum(s.MG)
    return (; MG, MBP = _interp_mono(MG, s.MG, s.MBP), MRP = _interp_mono(MG, s.MG, s.MRP),
            log_mass = _interp_mono(MG, s.MG, s.lm), teff = _interp_mono(MG, s.MG, s.Teff),
            logg = _interp_mono(MG, s.MG, s.logg), in_range)
end

"""
    pair_photometry(G, dG, parallax_mas; blended = true)

Apparent G/BP/RP of both components of a pair on the MIST main sequence.
`G` is the catalogue G of the primary source: the blend when the pair is
unresolved (`blended = true`, the default), the primary alone otherwise.
Extinction is neglected.
"""
function pair_photometry(G, dG, parallax_mas; blended::Bool = true)
    f = 10^(-0.4dG)
    G1 = blended ? G + 2.5log10(1 + f) : G
    μ = -5log10(parallax_mas / 100)                 # distance modulus
    c1 = ms_colour_mags(G1 - μ)
    c2 = ms_colour_mags(G1 + dG - μ)
    comp(c) = (; G = c.MG + μ, BP = c.MBP + μ, RP = c.MRP + μ, teff = c.teff, logg = c.logg, mass = 10^c.log_mass)
    return (; primary = comp(c1), secondary = comp(c2), in_range = c1.in_range && c2.in_range)
end
