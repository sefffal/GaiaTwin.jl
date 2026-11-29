# Scene layer, rung 0/1: a primary plus one secondary. Barycentre at
# the origin; primary at −β_m ρ⃗(t), secondary at (1 − β_m) ρ⃗(t).

"""
    PairScene(G, dG, dE, dN; beta_m = nothing)

A pair with primary magnitude `G`, contrast `dG` = G₂ − G₁, and secondary −
primary offsets `dE`, `dN` (mas; one per transit, or scalars broadcast). The
mass fraction β_m defaults to the rung-1 rough main-sequence relation
[`mlr_q`](@ref). Rung 2 will carry per-component SEDs and band rates instead.
"""
struct PairScene
    G::Float64
    dG::Float64
    dE::Vector{Float64}
    dN::Vector{Float64}
    beta_m::Float64
    teff::NTuple{2,Float64}      # effective temperature of the primary and the secondary (K)
    logg::NTuple{2,Float64}
    a0::Float64                  # interstellar extinction A_0 (mag), the same for both components
end
PairScene(G, dG, dE, dN, beta_m) = PairScene(G, dG, dE, dN, beta_m, (5800.0, 5800.0), (4.5, 4.5), 0.0)
PairScene(G, dG, dE, dN, beta_m, teff, logg) = PairScene(G, dG, dE, dN, beta_m, teff, logg, 0.0)

"""
Keywords: `teff`, `logg` = (primary, secondary) for the component spectra (rung-2 optics;
default 5800 K, log g 4.5 for both). With `parallax` (mas) and no `teff`, both are taken
from the MIST main sequence at the components' absolute G (`pair_photometry`; `blended`
says whether `G` is the blend's magnitude). `a0`: interstellar extinction (mag at 550 nm, CCM89 R_V = 3.1),
applied to both spectra; the fit template stays an unreddened star of the same measured colour.
"""
function PairScene(G, dG, dE, dN; beta_m = nothing, n::Integer = max(length(dE), length(dN)),
                   teff = nothing, logg = nothing, parallax = nothing, blended::Bool = true, a0::Real = 0.0)
    bm = beta_m === nothing ? (q = mlr_q(dG); q / (1 + q)) : Float64(beta_m)
    fill_n(x) = x isa Number ? fill(Float64(x), n) : collect(Float64, x)
    te, lg = (5800.0, 5800.0), (4.5, 4.5)
    if teff === nothing && parallax !== nothing
        ph = pair_photometry(G, dG, parallax; blended)
        te = (ph.primary.teff, ph.secondary.teff); lg = (ph.primary.logg, ph.secondary.logg)
    end
    teff === nothing || (te = (Float64(teff[1]), Float64(teff[2])))
    logg === nothing || (lg = (Float64(logg[1]), Float64(logg[2])))
    return PairScene(Float64(G), Float64(dG), fill_n(dE), fill_n(dN), bm, te, lg, Float64(a0))
end

PairScene(tr::Transits, G, dG, dE::Number, dN::Number; kw...) =
    PairScene(G, dG, dE, dN; n = length(tr), kw...)

flux_ratio(s::PairScene) = 10^(-0.4 * s.dG)
beta_f(s::PairScene) = (f = flux_ratio(s); f / (1 + f))

"""
    mlr_q(dG; slope = 0.11)

Rough main-sequence mass ratio from a G-band contrast, q = 10^(−slope·ΔG)
(L_G ∝ M^3.6 over FGK dwarfs). Enters only through β_m.
"""
mlr_q(dG; slope = 0.11) = 10.0^(-slope * dG)

"""Kepler's equation by 30 Newton steps (rung-1 parity: fixed iteration count)."""
function kepler_E(M, e; n_iter = 30)
    E = e < 0.8 ? M : π
    for _ in 1:n_iter
        E -= (E - e * sin(E) - M) / (1 - e * cos(E))
    end
    return E
end

"""
    relative_position(t_yr, P_yr, a_mas, e, inc_deg, Om_deg, om_deg, T_yr)

Secondary − primary offset (Δα*, Δδ) in mas from Campbell elements in the
visual-binary (ORB6) convention: PA from north through east,
tan(θ − Ω) = tan(ν + ω) cos i.
"""
function relative_position(t::Real, P_yr, a_mas, e, inc_deg, Om_deg, om_deg, T_yr)
    M = 2π * mod((t - T_yr) / P_yr, 1.0)
    E = kepler_E(M, e)
    ν = 2 * atan(sqrt(1 + e) * sin(E / 2), sqrt(1 - e) * cos(E / 2))
    r = a_mas * (1 - e * cos(E))
    i, Ω, ω = deg2rad(inc_deg), deg2rad(Om_deg), deg2rad(om_deg)
    u = ν + ω
    dN = r * (cos(u) * cos(Ω) - sin(u) * sin(Ω) * cos(i))
    dE = r * (cos(u) * sin(Ω) + sin(u) * cos(Ω) * cos(i))
    return dE, dN
end

function relative_position(t::AbstractVector, args...)
    out = relative_position.(t, Ref.(args)...)
    return first.(out), last.(out)
end
