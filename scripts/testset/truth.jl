# Truth of the DR4 test set: host stars (real DR3 sources within 100 pc) and their companion systems drawn from the
# Octopodes population posterior of the demographics paper (letter-release-rev060), mapped to each host's mass.
# Included by make_truth.jl and simulate.jl. See README.md in this directory for the model and the choices.
using GaiaTempest, GaiaTwin, Arrow, JLD2, Distributions, Random, Statistics, LinearAlgebra
const GT = GaiaTempest
const GTw = GaiaTwin
const PO = GaiaTempest.PlanetOrbits

const PATHS = (;
    mist = get(() -> joinpath(ENV["GAIATWIN_PROJECT"], "gaia/hip-jun26/job-prep/mist_data"), ENV, "TESTSET_MIST"),
    fits = get(() -> joinpath(ENV["GAIATWIN_PROJECT"], "gaia/hip-jun26/paper-demographics/analysis/letter-release-rev060/work/fits"), ENV, "TESTSET_FITS"),
    star_table = get(() -> joinpath(ENV["GAIATWIN_PROJECT"], "gaia/hip-jun26/paper-demographics/analysis/letter-release-rev060/work/star_table.csv"), ENV, "TESTSET_STARTABLE"),
    atmo = get(() -> joinpath(ENV["GAIATWIN_PROJECT"], "gaia/ATMO2020"), ENV, "TESTSET_ATMO"),
    # v2 physics (the grids GaiaTempest's host and companion models read; raw files and checksums in
    # $GAIATWIN_PROJECT/dr4/grids/, processed CSVs built there by GaiaTempest branch wd-ucd's
    # data/make_ucd_grid.jl and data/make_wd_grid.jl)
    grids = get(() -> joinpath(ENV["GAIATWIN_PROJECT"], "dr4/grids"), ENV, "TESTSET_GRIDS"),
    # the Montreal sequences as GaiaTempest reads them (its data/wd_grid.csv, the file behind `GT.WD_GRID`)
    wd_csv = get(ENV, "TESTSET_WD_CSV", joinpath(pkgdir(GaiaTempest), "data", "wd_grid.csv")))

const MSUN_MJUP = 1047.57
const M_PLANET = 13 / MSUN_MJUP         # deuterium-burning limit: planet / brown-dwarf boundary (Msun)
const M_HBURN = 10^-1.1                 # the MIST grid's lowest mass (0.0794 Msun): star / brown-dwarf boundary
const DAY_YR = 365.25
const REF_EPOCH_MJD = 57936.375         # J2017.5, the DR4 reference epoch

# ---------------------------------------------------------------------------------------------------------------
# Population: the paper's final model is a histogram π over (log P, log q) cells and a multiplicity ψ over
# N = 0..3, fitted per host-mass bin (cut_{M,K,G,F,A,B}.jld2). Grid (src/population.jl of the release): P cells of
# 0.756 dex from 1 d to 1e5 yr (10), q cells of 0.25 dex from 1e-5 to 10^0.75 (23, of which j ≤ 20 are q ≤ 1);
# cell index ℓ = i + 10 (j − 1).
# ---------------------------------------------------------------------------------------------------------------
const LOGP_EDGES = collect(range(log10(1 / DAY_YR), 5.0, 11))     # log10 P [yr]
const LOGQ_EDGES = collect(range(-5.0, 0.75, 24))
const NQ_USED = 20
const BIN_NAMES = ("M", "K", "G", "F", "A", "B")

struct PopBin
    name::String
    mass::Float64               # median photometric host mass of the bin's fitted stars (Msun)
    pi::Matrix{Float64}         # 230 × ndraw
    psi::Matrix{Float64}        # 4 × ndraw
    keep::BitVector             # 230: the cell is inside the paper's sensitivity mask for this bin (≥ 300 stars)
end

# The paper's per-bin mask (figures/fig4_desert_profiles.jl `keep`, NMASK = 300): a q cell is kept in every P cell
# whose sensitivity rows all have a finite q_N300 and whose lower q edge is at or above the largest q_N300 over the P
# cell. (Applied per P cell here; the paper applies it over its 2.9-94 yr window.)
function sens_keep(path)
    lines = readlines(path); h = split(lines[1], ',')
    ilo, ihi, iq = findfirst(==("logP_lo"), h), findfirst(==("logP_hi"), h), findfirst(==("q_N300"), h)
    rows = [split(l, ',') for l in lines[2:end]]
    lo = [parse(Float64, r[ilo]) for r in rows]; hi = [parse(Float64, r[ihi]) for r in rows]
    qv = [isempty(r[iq]) ? NaN : log10(parse(Float64, r[iq])) for r in rows]
    keep = falses(230)
    for i in 1:10
        v = qv[(hi .> LOGP_EDGES[i]) .& (lo .< LOGP_EDGES[i+1])]
        lim = all(isfinite, v) ? maximum(v) : Inf
        for j in 1:23
            keep[i+10*(j-1)] = LOGQ_EDGES[j] >= lim - 1e-9
        end
    end
    return keep
end

function load_population(; fits = PATHS.fits, star_table = PATHS.star_table)
    lines = readlines(star_table)
    h = split(lines[1], ',')
    ih, im = findfirst(==("hip"), h), findfirst(==("m_pri_50"), h)
    mass_of = Dict{Int,Float64}()
    for l in lines[2:end]
        f = split(l, ',')
        mass_of[parse(Int, f[ih])] = parse(Float64, f[im])
    end
    sensdir = joinpath(dirname(fits), "sens")
    bins = PopBin[]
    for b in (BIN_NAMES..., "pool")
        d = jldopen(joinpath(fits, b == "pool" ? "pool.jld2" : "cut_$b.jld2"))
        hip = d["hip"]; pim = Matrix{Float64}(d["pi"]); psi = Matrix{Float64}(d["psi"])
        close(d)
        size(pim, 1) == 230 && size(psi, 1) == 4 || error("$b: unexpected shapes $(size(pim)), $(size(psi))")
        ms = [mass_of[Int(x)] for x in hip if haskey(mass_of, Int(x))]
        length(ms) == length(hip) || error("$b: $(length(hip) - length(ms)) fitted stars missing from the star table")
        push!(bins, PopBin(b, median(ms), pim, psi, sens_keep(joinpath(sensdir, b == "pool" ? "pool.csv" : "cut_$b.csv"))))
    end
    issorted([b.mass for b in bins[1:end-1]]) || error("population bins are not ordered in mass")
    return bins
end

"""
    pick_bin(rng, bins, M) -> (bin index, interpolation weight of the upper bin)

Host-mass mapping: between two bin centres (median masses) the population is the mixture of the two bins' models
with weights linear in log M (a draw picks one bin with those probabilities, so the expected occurrence in every
cell is interpolated linearly in log M); outside the outermost centres the end bin is used (constant extrapolation).
`bins` is the six mass bins (the pool, last in `load_population`'s list, is not a mass bin).
"""
function pick_bin(rng, bins, M)
    lm = log10(M); c = [log10(b.mass) for b in bins]
    lm <= c[1] && return 1, 0.0
    lm >= c[end] && return length(bins), 0.0
    k = searchsortedlast(c, lm)
    t = (lm - c[k]) / (c[k+1] - c[k])
    return (rand(rng) < t ? k + 1 : k), t
end

# Low-mass extrapolation below the M bin's median mass (0.53 Msun): the paper has no constraint below ~0.2 Msun.
# Stellar companions (q ≥ 0.1) are thinned by (M / M_M)^0.3, which follows the decline of the M-dwarf multiplicity
# fraction with primary mass (Winters et al. 2019, AJ 157, 216: 28.8 % at 0.3-0.6, 23.5 % at 0.15-0.3, 19.4 % at
# 0.075-0.15 Msun). Planets and brown dwarfs keep the M bin's rates.
const LOWMASS_SLOPE = 0.3
const ALIAS_COL = 4             # the 0.51-2.9 yr column: the 1-yr alias of blended binaries (paper Fig. 2)

"""
    cell_rates(b, d, pool, dp, M) -> (λ (200 cells, q ≤ 1), E_n of the bin draw)

Expected companions per star in every cell, λ_ℓ = E_n π_ℓ, for posterior draw `d` of bin `b`, regularised where the
paper does not claim a measurement: cells outside the bin's sensitivity mask take the pool fit's rate (draw `dp`) scaled to the host mass `M`
(`pool_mass_gamma`),
and the 1-yr alias column takes the mean of its two neighbouring P cells. (Without this the M bin's posterior puts
0.19 companions per star at q 0.010-0.018, P 32-180 d, inside its masked region, against the few per cent RV
surveys find for M dwarfs.)
"""
# Host-mass scaling of the pool's rate when it stands in for a masked cell, occurrence ∝ M^γ at fixed companion mass
# m = q M (cell centre): γ = 0 below 0.3 MJup (small planets; no strong trend), 1.0 for 0.3-5 MJup (Johnson et al.
# 2010, PASP 122, 905), 2.8 for 5-13 MJup and −0.4 for 13-80 MJup (the paper's own host-mass slopes, app-3.tex:97),
# 0 for stars.
function pool_mass_gamma(mc)
    mj = mc * MSUN_MJUP
    return mj < 0.3 ? 0.0 : mj < 5 ? 1.0 : mj < 13 ? 2.8 : mj < 80 ? -0.4 : 0.0
end

function cell_rates(b::PopBin, d::Int, pool::PopBin, dp::Int, M::Float64)
    En = sum((0:3) .* b.psi[:, d]); Ep = sum((0:3) .* pool.psi[:, dp])
    λ = zeros(10, NQ_USED)
    for j in 1:NQ_USED, i in 1:10
        ℓ = i + 10 * (j - 1)
        mc = 10^(0.5 * (LOGQ_EDGES[j] + LOGQ_EDGES[j+1])) * M
        λ[i, j] = b.keep[ℓ] ? En * b.pi[ℓ, d] : Ep * pool.pi[ℓ, dp] * (M / pool.mass)^pool_mass_gamma(mc)
    end
    λ[ALIAS_COL, :] .= 0.5 .* (λ[ALIAS_COL-1, :] .+ λ[ALIAS_COL+1, :])
    # beyond 94.4 yr (P cells 8-10) the paper claims nothing (Fig. 2 mask; the widest cell is inflated by chance-
    # alignment CPM pairs): stellar companions (q ≥ 0.1) follow the Raghavan et al. (2010) log-normal period
    # distribution (μ = 5.03, σ = 2.28 in log10 P[d]) normalised to the bin's own rate at 2.9-94 yr (cells 6-7);
    # substellar companions keep the 16.5-94 yr rate (cell 7) halved per further 0.76 dex cell (wide planets and brown
    # dwarfs fall off beyond ~100 au in direct-imaging surveys)
    w = [cdf(Normal(5.03, 2.28), log10(DAY_YR) + LOGP_EDGES[i+1]) - cdf(Normal(5.03, 2.28), log10(DAY_YR) + LOGP_EDGES[i]) for i in 1:10]
    for j in 1:NQ_USED
        if LOGQ_EDGES[j] >= -1 - 1e-9
            r = (λ[6, j] + λ[7, j]) / (w[6] + w[7])
            for i in 8:10; λ[i, j] = r * w[i]; end
        else
            for i in 8:10; λ[i, j] = λ[7, j] * 0.5^(i - 7); end
        end
    end
    return λ, En
end

cell_logP(rng, i) = LOGP_EDGES[i] + rand(rng) * (LOGP_EDGES[i+1] - LOGP_EDGES[i])
cell_logq(rng, j) = LOGQ_EDGES[j] + rand(rng) * (LOGQ_EDGES[j+1] - LOGQ_EDGES[j])

# ---------------------------------------------------------------------------------------------------------------
# Eccentricities (the paper does not constrain e):
#   planets (m < 13 MJup): Beta(0.867, 3.03) (Kipping 2013, MNRAS 434, L51);
#   brown dwarfs, stars, remnants: Moe & Di Stefano (2017, ApJS 230, 15) eq. 17-18: p(e) ∝ e^η on [0, e_max],
#   η = 0.6 − 0.7 / (log10 P[d] − 0.5) (floored at −0.9 so it stays normalisable),
#   e_max = 1 − (P / 2 d)^(−2/3) (tidal circularisation; e = 0 below 2 d). Planets share the e_max cap. e ≤ 0.97.
# ---------------------------------------------------------------------------------------------------------------
function draw_e(rng, P_days, m)
    P_days <= 2.0 && return 0.0
    emax = min(1 - (P_days / 2)^(-2 / 3), 0.97)
    if m < M_PLANET
        for _ in 1:1000
            e = rand(rng, Beta(0.867, 3.03))
            e <= emax && return e
        end
        return emax * rand(rng)
    end
    η = max(0.6 - 0.7 / (log10(P_days) - 0.5), -0.9)
    log10(P_days) <= 0.5 && (η = -0.9)
    return emax * rand(rng)^(1 / (η + 1))
end

# ---------------------------------------------------------------------------------------------------------------
# Host truth
# ---------------------------------------------------------------------------------------------------------------
"""
Hosts are DR3 sources; their parameters are one draw from a posterior on the MIST grid (the GaiaTempest production
grid) given the DR3 absolute G (σ 0.03 mag) and BP−RP (σ 0.15 mag), under priors: the host IMF (`HOST IMF` below:
GaiaTempest's `HostMassPrior`, the Kroupa 2001 IMF) on the grid's mass range, the age from a constant star-formation
history over GaiaTempest's age span (`HOST AGE AND [Fe/H]` below), [Fe/H] ~ N(−0.05, 0.22) truncated to GaiaTempest's
[Fe/H] prior support. Extinction A0 = 0.5 mag/kpc × distance
(the local bubble; ≤ 0.05 mag). White dwarfs (M_G > 3 (BP−RP) + 8.5, BP−RP < 1.6) and ultracool dwarfs (non-WD
with M_G beyond the grid's faint edge, 14.6) are classed separately (see `host_wd!`, `host_ucd!`).
"""
struct HostPrior
    lm::Vector{Float64}; fe::Vector{Float64}; la::Vector{Float64}
    MG::Vector{Float64}; BPRP::Vector{Float64}; σ2::Vector{Float64}
end

# HOST IMF. Every host's initial mass is drawn from one IMF, the prior GaiaTempest fits hosts with:
# `GT.HostMassPrior`, the Kroupa (2001) IMF (dN/dm ∝ m^-α, α = 0.3 below 0.08 M☉, 1.3 on 0.08-0.5, 2.3 above; continuous;
# GaiaTempest's `KROUPA_BREAKS`, `KROUPA_SLOPES`, `_kroupa`) from the merged alive grid's floor to 8 M☉ (`host_imf`, the
# PhotometricModel default built from the same grid). Each of the three host pools below (MIST, low-mass on the merged
# grid, white-dwarf progenitors) draws from it truncated to its mass range by inversion (`draw_host_imf`); a pool
# keeps the draws its branch allows (alive, or a white dwarf), exactly the alive / white-dwarf split of GaiaTempest's
# initial-mass coordinate (GaiaTempest docs/host-branches.md). The hosts themselves are real 100 pc DR3 sources: the
# IMF is the prior of each host's photometric posterior draw, and the sample's volume and magnitude selection acts
# through the observed parallax and photometry the draw conditions on (README, "Host masses and the selection").
"GaiaTempest's host initial-mass prior on the merged alive grid `mg` (the Kroupa 2001 IMF to 8 M☉)."
host_imf(mg) = GT.HostMassPrior(exp10(mg.log_mass[1]))

"Initial mass from the host IMF `d` truncated to [lo, hi] M☉, by inversion of its cdf (one uniform)."
function draw_host_imf(rng, d::GT.HostMassPrior, lo, hi)
    clo, chi = cdf(d, lo), cdf(d, hi)
    return quantile(d, clo + rand(rng) * (chi - clo))
end

# HOST AGE AND [Fe/H]. Every host pool draws the system's age from a constant star-formation history: uniform in linear
# age over GaiaTempest's age span `GT.AGE_SPAN_YR` (10^7-1.38·10^10 yr), the same span as the fit's age interim
# (uniform in log age) and its age prior (uniform in linear age, `GT.age_logprior`; GaiaTempest docs/host-branches.md
# §4b), so every truth age is inside the fit's support and its age distribution is the fit's published prior. For a
# white-dwarf host the age is the total age (progenitor lifetime + cooling age), as in the fit. [Fe/H] is the realistic
# N(−0.05, 0.22), truncated to the support of GaiaTempest's [Fe/H] prior (`FEH_SUPPORT`, U(−1.75, 0.5): the fit's
# interim and prior), so that each truth is inside the fit's support and the test-set scoring can reweight every
# posterior from the published prior to this distribution (`testset_logprior`) with a density, not a clamp's point mass
# (before: clamped at the grid's ends, 0.6% of draws exactly at +0.5). One uniform per draw each, by inversion.
const FEH_SUPPORT = (-1.75, 0.5)
const FEH_DIST = truncated(Normal(-0.05, 0.22), FEH_SUPPORT...)
"log10 age [yr] of a constant star-formation history over `GT.AGE_SPAN_YR` (one uniform)."
draw_log_age(rng) = log10(GT.AGE_SPAN_YR[1] + rand(rng) * (GT.AGE_SPAN_YR[2] - GT.AGE_SPAN_YR[1]))
"[Fe/H] from N(−0.05, 0.22) truncated to `FEH_SUPPORT` (one uniform, by inversion)."
draw_feh(rng) = quantile(FEH_DIST, rand(rng))
"""
    testset_logprior(log_age, feh) -> Float64

The generator's host age and [Fe/H] distribution as a log density in (log10 age [yr], [Fe/H]): what the test-set
scoring reweights GaiaTempest's published posteriors to (`GT.reweight_prior(draws, testset_logprior)`). Its age part is
GaiaTempest's age prior itself (uniform in linear age over the same span), so only [Fe/H] moves the weights.
"""
function testset_logprior(la, fe)
    lo, hi = log10.(GT.AGE_SPAN_YR)
    lo <= la <= hi || return -Inf
    return log(log(10.0) * exp10(la) / (GT.AGE_SPAN_YR[2] - GT.AGE_SPAN_YR[1])) + logpdf(FEH_DIST, fe)
end

function host_prior(grid, imf::GT.HostMassPrior; n = 400_000, rng = Xoshiro(1))
    lm = Float64[]; fe = Float64[]; la = Float64[]; MG = Float64[]; BR = Float64[]; s2 = Float64[]
    lo, hi = M_HBURN, min(exp10(grid.log_mass[end]), maximum(imf))     # MIST's mass range (below: host_prior_low)
    while length(lm) < n
        l = log10(draw_host_imf(rng, imf, lo, hi))
        f = draw_feh(rng)
        a = draw_log_age(rng)
        s = star_mags(grid, l, f, a)
        s.alive || continue
        push!(lm, l); push!(fe, f); push!(la, a); push!(MG, s.G); push!(BR, s.BP - s.RP)
        push!(s2, s.σG^2 + s.σBP^2 / 2 + s.σRP^2 / 2)
    end
    return HostPrior(lm, fe, la, MG, BR, s2)
end

is_wd(MG, bprp) = isfinite(bprp) && bprp < 1.6 && MG > 3.0 * bprp + 8.5
const UCD_MG = 14.6

# ATMO 2020 (Phillips et al. 2020) brown-dwarf cooling tracks: Teff, log g, MKO J vs (mass, age). Gaia magnitudes from
# approximate ultracool-dwarf colours: G − J = 3.6 + 0.0011 (2850 − Teff), G − RP = 1.25 + 0.0004 (2850 − Teff),
# BP − RP = 3.3 + 0.0012 (2850 − Teff) (late-M to T; Smart et al. 2017, Reylé 2018 loci, ±0.3 mag).
struct ATMO
    mass::Vector{Float64}
    age::Vector{Vector{Float64}}; teff::Vector{Vector{Float64}}; logg::Vector{Vector{Float64}}; J::Vector{Vector{Float64}}
end
function load_atmo(dir = PATHS.atmo)
    fs = filter(f -> endswith(f, "_ATMO_CEQ_vega.txt"), readdir(dir))
    ms = [parse(Float64, split(f, '_')[1]) for f in fs]
    o = sortperm(ms)
    ag = Vector{Float64}[]; te = Vector{Float64}[]; lg = Vector{Float64}[]; J = Vector{Float64}[]
    for f in fs[o]
        rows = [parse.(Float64, split(strip(l))) for l in readlines(joinpath(dir, f)) if !startswith(l, "#") && !isempty(strip(l))]
        push!(ag, [r[2] for r in rows]); push!(te, [r[3] for r in rows]); push!(lg, [r[6] for r in rows]); push!(J, [r[8] for r in rows])
    end
    return ATMO(ms[o], ag, te, lg, J)
end
_lin(x, X, Y) = x <= X[1] ? Y[1] : x >= X[end] ? Y[end] : (k = searchsortedlast(X, x); t = (x - X[k]) / (X[k+1] - X[k]); (1 - t) * Y[k] + t * Y[k+1])
function atmo_state(A::ATMO, m, age_gyr)
    m = clamp(m, A.mass[1], A.mass[end])
    k = clamp(searchsortedlast(A.mass, m), 1, length(A.mass) - 1)
    t = (m - A.mass[k]) / (A.mass[k+1] - A.mass[k])
    f(V) = (1 - t) * _lin(age_gyr, A.age[k], V[k]) + t * _lin(age_gyr, A.age[k+1], V[k+1])
    Teff, logg, MJ = f(A.teff), f(A.logg), f(A.J)
    MG = MJ + clamp(3.6 + 0.0011 * (2850 - Teff), 3.0, 7.0)
    MRP = MG - clamp(1.25 + 0.0004 * (2850 - Teff), 1.0, 2.2)
    MBP = MRP + clamp(3.3 + 0.0012 * (2850 - Teff), 3.0, 5.5)
    return (; Teff, logg, MG, MBP, MRP)
end

# Teff of a main-sequence/pre-MS star from GaiaTwin's solar-metallicity MIST sequence at its absolute G (for the
# component SEDs only; GaiaTwin puts Teff on a 200 K grid and log g on {2.5, 4.5}); giants from BP − RP.
function sed_params(MG, bprp, lm, la)
    seq = GTw.mist_sequence()
    giant = MG < 4.0 && bprp > 0.9
    if giant
        x = clamp(bprp, 0.9, 2.5)
        return (; Teff = 5040 / (0.4929 + 0.5092 * (x / 1.3) - 0.0353 * (x / 1.3)^2) - 300, logg = 2.5)
    end
    return (; Teff = GTw._interp_mono(MG, seq.MG, seq.Teff), logg = GTw._interp_mono(MG, seq.MG, seq.logg))
end

function draw_host(rng, row, grid, HP::HostPrior, atmo::ATMO)
    plx = row.parallax; dist = 1000 / plx
    A0 = 0.5e-3 * dist
    MGo = row.G + 5 * log10(plx / 100)
    bprp = row.bp_rp
    # dereddened observables (A_G ≈ 0.85 A0, E(BP−RP) ≈ 0.42 A0 for these small A0)
    MG0 = MGo - 0.85 * A0; br0 = isfinite(bprp) ? bprp - 0.42 * A0 : NaN
    if is_wd(MGo, bprp)
        m = clamp(0.62 + 0.12 * randn(rng), 0.45, 1.2)
        Teff = isfinite(bprp) ? clamp(10^(3.999 - 0.654 * bprp + 0.709 * bprp^2 - 0.316 * bprp^3), 3500.0, 1e5) : 8000.0
        return (; class = "WD", M = m, log_age = 9.0 + 1.0 * rand(rng), feh = 0.0, A0, MG = MG0, BPRP = br0, Teff, logg = 8.0,
                  lm = log10(m))
    end
    if MG0 > UCD_MG
        # ultracool host: ATMO 2020 at a drawn age; the mass whose G matches
        age = 10^(8.5 + rand(rng) * 1.6) / 1e9
        ms = range(0.01, 0.075, 200)
        mg = [atmo_state(atmo, m, age).MG for m in ms]
        m = ms[argmin(abs.(mg .- MG0))]
        s = atmo_state(atmo, m, age)
        return (; class = "UCD", M = m, log_age = log10(age * 1e9), feh = 0.0, A0, MG = MG0, BPRP = br0, Teff = s.Teff,
                  logg = s.logg, lm = log10(m))
    end
    # absolute G matched tightly (0.03 mag), BP − RP loosely (0.15 mag): the host must reproduce the
    # observed brightness; DR3 colours of some 100 pc sources sit off every isochrone (blends, reddened or spurious
    # photometry), where a joint fit would trade magnitudes for colour. The grid's own σ is not used: it is large near
    # the turn-off and would let evolved grid points win for any target
    w = similar(HP.MG)
    @inbounds for k in eachindex(w)
        χ2 = (HP.MG[k] - MG0)^2 / 0.03^2
        isfinite(br0) && (χ2 += (HP.BPRP[k] - br0)^2 / 0.15^2)
        w[k] = -0.5 * χ2
    end
    w .= exp.(w .- maximum(w))
    k = rand(rng, Categorical(w ./ sum(w)))
    ess = sum(w)^2 / sum(abs2, w)
    sp = sed_params(MG0, br0, HP.lm[k], HP.la[k])
    giant = MG0 < 4.0 && isfinite(br0) && br0 > 0.9
    return (; class = giant ? "giant" : "MS", M = 10^HP.lm[k], log_age = HP.la[k], feh = HP.fe[k], A0, MG = MG0, BPRP = br0,
              Teff = sp.Teff, logg = sp.logg, lm = HP.lm[k], ess)
end

# ---------------------------------------------------------------------------------------------------------------
# Companion physical state
# ---------------------------------------------------------------------------------------------------------------
turnoff_mass(grid, feh, la) = exp10(min(GT.alive_boundary(grid, feh, la), grid.log_mass[end]))

"""
Physical state of one body of mass m (Msun) in a system of age `la` (log yr) and [Fe/H] `fe`:
kind ∈ planet | BD | star | WD | NS | BH, luminous flag and absolute magnitudes (G, BP, RP, G_RVS) plus Teff, log g.
Stars from the MIST grid (GaiaTempest production grid), WDs from the Bédard et al. (2020) DA cooling grid at cooling
age = age − progenitor lifetime (GaiaTempest's remnant model), brown dwarfs from ATMO 2020 with approximate colours,
planets, NS and BH dark.
"""
function body_state(kind::Symbol, m, la, fe, grid, atmo; P = nothing, atm::String = "H")
    dark = (; luminous = false, MG = Inf, MBP = Inf, MRP = Inf, MRVS = Inf, Teff = NaN, logg = NaN)
    # v2 physics: below 0.15 M☉ the merged MIST + ATMO/BHAC15 grid, white dwarfs from the Montreal DA/DB sequences
    if P !== nothing && ((kind === :star && m < UCD_BLEND_MASS[2]) || kind === :BD)
        s = star_mags(P.mgrid, log10(m), fe, la)
        sp = lowmass_sed(P, m, la)
        return (; luminous = true, MG = s.G, MBP = s.BP, MRP = s.RP, MRVS = GT.grvs_from_gaia(s.G, s.RP), Teff = sp.Teff, logg = sp.logg)
    elseif P !== nothing && kind === :WD
        mi, _ = GT._ifmr_inv(m)
        tc = 10^la - 10^min(GT._lifetime_logage(grid, fe, mi), la - 1e-6)
        w = wd_state(P.wd, atm, m, max(log10(tc), WD_LOG_TCOOL_MIN))
        return (; luminous = true, MG = w.G, MBP = w.BP, MRP = w.RP, MRVS = GT.grvs_from_gaia(w.G, w.RP), Teff = w.Teff, logg = w.logg)
    end
    if kind === :star
        s = star_mags(grid, log10(m), fe, la)
        s.alive || error("body_state: a $(m) Msun star is not alive at log age $la")
        sp = sed_params(s.G, s.BP - s.RP, log10(m), la)
        return (; luminous = true, MG = s.G, MBP = s.BP, MRP = s.RP, MRVS = GT.grvs_from_gaia(s.G, s.RP), Teff = sp.Teff, logg = sp.logg)
    elseif kind === :BD
        s = atmo_state(atmo, m, 10^la / 1e9)
        return (; luminous = true, MG = s.MG, MBP = s.MBP, MRP = s.MRP, MRVS = GT.grvs_from_gaia(s.MG, s.MRP), Teff = s.Teff, logg = s.logg)
    elseif kind === :WD
        mi, _ = GT._ifmr_inv(m)
        tc = 10^la - 10^min(GT._lifetime_logage(grid, fe, mi), la - 1e-6)
        G, BP, RP = GT.wd_abs_mags(GT.WD_GRID, m, log10(tc))
        Teff = clamp(10^(3.999 - 0.654 * (BP - RP) + 0.709 * (BP - RP)^2 - 0.316 * (BP - RP)^3), 3500.0, 1e5)
        return (; luminous = true, MG = G, MBP = BP, MRP = RP, MRVS = GT.grvs_from_gaia(G, RP), Teff, logg = 8.0)
    end
    return dark
end

kind_of_mass(m) = m < M_PLANET ? :planet : m < M_HBURN ? :BD : :star

# ---------------------------------------------------------------------------------------------------------------
# Systems
#
# Each population companion is a slot k = 1..N (iid cells). Slots are ordered by period and placed in a Jacobi
# hierarchy: slot k orbits the barycentre of the host and slots < k (the paper: "wider orbits orbit the enclosed
# mass"), with Kepler's law on that enclosed mass. Hierarchical sub-systems the population model does not contain:
#   * a stellar companion with P > 100 yr is itself a close binary with probability P_SUB = 0.15 (subsystems in
#     secondaries of wide pairs, Tokovinin 2014, AJ 147, 87; Raghavan et al. 2010 2+1 and 2+2 fractions), its inner
#     period log-normal (Raghavan: μ = 5.03, σ = 2.28 in log10 P[d]) truncated to P_in < P_out/20, inner q uniform on
#     [0.1, 1] (the slot's mass is the pair's total);
#   * remnants: a slot becomes a WD, NS or BH with GaiaTempest's per-slot branch weights at the host's turn-off
#     (Kroupa IMF over progenitors above the turn-off × survival S_WD 0.45, S_NS 0.02, S_BH 0.3, calibrated on the
#     local WD-companion rate; docs/remnant-branches.md), its mass from that branch's prior.
# Dynamical stability: every adjacent pair of orbits must satisfy Mardling & Aarseth (2001)
# a_out (1 − e_out) / a_in > 2.8 (1 + m_out/M_in)^(2/5) (1 + e_out)^(2/5) (1 − e_out)^(−1/5); an unstable draw is
# redrawn (cells, masses, eccentricities) keeping N, so ψ is preserved. Counts of redraws are recorded.
# ---------------------------------------------------------------------------------------------------------------
const P_SUB = 0.15
const P_SUB_MIN_YR = 100.0

struct Comp
    slot::Int; sub::Int            # sub = 0: the slot itself; 1, 2: the components of a slot that is a binary
    kind::Symbol; m::Float64
    P_days::Float64; e::Float64; inc::Float64; ω::Float64; Ω::Float64; tp::Float64
    cell_i::Int; cell_j::Int
end

ma_stable(a_in, a_out, e_out, m_out, M_in) =
    a_out * (1 - e_out) / a_in > 2.8 * (1 + m_out / M_in)^(2 / 5) * (1 + e_out)^(2 / 5) * (1 - e_out)^(-1 / 5)

function draw_orient(rng)
    (; inc = acos(2 * rand(rng) - 1), ω = 2π * rand(rng), Ω = 2π * rand(rng))
end
# periastron time from a uniform mean anomaly at the reference epoch
draw_tp(rng, P_days) = REF_EPOCH_MJD - rand(rng) * P_days

"""
    draw_system(rng, host, bins, grid; rmod) -> (; comps, bin, t_interp, draw, n_redraw)

The companions of one host (a vector of `Comp`, slots ordered by period; sub = 1, 2 for the inner pair of a slot that
is a binary, whose (P, e, angles) are the inner orbit's while the slot's row (sub = 0) holds the outer orbit).
"""
function draw_system(rng, host, bins, grid; rmod = GT.RemnantModel())
    M = host.M
    bi, t = pick_bin(rng, bins[1:end-1], M)
    b = bins[bi]; pool = bins[end]
    d = rand(rng, 1:size(b.pi, 2)); dp = rand(rng, 1:size(pool.pi, 2))
    λ, En = cell_rates(b, d, pool, dp, M)
    Λ = sum(λ)
    # multiplicity: N ~ the bin's ψ, each slot kept with probability min(1, Λ/E_n); if the regularised total exceeds
    # E_n the excess is added as Poisson(Λ − E_n) further slots
    ψ = b.psi[:, d]
    N0 = rand(rng, Categorical(ψ ./ sum(ψ))) - 1
    N = Λ <= En ? count(_ -> rand(rng) < Λ / En, 1:N0) : N0 + rand(rng, Poisson(Λ - En))
    MTO = host.class in ("WD", "UCD") ? Inf : turnoff_mass(grid, host.feh, host.log_age)
    wr = isfinite(MTO) ? GT.remnant_weights(rmod, MTO) : (; WD = 0.0, NS = 0.0, BH = 0.0)
    nred = 0
    for attempt in 1:1000
        cat = Categorical(vec(λ) ./ Λ)
        slots = NamedTuple[]
        for _ in 1:N
            i, j = Tuple(CartesianIndices((10, NQ_USED))[rand(rng, cat)])
            P = 10^cell_logP(rng, i) * DAY_YR; q = 10^cell_logq(rng, j); m = q * M
            # low-mass thinning of stellar companions (see LOWMASS_SLOPE)
            if M < bins[1].mass && q >= 0.1 && rand(rng) > (M / bins[1].mass)^LOWMASS_SLOPE
                continue
            end
            kind = kind_of_mass(m)
            u = rand(rng)
            if u < wr.WD
                kind = :WD; m = GT.remnant_mass_rand(rng, rmod, :WD, MTO)
            elseif u < wr.WD + wr.NS
                kind = :NS; m = GT.remnant_mass_rand(rng, rmod, :NS, MTO)
            elseif u < wr.WD + wr.NS + wr.BH
                kind = :BH; m = GT.remnant_mass_rand(rng, rmod, :BH, MTO)
            end
            # a host that is a WD or an ultracool dwarf: its companions must not be brighter stars than itself in an
            # unresolved pair; handled by the labelling check in make_truth (rejection)
            push!(slots, (; i, j, P, m, kind))
        end
        sort!(slots; by = s -> s.P)
        comps = Comp[]; ok = true
        Min = M; a_prev = 0.0; e_prev = 0.0
        for (k, s) in enumerate(slots)
            e = draw_e(rng, s.P, s.m)
            o = draw_orient(rng)
            a = cbrt((s.P / DAY_YR)^2 * (Min + s.m))
            if k > 1 && !ma_stable(a_prev, a, e, s.m, Min)
                ok = false; break
            end
            push!(comps, Comp(k, 0, s.kind, s.m, s.P, e, o.inc, o.ω, o.Ω, draw_tp(rng, s.P), s.i, s.j))
            # sub-binary
            if s.kind === :star && s.P / DAY_YR > P_SUB_MIN_YR && rand(rng) < P_SUB
                lPmax = log10(s.P / 20)
                lP = 0.0
                for _ in 1:1000
                    lP = 5.03 + 2.28 * randn(rng)
                    0.0 <= lP <= lPmax && break
                end
                lP = clamp(lP, 0.0, lPmax)
                qin = 0.1 + 0.9 * rand(rng)
                m1 = s.m / (1 + qin); m2 = s.m - m1
                ein = draw_e(rng, 10^lP, m2)
                ain = cbrt((10^lP / DAY_YR)^2 * s.m)
                if !ma_stable(ain, a, e, Min, s.m)
                    ok = false; break
                end
                oi = draw_orient(rng)
                tpi = draw_tp(rng, 10^lP)
                push!(comps, Comp(k, 1, kind_of_mass(m1), m1, 10^lP, ein, oi.inc, oi.ω, oi.Ω, tpi, s.i, s.j))
                push!(comps, Comp(k, 2, kind_of_mass(m2), m2, 10^lP, ein, oi.inc, oi.ω, oi.Ω, tpi, s.i, s.j))
            end
            Min += s.m; a_prev = a; e_prev = e
        end
        ok && return (; comps, bin = b.name, t_interp = t, draw = d, pool_draw = dp, N, Lambda = Λ, En, n_redraw = nred)
        nred += 1
    end
    error("draw_system: no stable system in 1000 attempts (host mass $M, N = $N)")
end

"""
    build_system(host, comps, plx) -> PlanetOrbits System with bodies :A (host) and :c<slot>[a|b]

Jacobi hierarchy: slot k orbits (A, all bodies of slots < k); a binary slot is two bodies orbiting each other (inner
orbit) whose barycentre orbits the inner mass (set exterior, PlanetOrbits' 2+2 spelling).
"""
function build_system(host, comps::Vector{Comp}, plx)
    A = PO.Body(mass = host.M, name = :A)
    bodies = Any[A]; orbits = Any[]; inner = Any[A]
    for k in sort(unique(c.slot for c in comps))
        cs = filter(c -> c.slot == k, comps)
        outer = only(filter(c -> c.sub == 0, cs))
        if length(cs) == 1
            B = PO.Body(mass = outer.m, name = Symbol("c$(k)"))
            push!(bodies, B)
            push!(orbits, PO.Orbit(B, about = Tuple(inner); P = outer.P_days, e = outer.e, i = outer.inc, ω = outer.ω, Ω = outer.Ω, tp = outer.tp))
            push!(inner, B)
        else
            c1 = only(filter(c -> c.sub == 1, cs)); c2 = only(filter(c -> c.sub == 2, cs))
            B1 = PO.Body(mass = c1.m, name = Symbol("c$(k)a")); B2 = PO.Body(mass = c2.m, name = Symbol("c$(k)b"))
            push!(bodies, B1, B2)
            push!(orbits, PO.Orbit(B2, about = B1; P = c1.P_days, e = c1.e, i = c1.inc, ω = c1.ω, Ω = c1.Ω, tp = c1.tp))
            push!(orbits, PO.Orbit((B1, B2), about = Tuple(inner); P = outer.P_days, e = outer.e, i = outer.inc, ω = outer.ω, Ω = outer.Ω, tp = outer.tp))
            push!(inner, B1, B2)
        end
    end
    return PO.System(Tuple(bodies), Tuple(orbits); plx = plx)
end
body_name(c::Comp) = c.sub == 0 ? Symbol("c$(c.slot)") : Symbol("c$(c.slot)$(c.sub == 1 ? 'a' : 'b')")

# =================================================================================================================
# v2 physics (2026-11-27): ultracool dwarfs, the lowest-mass stars and white dwarfs from the published grids that
# GaiaTempest's host and companion models use (GaiaTempest branch wd-ucd; $GAIATWIN_PROJECT/dr4/grids/):
#   * the alive grid below MIST: ATMO 2020 tracks with CBPD 2023 Gaia photometry (Phillips et al. 2020; Chabrier et al.
#     2023) below 2000 K and BHAC15 Gaia isochrones (Baraffe et al. 2015) for 0.08-0.2 M☉ and hotter substellar
#     objects (data/ucd_grid.csv), blended into MIST over 0.10-0.15 M☉ with a C¹ smoothstep in log mass at MIST's mass
#     nodes, exactly as GaiaTempest's `load_isochrone_grid` (wd-ucd) merges them; MIST unchanged above 0.15 M☉;
#   * SED parameters (Teff, log g) of those objects from the same models: ATMO tracks below 0.075 M☉, BHAC15 isochrones
#     from 0.075 to 0.15 M☉ (above, as v1: GaiaTwin's MIST sequence at the absolute G);
#   * white dwarfs: the Montreal constant-mass cooling sequences (Bédard et al. 2020; data/wd_grid.csv), thick-H (DA)
#     and pure-He (DB/DC) envelopes, read at the cooling age (linear between rows, past the coolest model fading at the
#     Mestel rate, 3.5 mag per dex, as GaiaTempest), linear in mass between sequences; the Cummings et al. (2018) IFMR
#     and the progenitor lifetimes of the isochrone grid (GaiaTempest's remnant model). Envelope: DA with GaiaTempest's
#     prior probability P(DA | mass, cooling age) (`wd_envelope`: GaiaTempest's `wd_atm_probs`, the observed spectral
#     evolution of the helium-atmosphere fraction with Teff), else He.
# =================================================================================================================
const UCD_BLEND_MASS = (0.10, 0.15)
const WD_LOG_TCOOL_MIN = 5.4
const HOST_LOW_REDRAW = 0.2              # v1 MS hosts drawn below this mass (M☉) are redrawn on the merged grid

function _mist_weight(lm)
    s = (lm - log10(UCD_BLEND_MASS[1])) / (log10(UCD_BLEND_MASS[2]) - log10(UCD_BLEND_MASS[1]))
    s <= 0 && return 0.0
    s >= 1 && return 1.0
    return s^2 * (3 - 2s)
end

"""
    merged_grid(g) -> g

The alive grid below and through the MIST/ultracool blend. GaiaTempest's `load_isochrone_grid` returns MIST already
extended by its ultracool table (`data/ucd_grid.csv`: ATMO 2020 + CBPD 2023 below 2000 K, BHAC15 for 0.08-0.2 M☉) and
blended over `UCD_BLEND_MASS` (its `_mist_weight`, the same C¹ smoothstep as `_mist_weight` here), so the test set
uses that grid itself, `g`, for every host pool and body: one grid, one blend, one set of interpolation errors with
the fit. (The v2 build merged a MIST-only `IsochroneGrid` with a copy of the ultracool table here; GaiaTempest's grid
type no longer has the Hipparcos fields that merge needed.) Checks that `g` is the merged grid.
"""
function merged_grid(g)
    g.log_mass[1] < log10(M_HBURN) - 1e-9 ||
        error("merged_grid: the grid starts at $(exp10(g.log_mass[1])) M☉, not below MIST: not GaiaTempest's merged grid")
    lm = log10(UCD_BLEND_MASS[1])
    w = _mist_weight(lm + 0.5 * (log10(UCD_BLEND_MASS[2]) - lm))
    w == GT._mist_weight(lm + 0.5 * (log10(UCD_BLEND_MASS[2]) - lm)) || error("merged_grid: blend weights differ from GaiaTempest's")
    return g
end

"BHAC15 Gaia isochrones: per age (log yr) the rows (M, Teff, log g)."
function load_bhac15(path = joinpath(PATHS.grids, "bhac15", "BHAC15_iso.GAIA"))
    iso = Tuple{Float64,Vector{NTuple{3,Float64}}}[]
    for ln in eachline(path)
        if occursin("t (Gyr)", ln)
            push!(iso, (log10(parse(Float64, strip(split(ln, "=")[2])) * 1e9), NTuple{3,Float64}[]))
        elseif occursin(r"^\s*[0-9]", ln) && !isempty(iso)
            p = parse.(Float64, split(strip(ln)))
            push!(iso[end][2], (p[1], p[2], p[4]))
        end
    end
    return iso
end
function _bhac_row(rows, lm)
    lms = [log10(r[1]) for r in rows]
    (lms[1] - 1e-9 <= lm <= lms[end] + 1e-9) || return nothing
    j = clamp(searchsortedlast(lms, lm), 1, length(lms) - 1); t = (lm - lms[j]) / (lms[j+1] - lms[j])
    return ((1 - t) * rows[j][2] + t * rows[j+1][2], (1 - t) * rows[j][3] + t * rows[j+1][3])
end
"BHAC15 (Teff, log g) at (log mass, log age), linear in log mass then log age (held past the last isochrone); nothing outside."
function bhac15_state(iso, lm, la)
    las = [i[1] for i in iso]
    la = clamp(la, las[1], las[end])
    j = clamp(searchsortedlast(las, la), 1, length(las) - 1)
    a, b = _bhac_row(iso[j][2], lm), _bhac_row(iso[j+1][2], lm)
    (a === nothing || b === nothing) && return nothing
    t = (la - las[j]) / (las[j+1] - las[j])
    return (; Teff = (1 - t) * a[1] + t * b[1], logg = (1 - t) * a[2] + t * b[2])
end

"""
    wd_envelope(u, m, ltc) -> "H" | "He"

The envelope of a white dwarf of mass `m` [M☉] at log10 cooling age `ltc` from one uniform `u`: hydrogen (DA) when
u < P(DA | m, t_cool), GaiaTempest's prior of the host atmosphere label (`GaiaTempest.wd_atm_probs`, the fraction of
helium atmospheres against Teff of Bédard et al. 2020 and Kilic et al. 2025, at the temperature each label would
have), so the test set and the fit share one function. Cooling ages younger than the model's hot end are read there.
"""
wd_envelope(u::Real, m::Real, ltc::Real) =
    u < GT.wd_atm_probs(GT.WD_GRID, Float64(m), max(Float64(ltc), WD_LOG_TCOOL_MIN))[1] ? "H" : "He"

"Montreal cooling sequences per envelope ('H', 'He') and mass: (log t_cool, G, BP, RP, Teff, log g) rows."
struct WDSeqs
    mass::Vector{Float64}
    rows::Dict{String,Vector{Matrix{Float64}}}
end
function load_wd_seqs(path = PATHS.wd_csv)
    L = [l for l in readlines(path) if !startswith(l, "#") && !startswith(l, "atm")]
    d = Dict{Tuple{String,Float64},Vector{Vector{Float64}}}()
    for l in L
        p = split(l, ','); push!(get!(d, (String(p[1]), parse(Float64, p[2])), Vector{Float64}[]), parse.(Float64, p[3:8]))
    end
    ms = sort(unique(k[2] for k in keys(d)))
    rows = Dict(a => [permutedims(reduce(hcat, sort(d[(a, m)]; by = r -> r[1]))) for m in ms] for a in ("H", "He"))
    return WDSeqs(ms, rows)
end
function _wd_seq(R::Matrix{Float64}, x)
    n = size(R, 1)
    if x >= R[n, 1]                      # past the coolest model: Mestel fading, Teff -0.35 dex per dex, log g held
        dx = x - R[n, 1]
        return (R[n, 2] + 3.5dx, R[n, 3] + 3.5dx, R[n, 4] + 3.5dx, R[n, 5] * 10^(-0.35dx), R[n, 6])
    end
    j = clamp(searchsortedlast(view(R, :, 1), x), 1, n - 1); t = (x - R[j, 1]) / (R[j+1, 1] - R[j, 1])
    return ntuple(c -> (1 - t) * R[j, c+1] + t * R[j+1, c+1], 5)
end
"(G, BP, RP, Teff, log g) of a white dwarf of mass m and envelope `atm` at log10 cooling age `ltc`."
function wd_state(W::WDSeqs, atm::String, m, ltc)
    ms = W.mass; n = length(ms)
    j = m >= ms[n] ? n - 1 : clamp(searchsortedlast(ms, m), 1, n - 1); t = (m - ms[j]) / (ms[j+1] - ms[j])
    a = _wd_seq(W.rows[atm][j], ltc); b = _wd_seq(W.rows[atm][j+1], ltc)
    v = ntuple(c -> (1 - t) * a[c] + t * b[c], 5)
    return (; G = v[1], BP = v[2], RP = v[3], Teff = v[4], logg = v[5])
end

struct Physics
    grid::Any; mgrid::Any; atmo::ATMO; bhac::Any; wd::WDSeqs
    lowHP::HostPrior; wdHP::NamedTuple
    imf::GT.HostMassPrior                # the host IMF (`host_imf`), shared by every host pool
end

"SED parameters of a star or brown dwarf below 0.15 M☉: ATMO tracks below 0.075 M☉, BHAC15 above (v2)."
function lowmass_sed(P::Physics, m, la)
    if m >= 0.075
        s = bhac15_state(P.bhac, log10(m), la)
        s === nothing || return s
    end
    a = atmo_state(P.atmo, min(m, 0.075), 10^la / 1e9)
    return (; Teff = a.Teff, logg = a.logg)
end

"Low-mass host prior on the merged grid: the host IMF (`host_imf`, Kroupa 2001) over 0.01-0.6 M☉, the age and
[Fe/H] of `HOST AGE AND [Fe/H]` (`draw_log_age`, `draw_feh`): the v1 host prior extended below MIST."
function host_prior_low(mg, imf::GT.HostMassPrior; n = 200_000, rng = Xoshiro(3))
    lm = Float64[]; fe = Float64[]; la = Float64[]; MG = Float64[]; BR = Float64[]; s2 = Float64[]
    while length(lm) < n
        l = log10(draw_host_imf(rng, imf, 0.01, 0.6))
        f = draw_feh(rng)
        a = draw_log_age(rng)
        s = star_mags(mg, l, f, a)
        s.alive || continue
        push!(lm, l); push!(fe, f); push!(la, a); push!(MG, s.G); push!(BR, s.BP - s.RP); push!(s2, 0.0)
    end
    return HostPrior(lm, fe, la, MG, BR, s2)
end

"White-dwarf host prior: progenitor mass from the host IMF (`host_imf`, Kroupa 2001) over the WD range [0.83, 8] M☉, the
total age and [Fe/H] of `HOST AGE AND [Fe/H]` (`draw_log_age`, `draw_feh`); the WD exists when the progenitor's lifetime is shorter than the age (cooling
age ≥ 10^5.4 yr); its mass from the Cummings et al. (2018) IFMR; envelope from `wd_envelope` (GaiaTempest's P(DA | mass,
cooling age)), its uniform drawn where the fixed-fraction draw was, so the stream is unchanged."
function host_prior_wd(grid, W::WDSeqs, imf::GT.HostMassPrior; n = 200_000, rng = Xoshiro(4))
    mi = Float64[]; mf = Float64[]; la = Float64[]; fe = Float64[]; ltc = Float64[]; atm = String[]
    MG = Float64[]; BR = Float64[]; Te = Float64[]; lg = Float64[]
    while length(mi) < n
        m = draw_host_imf(rng, imf, 0.83, 8.0)
        f = draw_feh(rng)
        a = draw_log_age(rng)
        u_atm = rand(rng)
        lt = GT._lifetime_logage(grid, f, m)
        lt < a || continue
        tc = log10(10^a - 10^lt)
        tc >= WD_LOG_TCOOL_MIN || continue
        m_f = GT.ifmr_cummings18(m)
        at = wd_envelope(u_atm, m_f, tc)
        s = wd_state(W, at, m_f, tc)
        push!(mi, m); mf = push!(mf, m_f); push!(la, a); push!(fe, f); push!(ltc, tc); push!(atm, at)
        push!(MG, s.G); push!(BR, s.BP - s.RP); push!(Te, s.Teff); push!(lg, s.logg)
    end
    return (; mi, mf, la, fe, ltc, atm, MG, BR, Teff = Te, logg = lg)
end

function load_physics(grid, atmo)
    mg = merged_grid(grid)
    W = load_wd_seqs()
    imf = host_imf(mg)
    return Physics(grid, mg, atmo, load_bhac15(), W, host_prior_low(mg, imf), host_prior_wd(grid, W, imf), imf)
end

"Draw from prior samples weighted by the observed absolute G (σ σG) and BP − RP (σ σC) on stream `rng`."
function _post_draw(rng, MG, BR, MG0, br0, σG, σC)
    w = [-0.5 * ((MG[k] - MG0)^2 / σG^2 + (isfinite(br0) ? (BR[k] - br0)^2 / σC^2 : 0.0)) for k in eachindex(MG)]
    w .= exp.(w .- maximum(w))
    k = rand(rng, Categorical(w ./ sum(w)))
    return k, sum(w)^2 / sum(abs2, w)
end

"""
v2 host draw: v1's draw (consuming v1's random numbers, so the system draws that follow keep their streams), then
white-dwarf hosts redrawn from the physical WD prior (IMF + age + IFMR + envelope; `host_prior_wd`) given the observed
absolute G (σ 0.05) and BP − RP (σ 0.10) on stream [seed, star_id, 12], and ultracool hosts and v1 main-sequence hosts
below HOST_LOW_REDRAW from the low-mass prior on the merged grid (`host_prior_low`) given G (σ 0.03) and BP − RP
(σ 0.15; 0.5 beyond M_G 14.6, where DR3's BP of these red, faint sources is unreliable) on stream [seed, star_id, 11].
Every other host is v1's draw, unchanged.
"""
function draw_host_v2(rng, row, grid, HP, atmo, P::Physics, seed, sid)
    h = draw_host(rng, row, grid, HP, atmo)
    if h.class == "WD"
        W = P.wdHP
        k, ess = _post_draw(Xoshiro(UInt64[seed, sid, 12]), W.MG, W.BR, h.MG, h.BPRP, 0.05, 0.10)
        return (; class = "WD", M = W.mf[k], log_age = W.la[k], feh = W.fe[k], A0 = h.A0, MG = h.MG, BPRP = h.BPRP,
                  Teff = W.Teff[k], logg = W.logg[k], lm = log10(W.mf[k]), ess, wd_atm = W.atm[k], log_tcool = W.ltc[k],
                  mass_init = W.mi[k], redrawn = true)
    elseif h.class == "UCD" || (h.class == "MS" && h.M < HOST_LOW_REDRAW)
        L = P.lowHP
        k, ess = _post_draw(Xoshiro(UInt64[seed, sid, 11]), L.MG, L.BPRP, h.MG, h.BPRP, 0.03, h.MG > UCD_MG ? 0.5 : 0.15)
        m = 10^L.lm[k]
        sp = m < UCD_BLEND_MASS[2] ? lowmass_sed(P, m, L.la[k]) : sed_params(h.MG, h.BPRP, L.lm[k], L.la[k])
        return (; class = m < M_HBURN ? "UCD" : "MS", M = m, log_age = L.la[k], feh = L.fe[k], A0 = h.A0, MG = h.MG,
                  BPRP = h.BPRP, Teff = sp.Teff, logg = sp.logg, lm = L.lm[k], ess, wd_atm = "", log_tcool = NaN,
                  mass_init = m, redrawn = true)
    end
    return merge(h, (; wd_atm = "", log_tcool = NaN, mass_init = h.M, redrawn = false,
                     ess = hasproperty(h, :ess) ? h.ess : NaN))
end
