# H1: 2ψ harmonic of the per-CCD G flux against DR3 `ipd_gof_harmonic_amplitude`.
# In (E)DR3 that column was computed from the IPD G flux, not from the IPD goodness of fit (DR3 known issues), so it is read here as the amplitude sqrt(c2² + s2²) of ln F = c0 + c2 cos 2ψ + s2 sin 2ψ over the AF
# observations. Isolated stars give the floor (uncalibrated IPD fluxes, few transits); it is added in quadrature.
#   GT_ROOT=<repo> GAIATWIN_DATA=... julia --project=scripts scripts/rung2/flux_harmonic.jl <out.csv> [default|ref|nohalo|halo10]
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
function harmonic(F, psi)                       # F: CCD × transit (or vector per transit); psi per transit
    y = Float64[]; c = Float64[]; s = Float64[]
    for t in axes(F, 2), k in axes(F, 1)
        f = F[k, t]; (isfinite(f) && f > 0) || continue
        push!(y, log(f)); push!(c, cos(2psi[t])); push!(s, sin(2psi[t]))
    end
    length(y) < 20 && return NaN
    A = hcat(ones(length(y)), c, s); b = A \ y
    return hypot(b[2], b[3])
end
tag = get(ARGS, 2, "default")
m = tag == "default" ? rung2_wfe() : tag == "ref" ? rung2_ref() : tag == "nohalo" ? rung2_wfe(halo = 0.0) : tag == "halo10" ? rung2_wfe(halo = 0.10) : error(tag)
t = Arrow.Table(joinpath(DATA, "ipd_sample.arrow")); ph = Arrow.Table(joinpath(DATA, "phot_dr3.arrow"))
phi = Dict(ph.gaia_source_id[k] => k for k in eachindex(ph.gaia_source_id))
n = length(t.kind); obs = fill(NaN, n); mod_ = fill(NaN, n)
for i in 1:n
    k = get(phi, t.gaia_source_id[i], 0); k == 0 && continue
    obs[i] = coalesce(ph.ipd_gof_harmonic_amplitude[k], NaN)
end
for i in 1:n
    isfinite(obs[i]) || continue
    tr = get(SCAN_ASTRO, t.gaia_source_id[i], nothing)
    (tr === nothing || length(tr) < 8) && continue
    seed = t.gaia_source_id[i] % 2^31
    if t.kind[i] == "isolated"
        _, _, gf = GTr.ccd_observations(m.ipd, m.optics, m.detector, m.windows, t.G[i], 30.0, zeros(length(tr)), zeros(length(tr)); seed, return_flux = true)
    else
        (ismissing(t.dG_mist[i]) || !isfinite(t.dG_mist[i])) && continue
        dE, dN = offsets(t, i, tr)
        gf = simulate(m, tr, PairScene(t.G[i], t.dG_mist[i], dE, dN); seed).ccd_g_flux
    end
    mod_[i] = harmonic(gf, tr.psi)
    i % 500 == 0 && (println(i, " / ", n); flush(stdout))
end
open(ARGS[1], "w") do io
    println(io, "gaia_source_id,kind,G,dG,rho,obs,model")
    for i in 1:n
        isfinite(mod_[i]) && println(io, join((t.gaia_source_id[i], t.kind[i], t.G[i], coalesce(t.dG_mist[i], NaN), t.rho[i], obs[i], mod_[i]), ','))
    end
end
println("done")
