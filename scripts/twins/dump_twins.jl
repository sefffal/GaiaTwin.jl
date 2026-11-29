# Per-star DR3 and model (rung2_ref) UEVA excess for ORB6 near-equal pairs, for
# the hierarchical-triple split (scripts/twins/triples.py).
#   GT_ROOT=<repo> GAIATWIN_DATA=... julia --project=scripts scripts/twins/dump_twins.jl
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])

u = Arrow.Table(joinpath(DATA, "ueva_sample.arrow"))
m = rung2_ref()
sel = [i for i in eachindex(u.kind) if u.kind[i] == "orb6" && u.dG[i] < 1.0 && u.rho[i] < 0.5 &&
       haskey(SCAN_ASTRO, u.gaia_source_id[i])]
ex = fill(NaN, length(sel))
@threads for k in eachindex(sel)
    i = sel[k]; tr = SCAN_ASTRO[u.gaia_source_id[i]]
    length(tr) < 8 && continue
    qm = coalesce(u.q_mist[i], NaN); q = isfinite(qm) ? qm : mlr_q(u.dG_mist[i])
    dE, dN = offsets(u, i, tr)
    sim = simulate(m, tr, PairScene(u.G[i], u.dG_mist[i], dE, dN; beta_m = q / (1 + q)); seed = u.gaia_source_id[i] % 2^31)
    a = aggregate(m, tr, sim; N = u.astrometric_n_good_obs_al_dr3[i], NF = u.astrometric_matched_transits_dr3[i],
                  noise = (u.sig_AL[i], u.sig_att_radec[i], u.sig_cal[i]), G = u.G[i], seed = 3)
    ex[k] = a.ueva_excess
end
open(joinpath(DATA, "twins_model_excess.csv"), "w") do io
    println(io, "gaia_source_id,rho,dG_orb6,dG_mist,G,obs_excess,model_excess")
    for (k, i) in enumerate(sel)
        println(io, join((u.gaia_source_id[i], u.rho[i], u.dG[i], u.dG_mist[i], u.G[i], u.ueva_obs[i] - u.mu_single[i], ex[k]), ','))
    end
end
println("wrote $(length(sel)) pairs")
