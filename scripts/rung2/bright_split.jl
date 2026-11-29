# Per-star model values of R1 (multi-peak %) and R2 (astrometric excess) for a split by primary magnitude.
# The scorecard pools all G; this writes one row per star so bright (G < 6, saturated) pairs can be scored apart.
#   GT_ROOT=<repo> GAIATWIN_DATA=... julia --project=scripts scripts/rung2/bright_split.jl <out prefix>
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
ps = per_star(rung2_wfe()); t, u = ps.t, ps.u
open(ARGS[1] * "_r1.csv", "w") do io
    println(io, "gaia_source_id,kind,G,dG,rho,dr3_mp,model_mp")
    for i in eachindex(t.kind)
        isnan(ps.mp[i]) || println(io, join((t.gaia_source_id[i], t.kind[i], t.G[i], coalesce(ps.lab[i], NaN), coalesce(t.rho[i], NaN), t.ipd_frac_multi_peak[i], ps.mp[i]), ','))
    end
end
open(ARGS[1] * "_r2.csv", "w") do io
    println(io, "gaia_source_id,kind,G,dG,rho,dr3_excess,model_excess,model_fbad,dr3_ngood,dr3_matched")
    for i in eachindex(u.kind)
        isnan(ps.ex[i]) || println(io, join((u.gaia_source_id[i], u.kind[i], u.G[i], coalesce(ps.labu[i], NaN), coalesce(u.rho[i], NaN), u.ueva_obs[i] - u.mu_single[i], ps.ex[i], ps.fbad[i],
                                             u.astrometric_n_good_obs_al_dr3[i], u.astrometric_matched_transits_dr3[i]), ','))
    end
end
println("done")
