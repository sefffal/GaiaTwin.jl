# On-board targets (R3: Paper II sep50; R5: N14 per-transit survival) for a model.
#   GT_ROOT=<repo> GAIATWIN_DATA=... julia --project=scripts scripts/rung2/onboard_wfe.jl [ref] [wfe] [wfe_sm]
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
model(tag) = tag == "ref" ? rung2_ref() : tag == "wfe_sep" ? rung2_wfe(sm_mode = :separable) :
             startswith(tag, "gslope_") ? (m0 = rung2_wfe(); v = m0.onboard; GTr.with(m0; onboard = GTr.VetoOnboard(inner = v.inner, c = v.c, a = v.a, w = v.w, floor = v.floor,
                                                  g_slope = parse(Float64, split(tag, '_')[2]), g_ref = length(split(tag, '_')) > 2 ? parse(Float64, split(tag, '_')[3]) : 8.0))) :
             startswith(tag, "halo_") ? rung2_wfe(halo = parse(Float64, tag[6:end])) : rung2_wfe()
for tag in (isempty(ARGS) ? ["ref", "wfe"] : ARGS)
    t0 = time(); m = model(tag)
    r3 = score_r3(m); t3 = time() - t0
    r5 = score_r5(m)
    println(tag, ": R3 regime ", counts(r3, "R3|regime"), "  R3 large dG ", counts(r3, "R3|largedG"), "  R5 ", counts(r5, "R5|"),
            "  (R3 ", round(t3 / 60; digits = 1), " min, total ", round((time() - t0) / 60; digits = 1), " min)")
    for r in r3
        println("   ", r.key, "  model ", round(r.model; digits = 2), "  DR3 ", round(r.dr3; digits = 2))
    end
    flush(stdout)
end
println("done")
