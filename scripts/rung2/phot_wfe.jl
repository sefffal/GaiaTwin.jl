# P1 (per-CCD G scatter of pairs against DR3) for rung2_ref and the rung-2 model.
#   GT_ROOT=<repo> GAIATWIN_DATA=... julia --project=scripts scripts/rung2/phot_wfe.jl [ref] [wfe]
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
ph = read(joinpath(R, "phot_scores.jl"), String)
include_string(Main, ph[1:findfirst("\nif isfile(PHF)", ph).start])
# "c_<sigma_ac>_<kappa>_<eta>": a candidate of the joint refit (gate-scaled AC smear on)
cand(tag) = (v = parse.(Float64, split(tag, '_')[2:4]); rung2_wfe(sigma_ac = v[1], ac_rate = startswith(tag, "d_") ? 0.0 : 765.0, kappa = v[2], eta = v[3]))   # "d_…": no gate-scaled AC smear
# "w_<core sigma_ac>_<wing fraction>_<wing sigma>_<kappa>_<eta>": AC core + wing profile
wingm(tag) = (v = parse.(Float64, split(tag, '_')[2:6]); rung2_wfe(sigma_ac = v[1], ac_wing_frac = v[2], ac_wing_sigma = v[3], kappa = v[4], eta = v[5]))
for tag in (isempty(ARGS) ? ["wfe", "ref"] : ARGS)
    t0 = time()
    nomask(m) = GTr.with(m; ipd = GTr.WatershedIPD(; Dict{Symbol,Any}(f => getfield(m.ipd, f) for f in fieldnames(typeof(m.ipd)))..., mask = false))
    rows = score_phot(tag == "default" ? rung2_wfe() : tag == "halo5" ? rung2_wfe(halo = 0.05) : tag == "wc" ? rung2_wfe(centring = GTr.OnboardCentring()) : startswith(tag, "w_") ? wingm(tag) : (startswith(tag, "c_") || startswith(tag, "d_")) ? cand(tag) : tag == "ref" ? rung2_ref() : tag == "wfe_nomask" ? nomask(rung2_wfe()) : tag == "wfe_ac100" ? rung2_wfe(sigma_ac = 100.0, ac_rate = 765.0) : tag == "wfe_ac160" ? rung2_wfe(sigma_ac = 160.0, ac_rate = 765.0) : rung2_wfe())
    p1 = [r for r in rows if startswith(r.key, "P1|")]
    println(tag, ": P1 isolated ", counts(rows, "P1iso|"), "  P1 pairs ", counts(rows, "P1|"), "  (", round((time() - t0) / 60; digits = 1), " min)")
    for r in p1
        (startswith(r.key, "P1|-0.1|") || startswith(r.key, "P1|1.0|")) && println("   ", r.key, "  model ", round(r.model; digits = 2), "  DR3 ", round(r.dr3; digits = 2), "  n ", r.n)
    end
    flush(stdout)
end
println("done")
