# DR3 pair targets (R1 multi-peak fraction, R2 UEVA: regime bins and twins below 0.1") on the
# rung-2 optics, against rung2_ref.   GT_ROOT=<repo> GAIATWIN_DATA=... julia --project=scripts scripts/rung2/ladder_wfe.jl [tags]
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
ref = rung2_ref()
println("rung2_ref optics: ", ref.optics); flush(stdout)
models = Dict("ref" => () -> ref,
              "wfe0_v1width" => () -> rung2_wfe(coma = 0.0, sigma_al = ref.optics.sigma_al, weights = :data),
              "wfe0" => () -> rung2_wfe(coma = 0.0, sigma_al = 24.8, weights = :data),
              "wfe10" => () -> rung2_wfe(coma = 10.0, sigma_al = 24.6, weights = :data),
              "wfe20" => () -> rung2_wfe(coma = 20.0, sigma_al = 23.9, weights = :data),
              "wfe30" => () -> rung2_wfe(coma = 30.0, sigma_al = 22.7, weights = :data),
              "wfe10_v1width" => () -> rung2_wfe(coma = 10.0, sigma_al = ref.optics.sigma_al, weights = :data),
              "wfe30_v1width" => () -> rung2_wfe(coma = 30.0, sigma_al = ref.optics.sigma_al, weights = :data),
              "wfe20_v1width" => () -> rung2_wfe(coma = 20.0, sigma_al = ref.optics.sigma_al, weights = :data))
# the same on a maximum-likelihood fit (model-variance weights, Fisher scoring) instead of data-variance weights
ml(m) = GTr.with(m; ipd = GTr.WatershedIPD(; Dict{Symbol,Any}(f => getfield(m.ipd, f) for f in fieldnames(typeof(m.ipd)))..., weights = :model))
for (c, σ) in ((0.0, 22.7), (8.0, 22.6), (12.0, 22.4), (15.0, 22.2), (20.0, 21.9))
    models["ml$(Int(c))"] = () -> rung2_wfe(coma = c, sigma_al = σ)
end
models["ml_ref"] = () -> ml(ref)
nomask(m) = GTr.with(m; ipd = GTr.WatershedIPD(; Dict{Symbol,Any}(f => getfield(m.ipd, f) for f in fieldnames(typeof(m.ipd)))..., mask = false))
models["ml12_nomask"] = () -> nomask(rung2_wfe())
models["ml12_ac100"] = () -> rung2_wfe(sigma_ac = 100.0, ac_rate = 765.0)      # sharp across scan, gate-scaled motion smear
models["ml12_ac160"] = () -> rung2_wfe(sigma_ac = 160.0, ac_rate = 765.0)
# "c_<sigma_ac>_<kappa>_<eta>": a candidate of the joint refit (gate-scaled AC smear on)
cand(tag) = (v = parse.(Float64, split(tag, '_')[2:4]); rung2_wfe(sigma_ac = v[1], ac_rate = startswith(tag, "d_") ? 0.0 : 765.0, kappa = v[2], eta = v[3]))   # "d_…": no gate-scaled AC smear
# "f_<ccd_defocus>_<row_defocus>_<ccd_coma>_<row_coma>[_<coma>]": field-dependent wavefront, 3 row classes
fieldm(tag) = (v = parse.(Float64, split(tag, '_')[2:end]); rung2_wfe(coma = length(v) >= 5 ? v[5] : 12.0, ccd_defocus = v[1], row_defocus = v[2], ccd_coma = v[3], row_coma = v[4], n_rows = 3))
# "w_<core sigma_ac>_<wing fraction>_<wing sigma>_<kappa>_<eta>": AC core + wing profile
wingm(tag) = (v = parse.(Float64, split(tag, '_')[2:6]); rung2_wfe(sigma_ac = v[1], ac_wing_frac = v[2], ac_wing_sigma = v[3], kappa = v[4], eta = v[5]))
tags = isempty(ARGS) ? ["ref", "wfe0_v1width", "wfe20_v1width", "wfe20"] : ARGS
out = joinpath(get(ENV, "LADDER_OUT", R), "ladder_wfe.csv")
io = open(out, "a")
for tag in tags
    t0 = time()
    ps = per_star(tag == "default" ? rung2_wfe() : tag == "halo5" ? rung2_wfe(halo = 0.05) : tag == "wc" ? rung2_wfe(centring = GTr.OnboardCentring()) : startswith(tag, "w_") ? wingm(tag) : startswith(tag, "f_") ? fieldm(tag) : (startswith(tag, "c_") || startswith(tag, "d_")) ? cand(tag) : models[tag]())
    rows = score_r1r2(ps)
    tw = [r for r in rows if startswith(r.key, "R2|twins")]
    println(tag, ": R1 ", counts(rows, "R1|"), "  R2 regime ", counts(rows, "R2|regime"), "  R2 twins ", counts(rows, "R2|twins"),
            "  twins median log10 excess model ", round(nanmedian([r.model for r in tw]); digits = 3), " DR3 ", round(nanmedian([r.dr3 for r in tw]); digits = 3),
            "  (", round((time() - t0) / 60; digits = 1), " min)")
    for r in rows
        println(io, join((tag, r.key, r.model, r.dr3, r.n, r.d, r.tol), ','))
    end
    flush(io); flush(stdout)
end
close(io); println("done")
