# One point of the across-scan profile fit: score a (core sigma_ac, wing fraction, wing sigma, kappa, eta)
# setting of rung2_wfe against R1 (multi-peak fraction), R2 (astrometric excess: regime bins and twins
# below 0.1 arcsec), R4 (fraction of observations AGIS rejects) and P1 (per-CCD G scatter) on the full DR3
# samples, equal spectra.
#   GT_ROOT=<repo> GAIATWIN_DATA=<regression data> GAIATWIN_EQUAL_SED=1 \
#     julia --project=scripts scripts/rung2/fir_acfit/fit_eval.jl <design.csv> <row index, 1-based> <out dir>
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
design = [parse.(Float64, split(l, ',')) for l in readlines(ARGS[1])[2:end]]
i = parse(Int, ARGS[2]); v = design[i]; out = mkpath(ARGS[3])
t0 = time()
m = rung2_wfe(sigma_ac = v[1], ac_wing_frac = v[2], ac_wing_sigma = v[3], kappa = v[4], eta = v[5])
rows = vcat(score_r1r2(per_star(m)), [r for r in score_phot(m) if startswith(r.key, "P1|")])
grp(p) = [r for r in rows if startswith(r.key, p)]
stat(p) = (g = grp(p); (count(r -> r.d <= r.tol, g), length(g), round(sum(r.d / r.tol for r in g); digits = 3)))
tw = grp("R2|twins")
open(joinpath(out, "point_$(lpad(i, 3, '0')).csv"), "w") do io
    println(io, "index,sigma_ac,wing_frac,wing_sigma,kappa,eta,R1_pass,R1_n,R1_chi,R2reg_pass,R2reg_n,R2reg_chi,twins_pass,twins_n,twins_chi,twins_median,P1_pass,P1_n,P1_chi,R4_pass,R4_n,R4_chi,minutes,sed_source")
    println(io, join((i, v..., stat("R1|")..., stat("R2|regime")..., stat("R2|twins")..., round(nanmedian([r.model for r in tw]); digits = 3),
                      stat("P1|")..., stat("R4|rho")..., round((time() - t0) / 60; digits = 1), sed_source()), ','))
end
open(joinpath(out, "rows_$(lpad(i, 3, '0')).csv"), "w") do io
    println(io, "key,model,dr3,n,d,tol")
    for r in rows
        println(io, join((r.key, r.model, r.dr3, r.n, r.d, r.tol), ','))
    end
end
println("point $i done in ", round((time() - t0) / 60; digits = 1), " min")
