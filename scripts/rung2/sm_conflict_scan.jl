# R3 (Paper II 50 % resolution separation) and R5 (per-transit survival) against the sky-mapper conflict box and n_min.
# The earlier joint refit (refit_onboard.jl) varied the veto and the SM thresholds but kept the conflict box fixed.
#   GT_ROOT=<repo> GAIATWIN_DATA=... julia --project=scripts scripts/rung2/sm_conflict_scan.jl <out.csv>
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
m0 = rung2_wfe(); v0 = m0.onboard; s0 = v0.inner
println("current: conflict_al ", s0.conflict_al, " conflict_ac ", s0.conflict_ac, " n_min ", s0.n_min, " kappa_sm ", s0.kappa_sm, " eta_sm ", s0.eta_sm); flush(stdout)
function model(; fal = 1.0, fac = 1.0, n_min = s0.n_min, eta = s0.eta_sm, kappa = s0.kappa_sm)
    inner = GTr.SMResolution(kappa_sm = kappa, eta_sm = eta, n_min = n_min, conflict_al = s0.conflict_al * fal, conflict_ac = s0.conflict_ac * fac,
                             sm_hw_al = s0.sm_hw_al, sm_hw_ac = s0.sm_hw_ac, halo = s0.halo, field = s0.field, margin_al = s0.margin_al, margin_ac = s0.margin_ac, exact = s0.exact)
    GTr.with(m0; onboard = GTr.VetoOnboard(inner = inner, c = v0.c, a = v0.a, w = v0.w, floor = v0.floor, g_slope = v0.g_slope, g_ref = v0.g_ref))
end
io = open(ARGS[1], "w"); println(io, "fal,fac,n_min,eta,R3_regime,x_regime,R3_largedG,x_largedG,R5,x_R5,s50_mid_dG0,s50_bright_dG0,s50_mid_dG2")
x(g) = sum(min(r.d / r.tol, 5.0) for r in g)
for (fal, fac, nm, eta) in ((1.0, 0.9, s0.n_min, s0.eta_sm), (1.0, 0.75, s0.n_min, s0.eta_sm), (1.0, 0.7, s0.n_min, s0.eta_sm), (1.0, 0.65, s0.n_min, s0.eta_sm), (1.0, 0.5, s0.n_min, s0.eta_sm))
    m = model(; fal, fac, n_min = nm, eta); r3 = score_r3(m); r5 = score_r5(m)
    reg = [r for r in r3 if occursin("regime", r.key)]; lg = [r for r in r3 if occursin("largedG", r.key)]
    g(k) = first(r.model for r in r3 if r.key == k)
    row = (fal, fac, nm, eta, counts(r3, "R3|regime"), round(x(reg); digits = 1), counts(r3, "R3|largedG"), round(x(lg); digits = 1), counts(r5, "R5|"), round(x(r5); digits = 1),
           round(g("R3|regime|mid|0.0"); digits = 3), round(g("R3|regime|bright|0.0"); digits = 3), round(g("R3|regime|mid|2.0"); digits = 3))
    println(join(row, "  ")); println(io, join(row, ',')); flush(io); flush(stdout)
end
close(io)
