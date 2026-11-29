# Joint refit of the on-board layer of rung2_wfe (sky-mapper resolution rule + veto) against R3 (Paper II sep50)
# and R5 (N14 per-transit survival). Random search around the current values; one CSV row per candidate.
#   GT_ROOT=<repo> GAIATWIN_DATA=... julia --project=scripts scripts/rung2/refit_onboard.jl <out.csv> [n candidates] [seed]
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
m0 = rung2_wfe(); v0 = m0.onboard; s0 = v0.inner
p0 = (c = v0.c, a = v0.a, w = v0.w, floor = v0.floor, g_slope = v0.g_slope, g_ref = v0.g_ref, n_min = s0.n_min, kappa_sm = s0.kappa_sm, eta_sm = s0.eta_sm)
println("current: ", p0); flush(stdout)
function model(p)
    s = s0
    inner = GTr.SMResolution(kappa_sm = p.kappa_sm, eta_sm = p.eta_sm, n_min = p.n_min, conflict_al = s.conflict_al, conflict_ac = s.conflict_ac,
                             sm_hw_al = s.sm_hw_al, sm_hw_ac = s.sm_hw_ac, halo = s.halo, field = s.field, margin_al = s.margin_al, margin_ac = s.margin_ac, exact = s.exact)
    GTr.with(m0; onboard = GTr.VetoOnboard(inner = inner, c = p.c, a = p.a, w = p.w, floor = p.floor, g_slope = p.g_slope, g_ref = p.g_ref))
end
function score(p)
    m = model(p); r3 = score_r3(m); r5 = score_r5(m)
    x(g) = sum(min(r.d / r.tol, 5.0) for r in g) / length(g)          # capped so one unreachable bin cannot dominate
    reg = [r for r in r3 if occursin("regime", r.key)]; lg = [r for r in r3 if occursin("largedG", r.key)]
    return (; r3reg = counts(r3, "R3|regime"), r3lg = counts(r3, "R3|largedG"), r5 = counts(r5, "R5|"), x_reg = x(reg), x_lg = x(lg), x_r5 = x(r5))
end
n = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 100
rng = Xoshiro(length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 1)
io = open(ARGS[1], "a")
println(io, "c,a,w,floor,g_slope,g_ref,n_min,kappa_sm,eta_sm,R3_regime,R3_largedG,R5,x_regime,x_largedG,x_R5,total")
u(lo, hi) = lo + (hi - lo) * rand(rng)
for k in 0:n
    p = k == 0 ? p0 : (c = p0.c + u(-1.5, 1.5), a = p0.a * u(0.6, 1.5), w = p0.w * u(0.5, 1.6), floor = u(0.0, 0.15), g_slope = u(0.5, 3.5),
                       g_ref = u(7.0, 9.5), n_min = p0.n_min * u(0.5, 2.5), kappa_sm = p0.kappa_sm * u(0.6, 1.6), eta_sm = p0.eta_sm * u(0.4, 2.5))
    sc = score(p)
    tot = (sc.x_reg + sc.x_lg + sc.x_r5) / 3
    println(io, join((round.(collect(values(p)); sigdigits = 5)..., sc.r3reg, sc.r3lg, sc.r5, round(sc.x_reg; digits = 3), round(sc.x_lg; digits = 3), round(sc.x_r5; digits = 3), round(tot; digits = 3)), ','))
    flush(io)
end
close(io); println("done")
