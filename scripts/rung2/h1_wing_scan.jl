# H1 (flux harmonic) for across-scan wing variants of rung2_wfe: "<wing fraction>_<wing sigma>[_<core sigma>]".
#   GT_ROOT=<repo> GAIATWIN_DATA=... julia --project=scripts scripts/rung2/h1_wing_scan.jl <out.csv> 0.45_400 0.6_400 ...
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
include(joinpath(R, "harmonic_scores.jl"))
io = open(ARGS[1], "a")
for tag in ARGS[2:end]
    v = tag == "data" ? [0.3, 400.0] : parse.(Float64, split(tag, '_'))
    m = tag == "data" ? rung2_wfe(weights = :data) : rung2_wfe(ac_wing_frac = v[1], ac_wing_sigma = v[2], sigma_ac = length(v) > 2 ? v[3] : 100.0)
    rows = score_h1(m)
    println(tag, ": H1 ", counts(rows, "H1|"), "  sum d/tol ", round(sum(r.d / r.tol for r in rows); digits = 1)); flush(stdout)
    for r in rows; println(io, join((tag, r.key, round(r.model; digits = 3), round(r.dr3; digits = 3), r.n), ',')); end
    flush(io)
end
close(io)
