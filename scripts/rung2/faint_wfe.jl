# W1 (the fainter star beside a brighter neighbour at 0.6-10 arcsec: DR3 excess over isolated controls) for
# rung2_ref and for rung2_wfe with image tables that reach 10 arcsec, with and without a halo.
#   GT_ROOT=<repo> GAIATWIN_DATA=... julia --project=scripts scripts/rung2/faint_wfe.jl [ref] [wfe] [halo_0.05] ...
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
fs = read(joinpath(R, "faint_scores.jl"), String)
include_string(Main, fs[1:findfirst("\nif isfile(FSF)", fs).start])
big = (10000.0, 10000.0)
model(tag) = tag == "ref" ? rung2_ref() : tag == "trunc" ? rung2_wfe(table_half = big, conflict = (1.0, 2.0, true)) :
             tag == "small_zone" ? rung2_wfe(table_half = big, conflict = (1.0, 2.0, false)) : startswith(tag, "halo_") ? rung2_wfe(halo = parse(Float64, tag[6:end]), table_half = big) : rung2_wfe(table_half = big)
for tag in (isempty(ARGS) ? ["wfe"] : ARGS)
    t0 = time(); rows = score_faint(model(tag))
    println(tag, ": W1 ", counts(rows, "W1|"), "  (", round((time() - t0) / 60; digits = 1), " min)")
    for r in rows
        println("   ", r.key, "  model ", round(r.model; digits = 2), "  DR3 ", round(r.dr3; digits = 2), "  n ", r.n)
    end
    flush(stdout)
end
println("done")
