# Fraction of transits the fainter star keeps beside a brighter neighbour, model against DR3
# (DR3: matched transits of the faint star / scan-law transits of the bright star in the DR3 window).
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
F = Arrow.Table(joinpath(DATA, "faint_sample.arrow"))
hw_al, hw_ac = 9 * GTr.PIX_AL, 6 * GTr.PIX_AC
for (tag, cal, cac) in (("all overlapping lost (2, 2)", 2.0, 2.0), ("neighbour inside the window (1, 1.6)", 1.0, 1.6), ("(1, 2)", 1.0, 2.0), ("(1.2, 1.6)", 1.2, 1.6))
    println("== ", tag)
    for (g0, g1) in ((-3.0, 0.0), (-6.0, -3.0)), (r0, r1) in ((0.6, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 3.0), (3.0, 5.0))
        km = Float64[]; kd = Float64[]
        for i in eachindex(F.G)
            (g0 < F.dG[i] <= g1 && r0 <= F.rho[i] < r1) || continue
            tr = get(SCAN_ASTRO, F.bright_source_id[i], nothing); (tr === nothing || length(tr) < 8) && continue
            r = GTr.project_al.(F.dE_nb_mas[i], F.dN_nb_mas[i], tr.psi)
            push!(km, count(x -> !(abs(x[1]) < cal * hw_al && abs(x[2]) < cac * hw_ac), r) / length(r))
            push!(kd, F.astrometric_matched_transits_dr3[i] / length(tr))
        end
        length(km) >= 10 && println("  dG $g0..$g1  rho $r0-$r1  n=", length(km), "  kept: model ", round(0.93 * nanmedian(km); digits = 2), "  DR3 ", round(nanmedian(kd); digits = 2))
    end
end
println("done")
