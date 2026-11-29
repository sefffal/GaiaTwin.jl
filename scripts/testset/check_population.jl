# Sanity check of the realised companions against the population model they were drawn from.
#
#   julia +1.12.6 --project=scripts/testset scripts/testset/check_population.jl <truth_hosts.arrow> <truth_companions.arrow>
#
# Expected counts: Σ over hosts of the regularised cell rates λ (cell_rates at the host's own posterior draws and
# mass), in groups of log q × log P. Realised: the population slots (sub = 0) by their drawn cell. Differences come from
# the low-mass thinning of stellar companions, remnant conversion (cells keep the drawn q), the AGB removal around WD
# hosts, and the stability redraws (which keep N and redraw cells). Also the paper's window rates per bin.
include(joinpath(@__DIR__, "truth.jl"))
using Printf

H = Arrow.Table(ARGS[1]); C = Arrow.Table(ARGS[2])
bins = load_population(); pool = bins[end]
binidx = Dict(b.name => k for (k, b) in enumerate(bins))
E = zeros(10, NQ_USED)
for i in eachindex(H.star_id)
    b = bins[binidx[H.pop_bin[i]]]
    λ, _ = cell_rates(b, H.pop_draw[i], pool, H.pop_pool_draw[i], H.mass[i])
    E .+= λ
end
R = zeros(10, NQ_USED)
for k in eachindex(C.star_id)
    C.sub[k] == 0 || continue
    R[C.cell_i[k], C.cell_j[k]] += 1
end
qg = [(1, 8, "q < 1e-3"), (9, 12, "1e-3..1e-2"), (13, 16, "1e-2..0.1"), (17, 20, "0.1..1")]
pg = [(1, 3, "1 d-0.5 yr"), (4, 5, "0.5-16.5 yr"), (6, 7, "16.5-94 yr"), (8, 10, "94 yr-1e5 yr")]
println("expected (realised) companions, all hosts")
@printf("%-12s", ""); for p in pg; @printf("%22s", p[3]); end; println()
for q in qg
    @printf("%-12s", q[3])
    for p in pg
        e = sum(E[p[1]:p[2], q[1]:q[2]]); r = sum(R[p[1]:p[2], q[1]:q[2]])
        @printf("%22s", @sprintf("%.1f (%d)", e, r))
    end
    println()
end
@printf("total expected %.1f, realised %d slots\n", sum(E), sum(R))
# the paper's window rates (2.9-94 yr, P cells 5-6) per bin, against the realised rate of hosts mapped to that bin
println("\nwindow 2.9-94 yr, companions per host: realised (expected from the regularised model) [paper, bin fit]")
paper = Dict("M" => (0.049, 0.018, 0.069), "K" => (0.038, 0.021, 0.105), "G" => (0.140, 0.023, 0.122),
             "F" => (0.238, 0.022, 0.132), "A" => (0.315, 0.027, 0.133), "B" => (0.370, 0.031, 0.129))
for b in BIN_NAMES
    hs = [i for i in eachindex(H.star_id) if H.pop_bin[i] == b]
    isempty(hs) && continue
    ids = Set(H.star_id[hs])
    Eb = zeros(10, NQ_USED)
    for i in hs
        λ, _ = cell_rates(bins[binidx[b]], H.pop_draw[i], pool, H.pop_pool_draw[i], H.mass[i]); Eb .+= λ
    end
    jj(lo, hi) = [j for j in 1:NQ_USED if LOGQ_EDGES[j] >= lo - 1e-9 && LOGQ_EDGES[j+1] <= hi + 1e-9]
    groups = (jj(-3, -2), jj(-1.75, -1), jj(-1, 0))
    rr = [count(k -> C.sub[k] == 0 && C.star_id[k] in ids && C.cell_i[k] in (5, 6) && C.cell_j[k] in g, eachindex(C.star_id)) / length(hs) for g in groups]
    ee = [sum(Eb[5:6, g]) / length(hs) for g in groups]
    @printf("%s (%4d hosts): planets q 1e-3..1e-2 %.3f (%.3f) [%.3f]; above desert q 10^-1.75..0.1 %.3f (%.3f) [%.3f]; q 0.1..1 %.3f (%.3f) [%.3f]\n",
            b, length(hs), rr[1], ee[1], paper[b][1], rr[2], ee[2], paper[b][2], rr[3], ee[3], paper[b][3])
end
