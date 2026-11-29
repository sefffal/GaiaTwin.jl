# R7 (measure and report): DR3 solution fate of close visual pairs against contrast and separation.
# DR3 side: WDS pairs chosen without reference to Gaia (rung2/flip_test/wds_dr3_fates.csv, wds_control_fates.csv):
# two sources / 5- or 6-parameter solution / 2-parameter solution. Model side: for pairs drawn from the same
# (magnitude, contrast, separation) rows, P(two sources) from the on-board detection and P(5p) from the publication
# criterion sigma_5d,max < 1.2 mas gamma(G) of the robust solution (AGISRobust), with the G23H noise terms at that G.
#   GT_ROOT=<repo> GAIATWIN_DATA=... FLIP=<flip_test dir> julia --project=scripts scripts/rung2/r7_fate.jl <out.csv> [n per bin]
using GaiaTwin, Test, Arrow, Random, Statistics
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
const FLIP = ENV["FLIP"]; const NB = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 40
m = rung2_wfe()
# G23H noise terms by G (medians of the isolated controls; rung2/dr3_per_transit_noise_by_G.csv)
const NG = [4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5, 8.0, 8.5, 9.0, 10.0, 13.0]
const NAL = [0.0233, 0.0266, 0.0279, 0.0310, 0.0355, 0.0381, 0.0538, 0.0726, 0.0899, 0.0802, 0.0487, 0.0379, 0.0329]
const NCAL = [1.2251, 0.9374, 0.7214, 0.4763, 0.2450, 0.1650, 0.1523, 0.1496, 0.1548, 0.1465, 0.1272, 0.1210, 0.1237]
noise(G) = (k = clamp(searchsortedfirst(NG, G), 1, length(NG)); (NAL[k], 0.0773, NCAL[k]))
function readfates(f)
    L = readlines(f); h = split(L[1], ','); ix(n) = findfirst(==(n), h)
    [(m1 = parse(Float64, split(l, ',')[ix("m1")]), dm = parse(Float64, split(l, ',')[ix("dm")]), rho = parse(Float64, split(l, ',')[ix("rho2")]), fate = split(l, ',')[ix("fate")]) for l in L[2:end]]
end
rows = vcat(readfates(joinpath(FLIP, "wds_dr3_fates.csv")), readfates(joinpath(FLIP, "wds_control_fates.csv")))
keys_scan = sort(collect(keys(SCAN_ASTRO)))
io = open(ARGS[1], "w"); println(io, "dm_lo,dm_hi,rho,n_dr3,dr3_two,dr3_5p,dr3_2p,mod_two,mod_5p,mod_2p,mod_eps_med,mod_rej_med,mod_s5d_med,gamma_med")
println("contrast  rho   n    DR3 two/5p/2p (%)     model two/5p/2p (%)    model eps (mas), rejected, sigma5d (mas)")
for (lo, hi) in ((-0.01, 0.1), (0.1, 0.25), (0.49, 1.0), (1.0, 2.0), (2.0, 3.0)), rho in (0.2, 0.3, 0.4)
    sel = [r for r in rows if lo < r.dm <= hi && r.rho == rho && r.fate != "none"]
    nd = length(sel); nd == 0 && continue
    fr(x) = 100 * count(r -> r.fate == x, sel) / nd
    rng = Xoshiro(hash((lo, rho)))
    two = Float64[]; p5 = Float64[]; ep = Float64[]; rj = Float64[]; s5 = Float64[]
    for q in 1:NB
        r = sel[rand(rng, 1:nd)]; G = r.m1; dG = max(r.dm, 0.0)
        ρ = 1e3 * (rho + 0.1 * (rand(rng) - 0.5)); pa = 2π * rand(rng)
        tr = SCAN_ASTRO[keys_scan[rand(rng, 1:length(keys_scan))]]; n = length(tr); n < 12 && continue
        dE, dN = fill(ρ * sin(pa), n), fill(ρ * cos(pa), n)
        seed = rand(rng, 1:2^30)
        sim = simulate(m, tr, PairScene(G, dG, dE, dN); seed)
        a = aggregate(m, tr, sim; N = 9n, NF = n, noise = noise(G), G, seed)
        pt = GTr.p_resolved(m.onboard, sim.p_sm)
        push!(two, pt); push!(p5, (1 - pt) * a.p_five_param); push!(ep, a.epsilon); push!(rj, a.n_bad / a.n_obs); push!(s5, a.sigma5d_max)
    end
    mt, m5 = 100 * mean(two), 100 * mean(p5); m2 = 100 - mt - m5
    println(rpad("$lo-$hi", 11), rho, "  ", lpad(nd, 4), "    ", round(fr("two"); digits = 0), "/", round(fr("5p6p"); digits = 0), "/", round(fr("2p"); digits = 0),
            "        ", round(mt; digits = 0), "/", round(m5; digits = 0), "/", round(m2; digits = 0), "        ", round(median(ep); digits = 2), ", ", round(median(rj); digits = 3), ", ", round(median(s5); digits = 3)); flush(stdout)
    println(io, join((lo, hi, rho, nd, fr("two"), fr("5p6p"), fr("2p"), mt, m5, m2, median(ep), median(rj), median(s5), 1.0), ',')); flush(io)
end
close(io)
