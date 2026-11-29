# Micro-clank attitude noise (src/attitude/clanks.jl).
using GaiaTwin, Test, Statistics
const GC_ = GaiaTwin

@testset "micro-clank attitude noise" begin
    c = GC_.MicroClanks()
    an = GC_.AttitudeNoise(c)
    t0 = 86400 * 2000.0
    # keyed on mission time: the same answer whatever was asked before, and from a fresh process
    a = GC_.attitude_residual(an, t0 + 123.4, GC_.T_CCD)
    for t in t0 .+ (0:50:2000); GC_.attitude_residual(an, t, 1.0); end
    @test GC_.attitude_residual(an, t0 + 123.4, GC_.T_CCD) == a
    @test GC_.attitude_residual(GC_.AttitudeNoise(c), t0 + 123.4, GC_.T_CCD) == a
    @test GC_.attitude_residual(GC_.AttitudeNoise(GC_.MicroClanks(seed = 1)), t0 + 123.4, GC_.T_CCD) != a
    # the EDR3 description: ~120 clanks > 0.3 mas per 72 min; ≥ ~10 % of ungated integrations disturbed
    blocks = floor(Int, t0 / c.block):floor(Int, (t0 + 3 * 3600) / c.block)
    ev = reduce(vcat, [GC_._block(an, b).events for b in blocks])
    big = count(e -> abs(e[2]) >= 0.3, ev) / (length(blocks) * c.block / 60) * 72
    @test 90 < big < 150
    ts = t0 .+ (0:4.86:3 * 3600)
    r = [GC_.attitude_residual(an, t, GC_.T_CCD) for t in ts]
    r9 = [GC_.attitude_residual(an, t, GC_.T_CCD * 512 / 4494) for t in ts]
    rq = [GC_.attitude_residual(an, t, GC_.T_CCD * 2900 / 4494; corrective = false) for t in ts]
    @test 0.005 < std(r) < 0.05                       # mas: q_c follows the clanks
    @test std(r9) > std(r)                            # a short gate sees the residual less averaged
    @test std(rq) > 5 * std(r)                        # without q_c (EDR3 WC0b) the steps remain
    @test abs(mean(r)) < 0.01
    # per-CCD residuals of transits; the residual enters simulate's per-CCD centroids
    R = GC_.ccd_attitude_residuals(an, [2000.0, 2000.5], 15.0)
    @test size(R) == (9, 2) && all(isfinite, R)
    @test GC_.ccd_attitude_residuals(an, [2000.0], 12.0)[:, 1] != GC_.ccd_attitude_residuals(an, [2000.0], 14.0)[:, 1]
    m = GC_.rung2_wfe()
    tr = GC_.Transits([2457300.0, 2457330.0], [0.3, 1.0], [0.5, -0.2])
    sc = GC_.PairScene(15.0, 12.0, 0.0, 0.0; n = 2)
    s0 = GC_.simulate(m, tr, sc; seed = 2, fov = [1, 2])
    s1 = GC_.simulate(m, tr, sc; seed = 2, fov = [1, 2], attitude = an, t_gaia = [2100.0, 2130.0])
    @test s1.ccd_centroid ≈ s0.ccd_centroid .+ s1.ccd_attitude
    @test s1.ccd_attitude == GC_.ccd_attitude_residuals(an, [2100.0, 2130.0], 15.0 - 2.5 * log10(1 + 10^(-0.4 * 12)))
    # the monitor: binned residual + noise
    tb, rb = GC_.attitude_monitor(an, t0, t0 + 600; bin = 1.0, sigma = 0.0)
    @test length(tb) == 601 && rb[10] == GC_.attitude_residual(an, tb[10], 1.0)
end
