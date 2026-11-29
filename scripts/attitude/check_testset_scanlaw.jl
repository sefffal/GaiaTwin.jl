# Place the test set's transits (Epochalypse scan law, nearest neighbour for 745 hosts) on the commanded
# scanning law: epoch convention, field-of-view coding, scan angle, and across-scan position of the host.
#   julia --project=scripts scripts/attitude/check_testset_scanlaw.jl TESTSET_DIR
using GaiaTwin, Arrow, Statistics, Printf
const G = GaiaTwin
function main(dir)
    sl = G.CommandedScanLaw()
    hosts = Arrow.Table(joinpath(dir, "inputs", "hosts_dr3.arrow"))
    sc = Arrow.Table(joinpath(dir, "inputs", "host_scanlaw.arrow"))
    m = Dict{Int,Tuple{Int,Bool,Float64}}()
    for l in readlines(joinpath(dir, "inputs", "scanlaw_map.csv"))[2:end]
        f = split(l, ',')
        m[parse(Int, f[3])] = (parse(Int, f[2]), f[5] == "True", parse(Float64, f[4]))   # scan source -> host
    end
    pos = Dict(Int(hosts.source_id[i]) => (deg2rad(hosts.ra[i]), deg2rad(hosts.dec[i])) for i in eachindex(hosts.source_id))
    dt = Float64[]; dpsi = Float64[]; zeta = Float64[]; own = Bool[]; fovcode = Int[]; fovmatch = Bool[]; nfail = 0; nout = 0
    for i in eachindex(sc.source_id)
        haskey(m, sc.source_id[i]) || continue
        h, o, _ = m[sc.source_id[i]]
        t = G.mjd_to_scanlaw(sc.epoch[i])
        (G.covers(sl, t - 0.03) && G.covers(sl, t + 0.03)) || (nout += 1; continue)
        u = G.radec_vec(pos[h]...)
        best = nothing
        for fov in 1:2                                   # which field of view crosses within the window
            g = try G.transit_geometry(sl, u, fov, t; window = 0.012) catch; nothing end
            g === nothing && continue
            (best === nothing || abs(g.t0 - t) < abs(best.t0 - t)) && (best = g)
        end
        best === nothing && (nfail += 1; continue)
        push!(dt, (best.t0 - t) * 86400); push!(zeta, rad2deg(best.zeta)); push!(own, o)
        push!(dpsi, rad2deg(rem2pi(best.psi - sc.scan_pos_angle[i], RoundNearest)) * 3600)
        push!(fovcode, sc.fov[i]); push!(fovmatch, best.fov == sc.fov[i] + 1)
    end
    q(x) = isempty(x) ? "-" : join([@sprintf("%.2f", quantile(x, p)) for p in (0.01, 0.16, 0.5, 0.84, 0.99)], " ")
    println("transits in the DR3 scan-law span: $(length(dt)); outside it: $nout; no crossing within 17 min: $nfail")
    println("t(AF7) − epoch [s], own scan law      : ", q(dt[own]))
    println("t(AF7) − epoch [s], neighbour's       : ", q(dt[.!own]))
    println("ψ − scan_pos_angle [arcsec], own      : ", q(dpsi[own]))
    println("ψ − scan_pos_angle [arcsec], neighbour: ", q(dpsi[.!own]))
    println("FoV: attitude FoV == file fov + 1: ", round(mean(fovmatch), digits = 4))
    off(z) = mean(abs.(z) .> 0.40)
    println("|ζ| > 0.40° (off the focal plane), own: ", round(off(zeta[own]), digits = 4), "  neighbour's: ", round(off(zeta[.!own]), digits = 4))
    println("ζ [deg] own 1/50/99: ", q(zeta[own]))
end
main(ARGS[1])
