# Test set v3: every host's own transits from the attitude (GaiaTwin scan_transits on a commanded scanning law),
# replacing the Epochalypse scan law of v1/v2, which is a different realisation (scripts/attitude/README.md).
# Also writes, per transit, the direction in the other field of view that lands on the host (for the other-FoV
# catalogue fetch, fetch_ofov.py).
#   julia -t 8 --project=scripts scripts/testset/scanlaw_v3.jl TESTSET_DIR SCANLAW.npy OUT.arrow [GAPS.csv]
# GAPS.csv (optional; DR4 gaia_gap): columns start, stop in scan-law days (TCB at Gaia − JD 2455197.5); transits whose
# AF7 crossing falls inside a gap are dropped.
using GaiaTwin, Arrow, Base.Threads
const G = GaiaTwin
function main(dir, slpath, out, gaps)
    sl = G.CommandedScanLaw(slpath)
    h = Arrow.Table(joinpath(dir, "inputs", "hosts_dr3.arrow"))
    gp = Tuple{Float64,Float64}[]
    if gaps !== nothing
        L = readlines(gaps); hd = split(L[1], ',')
        a, b = findfirst(==("start"), hd), findfirst(==("stop"), hd)
        gp = sort([(parse(Float64, split(l, ',')[a]), parse(Float64, split(l, ',')[b])) for l in L[2:end]])
    end
    ingap(t) = any(x -> x[1] <= t <= x[2], gp)
    N = length(h.star_id)
    res = Vector{Any}(undef, N)
    @threads for k in 1:N
        ra, dec = deg2rad(h.ra[k]), deg2rad(h.dec[k])
        tr, geo = G.scan_transits(sl, ra, dec, sl.t[1], sl.t[end])
        keep = [!ingap(g.t0) for g in geo]
        res[k] = (tr, geo, keep)
    end
    cols = Dict{Symbol,Vector}(n => [] for n in (:star_id, :source_id, :epoch, :scan_pos_angle, :parallax_factor_al, :fov,
                                                  :t_gaia, :zeta, :ccd_row, :ofov_ra, :ofov_dec))
    for k in 1:N
        tr, geo, keep = res[k]
        for j in eachindex(geo)
            keep[j] || continue
            g = geo[j]
            vr, vd = G.vec_radec(g.v)
            push!(cols[:star_id], Int(h.star_id[k])); push!(cols[:source_id], Int(h.source_id[k]))
            push!(cols[:epoch], tr.jd[j] - 2400000.5); push!(cols[:scan_pos_angle], tr.psi[j])
            push!(cols[:parallax_factor_al], tr.plx_factor[j]); push!(cols[:fov], g.fov)
            push!(cols[:t_gaia], g.t0); push!(cols[:zeta], g.zeta); push!(cols[:ccd_row], g.row)
            push!(cols[:ofov_ra], rad2deg(vr)); push!(cols[:ofov_dec], rad2deg(vd))
        end
    end
    T = (; (n => [x for x in cols[n]] for n in (:star_id, :source_id, :epoch, :scan_pos_angle, :parallax_factor_al, :fov,
                                                 :t_gaia, :zeta, :ccd_row, :ofov_ra, :ofov_dec))...)
    Arrow.write(out, T)
    n = [count(res[k][3]) for k in 1:N]
    println("hosts $N, transits $(sum(n)) (median $(sort(n)[N ÷ 2 + 1]), min $(minimum(n)), max $(maximum(n))); ",
            "scan law $(sl.t[1]) .. $(sl.t[end]); gaps $(length(gp)), dropped $(sum(length(res[k][2]) for k in 1:N) - sum(n))")
end
main(ARGS[1], ARGS[2], ARGS[3], length(ARGS) > 3 ? ARGS[4] : nothing)
