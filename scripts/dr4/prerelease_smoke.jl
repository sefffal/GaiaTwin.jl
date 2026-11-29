# End-to-end smoke test on the 12 DR4-prerelease epoch-astrometry stars:
# their real transit times and scan angles go through rung2_ref as single stars
# (simulate → per-CCD centroids, epoch images, epoch photometry) and the modelled
# per-CCD AL scatter is set against the published formal IPD error (median
# ipd_error_al) and per-transit CCD counts. A shape-and-scale check, not a target:
# rung2_ref is calibrated for G < 13 only.
#
#   julia --project=scripts scripts/dr4/prerelease_smoke.jl <prerelease feather> <G csv>
using GaiaTwin, Arrow, Printf, Statistics
const GT = GaiaTwin

function main(fe, gcsv)
    t = Arrow.Table(fe)
    G = Dict{Int,Float64}()
    for l in readlines(gcsv)[2:end]
        a = split(l, ','); G[parse(Int, a[1])] = parse(Float64, a[2])
    end
    m = rung2_ref()
    println("source_id,G,n_transits,ccd_per_transit_dr4,ipd_error_al_dr4_mas,model_ccd_sigma_mas,ratio,n_images,epoch_G_rms_mmag")
    for sid in sort(collect(keys(G)))
        idx = findall(==(sid), t.source_id)
        tid = t.transit_id[idx]
        ut = unique(tid)
        jd = [mean(t.epoch[idx][tid .== u]) + 2400000.5 for u in ut]
        psi = [t.scan_pos_angle[idx][findfirst(==(u), tid)] for u in ut]
        pf = [t.parallax_factor_al[idx][findfirst(==(u), tid)] for u in ut]
        o = sortperm(jd)
        tr = Transits(jd[o], psi[o], pf[o])
        e = filter(isfinite, collect(skipmissing(t.ipd_error_al[idx])))
        sc = PairScene(tr, G[sid], 30.0, 0.0, 0.0)
        sim = simulate(m, tr, sc; seed = sid % 2^31)
        σm = std(sim.ccd_centroid .- sim.centroid')
        ims = epoch_images(m, tr, sc; seed = sid % 2^31)
        phot = (; primary = (; G = G[sid]), secondary = (; G = 99.0))
        gph = GT.epoch_photometry(sim, (; primary = (; G = G[sid], BP = G[sid], RP = G[sid]),
                                        secondary = (; G = 99.0, BP = 99.0, RP = 99.0)))
        @printf("%d,%.2f,%d,%.2f,%.4f,%.4f,%.2f,%d,%.2f\n", sid, G[sid], length(tr), length(idx) / length(ut),
                median(e), σm, σm / median(e), length(ims), 1e3 * std(gph.g))
    end
end
main(ARGS...)
