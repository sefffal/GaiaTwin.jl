# Does DR3's mean-photometry estimator (outlier rejection before the mean and its error) explain P1?
# For every pair: per-CCD G fluxes from the model, then the relative scatter (a) plain, as P1 does now, and
# (b) after iterative k-sigma clipping about the median with a MAD scale, k = 3 and 5, with the kept fraction.
# DR3 side: phot_g_mean_flux_error * sqrt(phot_g_n_obs) / phot_g_mean_flux and phot_g_n_obs / astrometric_n_obs_al.
#   GT_ROOT=<repo> GAIATWIN_DATA=... julia --project=scripts scripts/rung2/phot_clip.jl <out.csv>
using GaiaTwin, Test, Arrow, Random, Statistics
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
rel(v) = std(v) / mean(v)
function clip(v, k)
    keep = trues(length(v))
    for _ in 1:20
        x = v[keep]; med = median(x); s = 1.4826 * median(abs.(x .- med)); s > 0 || break
        new = abs.(v .- med) .<= k * s
        new == keep && break
        keep = new
    end
    return rel(v[keep]), count(keep) / length(v)
end
m = rung2_wfe()
get(ARGS, 2, "") == "data" && (global m = rung2_wfe(weights = :data))      # data-variance weights in the fit
# optional second argument "nomask": the fit does not mask secondary peaks
if get(ARGS, 2, "") == "nomask"
    global m = GTr.with(m; ipd = GTr.WatershedIPD(; Dict{Symbol,Any}(f => getfield(m.ipd, f) for f in fieldnames(typeof(m.ipd)))..., mask = false))
end
t = Arrow.Table(joinpath(DATA, "ipd_sample.arrow")); ph = Arrow.Table(joinpath(DATA, "phot_dr3.arrow"))
phi = Dict(ph.gaia_source_id[k] => k for k in eachindex(ph.gaia_source_id))
io = open(ARGS[1], "w"); println(io, "gaia_source_id,kind,G,dG,rho,obs_rel,obs_nratio,mod_plain,mod_c3,keep3,mod_c5,keep5,n_ccd,mod_mad_transit")
for i in eachindex(t.kind)
    k = get(phi, t.gaia_source_id[i], 0); k == 0 && continue
    f, e, no = coalesce(ph.phot_g_mean_flux[k], NaN), coalesce(ph.phot_g_mean_flux_error[k], NaN), coalesce(ph.phot_g_n_obs[k], 0)
    (isfinite(f) && isfinite(e) && no > 10) || continue
    tr = get(SCAN_ASTRO, t.gaia_source_id[i], nothing); (tr === nothing || length(tr) < 8) && continue
    seed = t.gaia_source_id[i] % 2^31
    if t.kind[i] == "isolated"
        _, _, gf = GTr.ccd_observations(m.ipd, m.optics, m.detector, m.windows, t.G[i], 30.0, zeros(length(tr)), zeros(length(tr)); seed, return_flux = true)
    else
        (ismissing(t.dG_mist[i]) || !isfinite(t.dG_mist[i])) && continue
        dE, dN = offsets(t, i, tr)
        gf = simulate(m, tr, PairScene(t.G[i], t.dG_mist[i], dE, dN); seed).ccd_g_flux
    end
    v = [x for x in vec(gf) if isfinite(x) && x > 0]; length(v) > 20 || continue
    c3 = clip(v, 3.0); c5 = clip(v, 5.0)
    # robust per-transit scatter: DR3's published error x sqrt(n) tracks 1.15 x the MAD-based sd of the per-transit
    # epoch fluxes (measured on 380 stars with DR3 epoch photometry), not their standard deviation
    tm = [mean(filter(x -> isfinite(x) && x > 0, gf[:, t])) for t in axes(gf, 2)]; tm = filter(isfinite, tm)
    madt = 1.15 * 1.4826 * median(abs.(log.(tm) .- median(log.(tm))))
    println(io, join((t.gaia_source_id[i], t.kind[i], t.G[i], coalesce(t.dG_mist[i], NaN), t.rho[i], e * sqrt(no) / f, no / t.astrometric_n_obs_al[i], rel(v), c3[1], c3[2], c5[1], c5[2], length(v), madt), ','))
    i % 500 == 0 && flush(io)
end
close(io); println("done")
