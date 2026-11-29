# Twins experiment (F3): drift-scan shear. Truth 2-D PSF
# smeared along the per-transit tilted line; the IPD fits an untilted template
# (DR3). Part 1: a direct point-symmetry check on synthetic near-twins. Part 2:
# the ladder twins (ΔG < 1, ρ < 0.1″; also ΔG ≤ 0.5) and singles, as twins_lsf.jl.
#   GT_ROOT=<repo> GAIATWIN_DATA=... julia --project=scripts scripts/twins_shear.jl
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])

base = rung2_ref()
mk(scale) = GTr.with(base; ipd = GTr.WatershedIPD(kappa = base.ipd.kappa, eta = base.ipd.eta, weights = :data,
                                                  shear_scale = scale))
# ---- part 1: point symmetry, ρ_AL = 0 and ρ_AC = 60 mas (pure AC separation), G = 9
println("part 1: per-transit AL centroid scatter (mas) for a pair separated across scan, 200 transits")
for dG in (0.0, 0.25, 0.5, 1.0), scale in (0.0, 1.0, 5.0)
    m = mk(scale)
    c, _ = ccd_observations(m.ipd, m.optics, m.detector, m.windows, 9.0, dG, fill(0.0, 200), fill(60.0, 200); seed = 3)
    tm = vec(sum(c; dims = 1)) ./ size(c, 1)
    μ = sum(tm) / length(tm)
    println("  ΔG=$dG shear×$scale: transit-mean AL centroid rms $(round(sqrt(sum(abs2, tm .- μ) / length(tm)); digits = 3))")
end

# ---- part 2: ladder twins and singles
u = Arrow.Table(joinpath(DATA, "ueva_sample.arrow"))
function twins_median(m, dGmax)
    tw = [i for i in eachindex(u.kind) if u.dG_mist[i] <= dGmax && u.rho[i] < 0.1 && haskey(SCAN_ASTRO, u.gaia_source_id[i])]
    ex = fill(NaN, length(tw)); ob = fill(NaN, length(tw))
    @threads for k in eachindex(tw)
        i = tw[k]; tr = SCAN_ASTRO[u.gaia_source_id[i]]
        length(tr) < 8 && continue
        qm = coalesce(u.q_mist[i], NaN); q = isfinite(qm) ? qm : mlr_q(u.dG_mist[i])
        dE, dN = offsets(u, i, tr)
        sim = simulate(m, tr, PairScene(u.G[i], u.dG_mist[i], dE, dN; beta_m = q / (1 + q)); seed = u.gaia_source_id[i] % 2^31)
        a = aggregate(m, tr, sim; N = u.astrometric_n_good_obs_al_dr3[i], NF = u.astrometric_matched_transits_dr3[i],
                      noise = (u.sig_AL[i], u.sig_att_radec[i], u.sig_cal[i]), G = u.G[i], seed = 3)
        ex[k] = log10(clamp(a.ueva_excess, 1e-6, Inf))
        ob[k] = log10(clamp(u.ueva_obs[i] - u.mu_single[i], 1e-6, Inf))
    end
    return nanmedian(ex), nanmedian(ob), count(!isnan, ex)
end
function singles_rel(m; nmax = 300)
    it = Arrow.Table(joinpath(DATA, "iso_sample.arrow"))
    idx = [i for i in eachindex(it.G) if haskey(SCAN_ASTRO, it.gaia_source_id[i])][1:nmax]
    r = fill(NaN, length(idx))
    @threads for q in eachindex(idx)
        i = idx[q]; tr = SCAN_ASTRO[it.gaia_source_id[i]]
        length(tr) < 8 && continue
        sim = simulate(m, tr, PairScene(tr, it.G[i], 30.0, 0.0, 0.0); seed = it.gaia_source_id[i] % 2^31)
        N, NF = it.astrometric_n_good_obs_al_dr3[i], it.astrometric_matched_transits_dr3[i]
        a = aggregate(m, tr, sim; N, NF, noise = (it.sig_AL[i], it.sig_att_radec[i], it.sig_cal[i]), G = it.G[i], seed = 7)
        r[q] = a.ueva_excess / ueva_single(N, NF, it.sig_AL[i], it.sig_att_radec[i], it.sig_cal[i])[1]
    end
    return nanmedian(r)
end
out = open(joinpath(R, "out", "twins_shear.csv"), "w")
println(out, "shear_scale,twins_dG1_model,twins_dG1_dr3,n1,twins_dG05_model,twins_dG05_dr3,n05,singles_rel")
for scale in (0.0, 1.0, 3.0, 10.0)
    m = mk(scale)
    a1 = twins_median(m, 1.0); a05 = twins_median(m, 0.5); sr = singles_rel(m)
    line = join((scale, round(a1[1]; digits = 2), round(a1[2]; digits = 2), a1[3],
                 round(a05[1]; digits = 2), round(a05[2]; digits = 2), a05[3], round(sr; digits = 3)), ',')
    println(line); println(out, line); flush(out); flush(stdout)
end
close(out)
