# Twins experiment (F3): does a CTI-like asymmetric, per-CCD
# true LSF, fitted with the symmetric template, give the near-equal pairs below
# 0.1″ their missing UEVA? Scores rung2_ref with the asymmetry switched on, on
# R1 (flags), R2 (UEVA: regime and twins) and singles (isolated controls run
# through the full IPD + AGIS: their UEVA excess must stay ≈ 0).
#   GT_ROOT=<repo> GAIATWIN_DATA=... julia --project=scripts scripts/twins_lsf.jl
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])

function singles_excess(m; nmax = 400)
    it = Arrow.Table(joinpath(DATA, "iso_sample.arrow"))
    idx = [i for i in eachindex(it.G) if haskey(SCAN_ASTRO, it.gaia_source_id[i])][1:nmax]
    ex = fill(NaN, length(idx))
    @threads for q in eachindex(idx)
        i = idx[q]; tr = SCAN_ASTRO[it.gaia_source_id[i]]
        length(tr) < 8 && continue
        sim = simulate(m, tr, PairScene(tr, it.G[i], 30.0, 0.0, 0.0); seed = it.gaia_source_id[i] % 2^31)
        NF = it.astrometric_matched_transits_dr3[i]
        a = aggregate(m, tr, sim; N = it.astrometric_n_good_obs_al_dr3[i], NF,
                      noise = (it.sig_AL[i], it.sig_att_radec[i], it.sig_cal[i]), G = it.G[i], seed = 7)
        ex[q] = a.ueva_excess
    end
    return nanmedian(ex), nanmedian(ex ./ [ueva_single(it.astrometric_n_good_obs_al_dr3[i], it.astrometric_matched_transits_dr3[i],
                                                          it.sig_AL[i], it.sig_att_radec[i], it.sig_cal[i])[1] for i in idx])
end

base = rung2_ref()
out = open(joinpath(R, "out", "twins_lsf.csv"), "w")
println(out, "asym,scale_mas,R1,R2_regime,R2_twins,twin_med_log_model,twin_med_log_dr3,singles_excess_med,singles_rel_med")
for (a, λ) in ((0.0, GTr.PIX_AL), (0.05, GTr.PIX_AL), (0.1, GTr.PIX_AL), (0.2, GTr.PIX_AL), (0.4, GTr.PIX_AL), (0.1, 3GTr.PIX_AL))
    ipd = GTr.WatershedIPD(kappa = base.ipd.kappa, eta = base.ipd.eta, weights = :data, lsf_asym = a, lsf_scale = λ)
    m = GTr.with(base; ipd)
    rows = score_r1r2(per_star(m))
    tw = [r for r in rows if startswith(r.key, "R2|twins")]
    sx, sr = singles_excess(m)
    line = join((a, λ, counts(rows, "R1|"), counts(rows, "R2|regime"), counts(rows, "R2|twins"),
                 round(nanmedian([r.model for r in tw]); digits = 3), round(nanmedian([r.dr3 for r in tw]); digits = 3),
                 round(sx; sigdigits = 3), round(sr; sigdigits = 3)), ',')
    println(line); println(out, line); flush(out); flush(stdout)
end
close(out)
