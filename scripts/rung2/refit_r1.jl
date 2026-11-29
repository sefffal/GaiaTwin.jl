# Joint refit, step 1: the across-scan width and the two watershed thresholds against R1
# (ipd_frac_multi_peak by separation and contrast), on every STRIDE-th sample star.
#   GT_ROOT=<repo> GAIATWIN_DATA=... STRIDE=2 julia --project=scripts scripts/rung2/refit_r1.jl <out.csv> [sigma_ac list] [kappa list] [eta list]
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
const STRIDE = parse(Int, get(ENV, "STRIDE", "2"))
list(i, d) = length(ARGS) >= i ? parse.(Float64, split(ARGS[i], ',')) : d
sacs = list(2, [100.0, 160.0, 220.0]); kappas = list(3, [14.46, 30.0, 60.0]); etas = list(4, [0.0068, 0.03, 0.08])
t = Arrow.Table(joinpath(DATA, "ipd_sample.arrow")); u = Arrow.Table(joinpath(DATA, "ueva_sample.arrow"))
n = length(t.kind); lab = t.dG_mist

function r1_rows(m)
    mp = fill(NaN, n)
    for i in 1:STRIDE:n
        tr = get(SCAN_ASTRO, t.gaia_source_id[i], nothing)
        (tr === nothing || length(tr) < 8) && continue
        seed = t.gaia_source_id[i] % 2^31
        if t.kind[i] == "isolated"
            _, fl = GTr.ccd_observations(m.ipd, m.optics, m.detector, m.windows, t.G[i], 30.0, zeros(length(tr)), zeros(length(tr)); seed)
        else
            dE, dN = offsets(t, i, tr)
            r = GTr.project_al.(dE, dN, tr.psi)
            _, fl = GTr.ccd_observations(m.ipd, m.optics, m.detector, m.windows, t.G[i], lab[i], first.(r), last.(r); seed)
        end
        mp[i] = 100 * count(fl) / length(fl)
    end
    ps = (; t, mp, lab, u, ex = fill(NaN, length(u.kind)), labu = u.dG_mist, fbad = Float64[], sang = Float64[], iso = nothing)
    iso = [mp[i] for i in 1:n if t.kind[i] == "isolated" && !isnan(mp[i])]
    return [r for r in score_r1r2(ps) if startswith(r.key, "R1|")], sum(iso) / max(length(iso), 1)
end

out = open(ARGS[1], "a")
println(out, "sigma_ac,kappa,eta,n_bins,n_pass,sum_d_over_tol,mean_model_minus_dr3,isolated_mp_pct,minutes"); flush(out)
for σ in sacs, κ in kappas, η in etas
    t0 = time()
    m0 = rung2_wfe(sigma_ac = σ, ac_rate = 765.0)
    ipd = GTr.WatershedIPD(; Dict{Symbol,Any}(f => getfield(m0.ipd, f) for f in fieldnames(typeof(m0.ipd)))..., kappa = κ, eta = η)
    rows, isomp = r1_rows(GTr.with(m0; ipd))
    np = count(r -> r.d <= r.tol, rows)
    println(out, join((σ, κ, η, length(rows), np, round(sum(r.d / r.tol for r in rows); digits = 2),
                       round(sum(r.model - r.dr3 for r in rows) / length(rows); digits = 2), round(isomp; digits = 2), round((time() - t0) / 60; digits = 1)), ','))
    flush(out)
end
close(out); println("done")
