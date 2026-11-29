# Twins experiment (F3): sensitivity of the twins' UEVA to the photocentre-wobble
# amplitude ∝ |β_m − β_f|, which near q ≈ 1 depends sharply on the ΔG and mass
# labels (ORB6 gives ΔV, often estimated; MIST maps it to ΔG and q). The model
# keeps each pair's orbit and perturbs the labels: (a) Gaussian ΔG errors of σ
# mag at fixed q; (b) q drawn from the MIST relation of the perturbed ΔG.
#   GT_ROOT=<repo> GAIATWIN_DATA=... julia --project=scripts scripts/twins_labels.jl
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])

u = Arrow.Table(joinpath(DATA, "ueva_sample.arrow"))
tw = [i for i in eachindex(u.kind) if u.dG_mist[i] <= 1.0 && u.rho[i] < 0.1 && haskey(SCAN_ASTRO, u.gaia_source_id[i])]
obs = nanmedian([log10(clamp(u.ueva_obs[i] - u.mu_single[i], 1e-6, Inf)) for i in tw])
m = rung2_ref()
out = open(joinpath(R, "out", "twins_labels.csv"), "w")
println(out, "sigma_dG,q_follows,median_log_excess_model,median_log_excess_dr3,n")
println("twins: $(length(tw)), DR3 median log excess $(round(obs; digits = 2))")
for (σ, qf) in ((0.0, false), (0.3, false), (0.5, false), (0.3, true), (0.5, true))
    ex = fill(NaN, length(tw))
    @threads for k in eachindex(tw)
        i = tw[k]; tr = SCAN_ASTRO[u.gaia_source_id[i]]
        length(tr) < 8 && continue
        rng = GTr.keyed_rng(u.gaia_source_id[i], :label_jitter)
        dG = abs(u.dG_mist[i] + σ * randn(rng))
        q = qf ? mlr_q(dG) : coalesce(u.q_mist[i], mlr_q(u.dG_mist[i]))
        isfinite(q) || (q = mlr_q(u.dG_mist[i]))
        dE, dN = offsets(u, i, tr)
        sim = simulate(m, tr, PairScene(u.G[i], dG, dE, dN; beta_m = q / (1 + q)); seed = u.gaia_source_id[i] % 2^31)
        a = aggregate(m, tr, sim; N = u.astrometric_n_good_obs_al_dr3[i], NF = u.astrometric_matched_transits_dr3[i],
                      noise = (u.sig_AL[i], u.sig_att_radec[i], u.sig_cal[i]), G = u.G[i], seed = 3)
        ex[k] = log10(clamp(a.ueva_excess, 1e-6, Inf))
    end
    line = join((σ, qf, round(nanmedian(ex); digits = 2), round(obs; digits = 2), count(!isnan, ex)), ',')
    println(line); println(out, line); flush(stdout)
end
close(out)
