# Per-star astrometric excess of the twin subset (dG <= 1, rho < 0.1 arcsec) for the default rung2_wfe, equal spectra.
#   GT_ROOT=<repo> GAIATWIN_DATA=... julia --project=<repo>/scripts twin_subset.jl <out.csv>
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
# MODEL: default | old (single broad AC Gaussian, kappa 14.46) | ccdcoma (asymmetry varying +-60 % across the strips)
#        | fieldcoma (also +-40 % across three CCD-row classes) | any "key=value,key=value" list of rung2_wfe keywords
const MODEL = get(ENV, "MODEL", "default")
m = MODEL == "default" ? rung2_wfe() :
    MODEL == "old" ? rung2_wfe(sigma_ac = 322.0, ac_wing_frac = 0.0, kappa = 14.46) :
    MODEL == "ccdcoma" ? rung2_wfe(ccd_coma = 0.6) :
    startswith(MODEL, "lag") ? rung2_wfe(time_defocus = 15.0, template = DPACTemplate(lag = parse(Float64, MODEL[4:end]))) :
    MODEL == "bf" ? rung2_wfe(effects = CCDEffects(bf_al = 3e-7, bf_ac = 1e-7)) :
    MODEL == "bf_cti" ? rung2_wfe(effects = CCDEffects(bf_al = 3e-7, bf_ac = 1e-7, cti_traps = 30.0)) :
    MODEL == "time" ? rung2_wfe(time_defocus = 15.0) :
    MODEL == "time_frozen" ? rung2_wfe(time_defocus = 15.0, template = DPACTemplate(time = false)) :
    MODEL == "fieldcoma" ? rung2_wfe(ccd_coma = 0.6, row_coma = 0.4, n_rows = 3) :
    rung2_wfe(; (Symbol(strip(a)) => (x = tryparse(Int, strip(b)); x === nothing ? parse(Float64, strip(b)) : x) for (a, b) in (split(kv, '=') for kv in split(MODEL, ',')))...)
println("model ", get(ENV, "MODEL", "default"), ", colours ", sed_source())
u = Arrow.Table(joinpath(DATA, "ueva_sample.arrow"))
open(ARGS[1], "w") do io
    println(io, "seed_offset,gaia_source_id,rho,dG,G,n_transits,ueva_excess,n_bad,n_obs,n_fov1,ueva_obs_minus_mu")
    for off in 0:9, i in eachindex(u.kind)
        (u.dG_mist[i] <= 1.0 && u.rho[i] < 0.1) || continue
        tr = get(SCAN_ASTRO, u.gaia_source_id[i], nothing)
        (tr === nothing || length(tr) < 8) && continue
        dE, dN = offsets(u, i, tr)
        qm = coalesce(u.q_mist[i], NaN); q = isfinite(qm) ? qm : mlr_q(u.dG_mist[i])
        sim = simulate(m, tr, PairScene(u.G[i], u.dG_mist[i], dE, dN; beta_m = q / (1 + q)); seed = (u.gaia_source_id[i] + off) % 2^31)
        N, NF = u.astrometric_n_good_obs_al_dr3[i], u.astrometric_matched_transits_dr3[i]
        a = aggregate(m, tr, sim; N, NF, noise = (u.sig_AL[i], u.sig_att_radec[i], u.sig_cal[i]), G = u.G[i], seed = (u.gaia_source_id[i] + off) % 2^31)
        nf1 = hasproperty(sim, :fov) ? count(==(1), sim.fov) : -1
        println(io, join((off, u.gaia_source_id[i], u.rho[i], u.dG_mist[i], u.G[i], length(tr), a.ueva_excess, a.n_bad, a.n_obs, nf1, u.ueva_obs[i] - u.mu_single[i]), ','))
    end
end
println("done")
