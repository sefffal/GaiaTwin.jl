# Both flux tests in one pass for a model variant: per-star robust scatter (P1-robust: DR3's published error x sqrt(n)
# tracks 1.15 x the MAD-based sd of the per-transit ln flux) and the 2psi flux harmonic (H1).
#   GT_ROOT=<repo> GAIATWIN_DATA=... MODEL=<name> julia --project=scripts scripts/rung2/flux_tests.jl <out.csv>
# MODEL as in twin_seeds.jl (default, data, fieldcoma, time, lagX, bf, bf_cti, gvpu, all, or "key=value,...").
using GaiaTwin, Test, Arrow, Random, Statistics
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
include(joinpath(R, "harmonic_scores.jl"))
const MODEL = get(ENV, "MODEL", "default")
const FX = CCDEffects(bf_al = 3e-7, bf_ac = 1e-7, cti_traps = 30.0)
m = MODEL == "default" ? rung2_wfe() :
    MODEL == "data" ? rung2_wfe(weights = :data) :
    MODEL == "fieldcoma" ? rung2_wfe(ccd_coma = 0.6, row_coma = 0.4, n_rows = 3) :
    MODEL == "time" ? rung2_wfe(time_defocus = 15.0) :
    startswith(MODEL, "lag") ? rung2_wfe(time_defocus = 15.0, template = DPACTemplate(lag = parse(Float64, MODEL[4:end]))) :
    MODEL == "bf" ? rung2_wfe(effects = CCDEffects(bf_al = 3e-7, bf_ac = 1e-7)) :
    MODEL == "bf_cti" ? rung2_wfe(effects = FX) :
    MODEL == "gvpu" ? rung2_wfe(effects = CCDEffects(gvpu_sigma = 0.1, gvpu_sigma_sat = 0.3)) :
    MODEL == "all" ? rung2_wfe(ccd_coma = 0.6, row_coma = 0.4, n_rows = 3, time_defocus = 15.0, template = DPACTemplate(lag = 0.1),
                               effects = CCDEffects(bf_al = 3e-7, bf_ac = 1e-7, cti_traps = 30.0, gvpu_sigma = 0.1, gvpu_sigma_sat = 0.3)) :
    rung2_wfe(; (Symbol(strip(a)) => (x = tryparse(Int, strip(b)); x === nothing ? parse(Float64, strip(b)) : x) for (a, b) in (split(kv, '=') for kv in split(MODEL, ',')))...)
println("model ", MODEL, ", colours ", GTr.sed_source()); flush(stdout)
t = Arrow.Table(joinpath(DATA, "ipd_sample.arrow")); ph = Arrow.Table(joinpath(DATA, "phot_dr3.arrow"))
phi = Dict(ph.gaia_source_id[k] => k for k in eachindex(ph.gaia_source_id))
io = open(ARGS[1], "w"); println(io, "gaia_source_id,kind,G,dG,rho,obs_rel,obs_A,mod_mad,mod_A,mod_plain")
for i in eachindex(t.kind)
    k = get(phi, t.gaia_source_id[i], 0); k == 0 && continue
    f, e, no = coalesce(ph.phot_g_mean_flux[k], NaN), coalesce(ph.phot_g_mean_flux_error[k], NaN), coalesce(ph.phot_g_n_obs[k], 0)
    (isfinite(f) && isfinite(e) && no > 10) || continue
    tr = get(SCAN_ASTRO, t.gaia_source_id[i], nothing); (tr === nothing || length(tr) < 8) && continue
    seed = t.gaia_source_id[i] % 2^31
    if t.kind[i] == "isolated"
        gf = simulate(m, tr, PairScene(t.G[i], 30.0, zeros(length(tr)), zeros(length(tr))); seed).ccd_g_flux
    else
        (ismissing(t.dG_mist[i]) || !isfinite(t.dG_mist[i])) && continue
        dE, dN = offsets(t, i, tr)
        gf = simulate(m, tr, PairScene(t.G[i], t.dG_mist[i], dE, dN); seed).ccd_g_flux
    end
    v = [x for x in vec(gf) if isfinite(x) && x > 0]; length(v) > 20 || continue
    tm = filter(isfinite, [mean(filter(x -> isfinite(x) && x > 0, gf[:, c])) for c in axes(gf, 2)])
    madt = 1.15 * 1.4826 * median(abs.(log.(tm) .- median(log.(tm))))
    println(io, join((t.gaia_source_id[i], t.kind[i], t.G[i], coalesce(t.dG_mist[i], NaN), coalesce(t.rho[i], NaN), e * sqrt(no) / f,
                      coalesce(ph.ipd_gof_harmonic_amplitude[k], NaN), madt, flux_harmonic(gf, tr.psi), std(v) / mean(v)), ','))
    i % 500 == 0 && flush(io)
end
close(io); println("done")
