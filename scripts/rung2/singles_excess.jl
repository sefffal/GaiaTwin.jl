# Single-star check for a model variant: astrometric excess of isolated stars run through the full fit and
# solution, as a fraction of the single-star expectation mu_single (must stay near the default's value).
#   GT_ROOT=<repo> GAIATWIN_DATA=... MODEL=<as twin_seeds.jl> julia --project=scripts scripts/rung2/singles_excess.jl [n stars]
using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
const MODELS = Dict("default" => () -> rung2_wfe(), "time" => () -> rung2_wfe(time_defocus = 15.0),
                    "time_frozen" => () -> rung2_wfe(time_defocus = 15.0, template = DPACTemplate(time = false)),
                    "lag0.3" => () -> rung2_wfe(time_defocus = 15.0, template = DPACTemplate(lag = 0.3)),
                    "lag0.5" => () -> rung2_wfe(time_defocus = 15.0, template = DPACTemplate(lag = 0.5)),
                    "lag0.7" => () -> rung2_wfe(time_defocus = 15.0, template = DPACTemplate(lag = 0.7)),
                    "bf" => () -> rung2_wfe(effects = CCDEffects(bf_al = 3e-7, bf_ac = 1e-7)),
                    "bf_cti" => () -> rung2_wfe(effects = CCDEffects(bf_al = 3e-7, bf_ac = 1e-7, cti_traps = 30.0)),
                    "bf_cti300" => () -> rung2_wfe(effects = CCDEffects(bf_al = 1e-6, bf_ac = 3e-7, cti_traps = 300.0)),
                    "halo5" => () -> rung2_wfe(halo = 0.05),
                    "time_frozen5" => () -> rung2_wfe(time_defocus = 5.0, template = DPACTemplate(time = false)))
it = Arrow.Table(joinpath(DATA, "iso_sample.arrow"))
nmax = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 400
idx = [i for i in eachindex(it.G) if haskey(SCAN_ASTRO, it.gaia_source_id[i]) && length(SCAN_ASTRO[it.gaia_source_id[i]]) >= 8][1:nmax]
for tag in split(get(ENV, "MODEL", "default"), ';')
    m = MODELS[tag](); ex = Float64[]; rel = Float64[]; bad = Float64[]
    for i in idx
        tr = SCAN_ASTRO[it.gaia_source_id[i]]
        sim = simulate(m, tr, PairScene(tr, it.G[i], 30.0, 0.0, 0.0); seed = it.gaia_source_id[i] % 2^31)
        N, NF = it.astrometric_n_good_obs_al_dr3[i], it.astrometric_matched_transits_dr3[i]
        a = aggregate(m, tr, sim; N, NF, noise = (it.sig_AL[i], it.sig_att_radec[i], it.sig_cal[i]), G = it.G[i], seed = 7)
        μ = ueva_single(N, NF, it.sig_AL[i], it.sig_att_radec[i], it.sig_cal[i])[1]
        push!(ex, a.ueva_excess); push!(rel, a.ueva_excess / μ); push!(bad, a.n_bad / a.n_obs)
    end
    println(tag, ": singles n=", length(ex), "  median excess ", round(nanmedian(ex); sigdigits = 3), " mas^2  median excess/mu_single ", round(nanmedian(rel); sigdigits = 3),
            "  p90 excess ", round(sort(ex)[round(Int, 0.9 * length(ex))]; sigdigits = 3), "  rejected ", round(100 * sum(bad) / length(bad); digits = 2), " %")
    flush(stdout)
end
println("done")
