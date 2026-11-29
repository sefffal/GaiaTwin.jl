# F1: per-transit G flux of pairs against geometry, for the stars with DR3 epoch photometry.
# Writes the model's transit-mean ln flux with (rho_AL, rho_AC) for every DR3-window transit of each pair, to be
# compared with DR3 `g_transit_flux` (rung2/epoch_phot/per_transit_flux_pairs.parquet) by flux_capture_compare.py.
#   GT_ROOT=<repo> GAIATWIN_DATA=... MODEL=<name or key=value,...> julia --project=scripts scripts/rung2/flux_capture.jl <ids.csv> <out.csv>
using GaiaTwin, Test, Arrow, Random, Statistics
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
const MODEL = get(ENV, "MODEL", "default")
m = MODEL == "default" ? rung2_wfe() :
    rung2_wfe(; (Symbol(strip(a)) => (x = tryparse(Int, strip(b)); x === nothing ? parse(Float64, strip(b)) : x) for (a, b) in (split(kv, '=') for kv in split(MODEL, ',')))...)
ids = Set(parse.(Int, filter(!isempty, readlines(ARGS[1]))))
t = Arrow.Table(joinpath(DATA, "ipd_sample.arrow"))
io = open(ARGS[2], "w"); println(io, "sid,G,dG,rho,ral,rac,lnf,flag")
for i in eachindex(t.kind)
    (t.kind[i] == "pair" && t.gaia_source_id[i] in ids) || continue
    (ismissing(t.dG_mist[i]) || !isfinite(t.dG_mist[i])) && continue
    tr = get(SCAN_ASTRO, t.gaia_source_id[i], nothing); (tr === nothing || length(tr) < 8) && continue
    dE, dN = offsets(t, i, tr)
    sim = simulate(m, tr, PairScene(t.G[i], t.dG_mist[i], dE, dN); seed = t.gaia_source_id[i] % 2^31)
    r = GTr.project_al.(dE, dN, tr.psi)
    for c in axes(sim.ccd_g_flux, 2)
        v = filter(x -> isfinite(x) && x > 0, sim.ccd_g_flux[:, c]); isempty(v) && continue
        println(io, join((t.gaia_source_id[i], t.G[i], t.dG_mist[i], t.rho[i], abs(r[c][1]), abs(r[c][2]), log(mean(v)), sim.p_mp[c]), ','))
    end
end
close(io); println("done")
