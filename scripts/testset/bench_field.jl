# Cost of simulating field sources as their own targets (GaiaTwin image level, the test set's model).
#   julia --project=scripts/testset scripts/testset/bench_field.jl <inputs dir> <star id> [n sources]
# Times: the World, a first isolated source (builds its image tables), the same source again (tables cached), then
# n isolated sources of the cone at their own colours (tables built as needed), reporting per-source wall time and
# the image-table count.
include(joinpath(@__DIR__, "simulate.jl"))

function main(args)
    indir = args[1]; sid = parse(Int, args[2]); n = length(args) >= 3 ? parse(Int, args[3]) : 20
    GTw.PSF2D_MAX[] = 18000
    S = Arrow.Table(joinpath(indir, "host_scanlaw.arrow"))
    mp = readlines(joinpath(indir, "scanlaw_map.csv")); mh = split(mp[1], ',')
    scan_of = Dict(parse(Int, split(l, ',')[1]) => parse(Int64, split(l, ',')[findfirst(==("scan_source_id"), mh)]) for l in mp[2:end])
    rr = findall(==(scan_of[sid]), S.source_id)
    rr = rr[unique(i -> S.epoch[rr[i]], eachindex(rr))]
    o = sortperm(S.epoch[rr]); rr = rr[o]
    ep = Float64.(S.epoch[rr]); ψ = Float64.(S.scan_pos_angle[rr]); fal = Float64.(S.parallax_factor_al[rr])
    fov = Int.(S.fov[rr]) .+ 1
    T = length(ep)
    tr = GTw.Transits(ep .+ 2400000.5, ψ, fal)
    t = @elapsed W = load_world()
    println("world $(round(t; digits = 1)) s; $T transits")
    F = Arrow.Table(joinpath(indir, "field.arrow"))
    fr = findall(==(sid), F.star_id)
    G = [x === missing ? NaN : Float64(x) for x in F.phot_g_mean_mag[fr]]
    BP = [x === missing ? NaN : Float64(x) for x in F.phot_bp_mean_mag[fr]]
    RP = [x === missing ? NaN : Float64(x) for x in F.phot_rp_mean_mag[fr]]
    teff(bp, rp) = (c = isfinite(bp) && isfinite(rp) ? bp - rp : 1.0; clamp(10^(3.999 - 0.654c + 0.709c^2 - 0.316c^3), 2800.0, 10000.0))
    ok = findall(isfinite, G)
    println("cone of star $sid: $(length(fr)) sources, $(length(ok)) with G; G quantiles ", round.(quantile(G[ok], [0.1, 0.5, 0.9]); digits = 2))
    function one(Gs, te, seed)
        scene = GTw.PairScene(Gs, 25.0, zeros(T), zeros(T); beta_m = 0.0, teff = (te, 5800.0), logg = (4.5, 4.5), a0 = 0.0)
        GTw.simulate(W.m, tr, scene; seed, fov)
    end
    k = ok[1]
    t1 = @elapsed one(G[k], teff(BP[k], RP[k]), 1)
    n1 = length(GTw._PSF2D_CACHE)
    t2 = @elapsed one(G[k], teff(BP[k], RP[k]), 2)
    println("first source G $(round(G[k]; digits = 2)): $(round(t1; digits = 1)) s ($n1 tables), again $(round(t2; digits = 2)) s")
    ts = Float64[]
    for (j, k) in enumerate(ok[2:min(n + 1, length(ok))])
        nb = length(GTw._PSF2D_CACHE)
        tj = @elapsed one(G[k], teff(BP[k], RP[k]), 10 + j)
        push!(ts, tj)
        println("  G $(round(G[k]; digits = 2)) Teff $(round(teff(BP[k], RP[k]))): $(round(tj; digits = 2)) s, new tables $(length(GTw._PSF2D_CACHE) - nb)")
        flush(stdout)
    end
    println("median $(round(median(ts); digits = 2)) s; cache $(length(GTw._PSF2D_CACHE)) tables")
    # cached-only cost: the same sources again
    ts2 = [@elapsed(one(G[k], teff(BP[k], RP[k]), 100 + j)) for (j, k) in enumerate(ok[2:min(n + 1, length(ok))])]
    println("cached: median $(round(median(ts2); digits = 3)) s, mean $(round(mean(ts2); digits = 3)) s")
    # a bright source (2-D windows)
    tb = @elapsed one(11.0, 5000.0, 7); tb2 = @elapsed one(11.0, 5000.0, 8)
    println("G 11 source: $(round(tb; digits = 1)) s, again $(round(tb2; digits = 2)) s")
end
main(ARGS)
