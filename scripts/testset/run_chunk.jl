# Simulate a chunk of test-set stars.
#
#   julia +1.12.6 --project=scripts/testset scripts/testset/run_chunk.jl <inputs dir> <out dir> <chunk> <n chunks> [seed=20261126] [star ids...]
#
# <inputs dir> holds truth_hosts.arrow, truth_companions.arrow, host_scanlaw.arrow (extract_scanlaw.jl),
# scanlaw_map.csv (scanlaw_match.py), hosts_dr3.arrow (select_hosts.py) and field.arrow (field_to_arrow.py).
# Stars are sorted by host Teff and cut into contiguous chunks (stars of a chunk share GaiaTwin image tables).
# Writes <out>/stars_<chunk>.arrow (one row per star), cands_<chunk>.arrow (catalogue entries: resolved companions
# and field sources, observables only), candtruth_<chunk>.arrow (their origin and truth), outcomes_<chunk>.arrow (per
# companion: detections, resolved), fieldout_<chunk>.arrow (per field source of the cone: truth used, detections,
# catalogue outcome), hosttruth_<chunk>.arrow (truth-side bookkeeping of the host) and a log line per star.
# Threads (julia -t N) share GaiaTwin's image tables and simulate the cone's catalogue sources in parallel.
# Resumable: a finished chunk (its stars file exists) is skipped. Optional trailing star ids restrict the chunk.
include(joinpath(@__DIR__, "simulate.jl"))

# GaiaTwin's commit: git where the checkout has its repository, else the COMMIT file written when the tree was copied
twin_commit() = isdir(joinpath(pkgdir(GTw), ".git")) || isfile(joinpath(pkgdir(GTw), ".git")) && success(`git -C $(pkgdir(GTw)) rev-parse HEAD`) ?
    strip(read(`git -C $(pkgdir(GTw)) rev-parse --short HEAD`, String)) : strip(read(joinpath(@__DIR__, "COMMIT"), String))

cols(rows) = (; (k => [getproperty(x, k) for x in rows] for k in keys(first(rows)))...)

"""
    star_loader(indir) -> (; H, F, inputs_of)

The truth hosts `H`, the field table `F` and `inputs_of(sid) -> (host, crows, scan, field)`, a star's inputs to
`simulate_star` / `star_cone` from <inputs dir>.
"""
function star_loader(indir)
    H = Arrow.Table(joinpath(indir, "truth_hosts.arrow")); C = Arrow.Table(joinpath(indir, "truth_companions.arrow"))
    D = Arrow.Table(joinpath(indir, "hosts_dr3.arrow"))
    dr3 = Dict(Int(D.star_id[i]) => i for i in eachindex(D.star_id))
    F = Arrow.Table(joinpath(indir, "field.arrow"))
    # scan law
    mp = readlines(joinpath(indir, "scanlaw_map.csv")); mh = split(mp[1], ',')
    scan_of = Dict(parse(Int, split(l, ',')[1]) => parse(Int64, split(l, ',')[findfirst(==("scan_source_id"), mh)]) for l in mp[2:end])
    S = Arrow.Table(joinpath(indir, "host_scanlaw.arrow"))
    ssrc = collect(Int64, S.source_id)
    rows_of = Dict{Int64,Vector{Int}}()
    for (i, s) in enumerate(ssrc); push!(get!(rows_of, s, Int[]), i); end
    frows = Dict{Int,Vector{Int}}()
    for (i, s) in enumerate(F.star_id); push!(get!(frows, Int(s), Int[]), i); end
    hrow = Dict(Int(H.star_id[i]) => i for i in eachindex(H.star_id))
    crows_of = Dict{Int,Vector{Int}}()
    for (i, s) in enumerate(C.star_id); push!(get!(crows_of, Int(s), Int[]), i); end
    # v3: every host's own transits from the attitude (scanlaw_v3.jl), with the time at Gaia and the fetch row (pid)
    v3dir = get(ENV, "TESTSET_V3_DIR", "")
    V3 = isempty(v3dir) ? nothing : Arrow.Table(joinpath(v3dir, "scanlaw_v3.arrow"))
    v3rows = Dict{Int,Vector{Int}}()
    V3 === nothing || for (i, s) in enumerate(V3.star_id); push!(get!(v3rows, Int(s), Int[]), i); end
    function inputs_of(sid)
        i = hrow[sid]
        host = (; (k => getproperty(H, k)[i] for k in propertynames(H))...)
        j = dr3[sid]
        g23 = D.sig_AL[j]
        host = merge(host, (; sig_AL = g23 === missing ? NaN : Float64(g23),
            sig_att = D.sig_att_radec[j] === missing ? NaN : Float64(D.sig_att_radec[j]),
            sig_cal = D.sig_cal[j] === missing ? NaN : Float64(D.sig_cal[j])))
        cr = [(; (k => getproperty(C, k)[r] for k in propertynames(C))...) for r in get(crows_of, sid, Int[])]
        if V3 === nothing
            rr = rows_of[scan_of[sid]]
            # the Epochalypse rows of 6 scan-law sources repeat some epochs exactly (56 rows): one transit per epoch is kept
            rr = rr[unique(i -> S.epoch[rr[i]], eachindex(rr))]
            scan = (; epoch = S.epoch[rr], scan_pos_angle = S.scan_pos_angle[rr], parallax_factor_al = S.parallax_factor_al[rr], fov = S.fov[rr])
        else
            rr = v3rows[sid]
            scan = (; epoch = V3.epoch[rr], scan_pos_angle = V3.scan_pos_angle[rr], parallax_factor_al = V3.parallax_factor_al[rr],
                    fov = Int.(V3.fov[rr]) .- 1, t_gaia = V3.t_gaia[rr], pid = rr .- 1)   # fov 0/1 as the v1 files
        end
        fr = get(frows, sid, Int[])
        g(k) = [x === missing ? NaN : Float64(x) for x in getproperty(F, k)[fr]]
        field = (; source_id = collect(Int64, F.source_id[fr]), ra = g(:ra), dec = g(:dec), dist_deg = g(:dist_deg),
            parallax = g(:parallax), parallax_error = g(:parallax_error), pmra = g(:pmra), pmdec = g(:pmdec),
            pmra_error = g(:pmra_error), pmdec_error = g(:pmdec_error), ra_error = g(:ra_error), dec_error = g(:dec_error),
            ra_dec_corr = g(:ra_dec_corr), ra_parallax_corr = g(:ra_parallax_corr), ra_pmra_corr = g(:ra_pmra_corr),
            ra_pmdec_corr = g(:ra_pmdec_corr), dec_parallax_corr = g(:dec_parallax_corr), dec_pmra_corr = g(:dec_pmra_corr),
            dec_pmdec_corr = g(:dec_pmdec_corr), parallax_pmra_corr = g(:parallax_pmra_corr),
            parallax_pmdec_corr = g(:parallax_pmdec_corr), pmra_pmdec_corr = g(:pmra_pmdec_corr), G = g(:phot_g_mean_mag),
            G_foe = g(:phot_g_mean_flux_over_error), BP = g(:phot_bp_mean_mag), RP = g(:phot_rp_mean_mag), ruwe = g(:ruwe),
            excess_noise = g(:astrometric_excess_noise))
        return host, cr, scan, field
    end
    return (; H, F, inputs_of)
end

function main(args)
    indir, out = args[1], args[2]
    chunk, nchunk = parse(Int, args[3]), parse(Int, args[4])
    seed = length(args) >= 5 ? parse(Int, args[5]) : 20261126
    only = length(args) >= 6 ? Set(parse.(Int, args[6:end])) : nothing
    mkpath(out)
    tag = lpad(chunk, 4, '0')
    fstars = joinpath(out, "stars_$tag.arrow")
    isfile(fstars) && (println("chunk $chunk done already"); return)
    GTw.PSF2D_MAX[] = parse(Int, get(ENV, "GAIATWIN_PSF2D_MAX", "12000"))
    L = star_loader(indir)
    H = L.H; F = L.F
    # star order: by host Teff, in contiguous blocks (a chunk's stars share image tables: GaiaTwin puts Teff on a 200 K
    # grid and builds ~400 tables per grid node)
    ids = Int.(H.star_id)
    o = sortperm(collect(Float64, H.Teff))
    # TS_IDS_FILE: chunk only these stars (a stage of the run; whitespace-separated star ids)
    if haskey(ENV, "TS_IDS_FILE")
        keep = Set(parse.(Int, split(read(ENV["TS_IDS_FILE"], String))))
        o = [k for k in o if ids[k] in keep]
    end
    n = length(o)
    # v2: contiguous blocks of equal expected cost (a host ~10 s, a cone source ~0.1 s; field rows counted below)
    nf = Dict{Int,Int}()
    for s in F.star_id; nf[Int(s)] = get(nf, Int(s), 0) + 1; end
    # TS_COST_FILE (csv star_id,cost): the expected cost per star instead (e.g. from the catalogue sizes of an earlier
    # build: a fetched cone can be far wider than the cone the interim sizes)
    if haskey(ENV, "TS_COST_FILE")
        cl = readlines(ENV["TS_COST_FILE"])
        cost = Dict(parse(Int, split(l, ',')[1]) => parse(Float64, split(l, ',')[2]) for l in cl[2:end])
        w = [get(cost, ids[o[k]], 10.0 + 0.1 * get(nf, ids[o[k]], 0)) for k in 1:n]
    else
        w = [10.0 + 0.1 * get(nf, ids[o[k]], 0) for k in 1:n]
    end
    cw = cumsum(w) ./ sum(w)
    mine = [ids[o[k]] for k in 1:n if chunk / nchunk < cw[k] - w[k] / 2 / sum(w) <= (chunk + 1) / nchunk]
    only === nothing || (mine = [i for i in ids if i in only])
    W = load_world()
    println("chunk $chunk/$nchunk: $(length(mine)) stars; GaiaTwin $(twin_commit()), image-table cache $(GTw.PSF2D_MAX[])"); flush(stdout)
    srows = NamedTuple[]; crow = NamedTuple[]; orow = NamedTuple[]; trow = NamedTuple[]; frow = NamedTuple[]; hrow_ = NamedTuple[]
    # stars run concurrently (one task each; a star's cone sources are threaded inside simulate_star), at most
    # MAX_STARS at a time, so the serial host passes of many stars fill the cores
    res = Vector{Any}(nothing, length(mine))
    sem = Base.Semaphore(parse(Int, get(ENV, "TS_MAX_STARS", string(max(1, Threads.nthreads())))))
    lk = ReentrantLock()
    @sync for (js, sid) in enumerate(mine)
      Threads.@spawn Base.acquire(sem) do
       try
        host, cr, scan, field = L.inputs_of(sid)
        r = simulate_star(W, host, cr, scan, field; seed)
        res[js] = r
        println("star $sid: G $(round(r.star.G; digits = 2)), $(r.star.n_transits) transits, $(length(cr)) companions, ",
                "$(r.htruth.n_img_neighbours) in image, $(count(o -> o.resolved, r.comp_out)) resolved, $(length(r.star.rvs_epoch)) RVS transits ",
                "($(count(==("double"), r.star.rvs_fate)) double), cone $(round(r.star.cone_radius_mas / 1000; digits = 1))″ with ",
                "$(r.htruth.n_field_in_cone) field sources ($(r.htruth.n_field_comoving_removed) co-moving removed), $(length(r.cands)) catalogue entries, ",
                "$(round(r.timing.total; digits = 1)) s (host $(round(r.timing.host; digits = 1)) s), cache $(length(GTw._PSF2D_CACHE)), threads $(Threads.nthreads())")
        flush(stdout)
       catch e
        lock(lk) do
            println("ERROR star $sid: ", sprint(showerror, e, catch_backtrace())[1:min(end, 3000)]); flush(stdout)
        end
       end
      end
    end
    failed = [sid for (js, sid) in enumerate(mine) if res[js] === nothing]
    isempty(failed) || println("FAILED stars: ", join(failed, " "))
    for r in res
        r === nothing && continue
        push!(srows, r.star)
        append!(crow, r.cands); append!(orow, r.comp_out); append!(trow, r.cand_truth); append!(frow, r.field_out); push!(hrow_, r.htruth)
    end
    isempty(crow) || Arrow.write(joinpath(out, "cands_$tag.arrow"), cols(crow))
    isempty(trow) || Arrow.write(joinpath(out, "candtruth_$tag.arrow"), cols(trow))
    isempty(orow) || Arrow.write(joinpath(out, "outcomes_$tag.arrow"), cols(orow))
    isempty(frow) || Arrow.write(joinpath(out, "fieldout_$tag.arrow"), cols(frow))
    Arrow.write(joinpath(out, "hosttruth_$tag.arrow"), cols(hrow_))
    Arrow.write(fstars * ".tmp", cols(srows)); mv(fstars * ".tmp", fstars)
    println("chunk $chunk written: $(length(srows)) stars")
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
