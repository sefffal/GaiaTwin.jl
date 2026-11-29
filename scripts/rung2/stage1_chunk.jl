# Stage 1 of the scorecard (R1, R2, R4) as independent chunks with per-star rows flushed as they finish.
#   MODEL=<name> julia --project=scripts scripts/rung2/stage1_chunk.jl <out dir> r1 <k> <n>     ipd_sample chunk k of n (R1)
#   MODEL=<name> julia --project=scripts scripts/rung2/stage1_chunk.jl <out dir> r2 <k> <n>     ueva_sample chunk k of n (R2, R4)
#   MODEL=<name> julia --project=scripts scripts/rung2/stage1_chunk.jl <out dir> merge <out.csv>
# r2 chunks are contiguous in primary temperature, so a chunk needs only its own image tables. Each chunk appends
# to <out dir>/<part>_<k>of<n>.csv and skips stars already there (a rerun after a timeout resumes). `merge` rebuilds
# the per-star arrays and calls the same scoring function as the monolithic stage, so the numbers are identical.
using GaiaTwin, Test, Arrow, Random, Statistics
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])
const MODEL = get(ENV, "MODEL", "default")
const FXALL = CCDEffects(bf_al = 3e-7, bf_ac = 1e-7, cti_traps = 30.0, gvpu_sigma = 0.05, gvpu_sigma_sat = 0.3)
m = MODEL == "default" ? rung2_wfe() :
    MODEL == "allon" ? rung2_wfe(ccd_coma = 0.6, row_coma = 0.4, n_rows = 3, time_defocus = 15.0, template = DPACTemplate(lag = 0.1), effects = FXALL) :
    error("MODEL must be default or allon")
GTr.PSF2D_MAX[] = parse(Int, get(ENV, "GAIATWIN_PSF2D_MAX", "2500"))
const OUT = ARGS[1]; const PART = ARGS[2]; mkpath(OUT)
label = :dG_mist
t = Arrow.Table(joinpath(DATA, "ipd_sample.arrow")); u = Arrow.Table(joinpath(DATA, "ueva_sample.arrow"))
lab = getproperty(t, label); labu = getproperty(u, label)
seed_of(id) = (id + SEED_OFFSET) % 2^31
done_set(f) = isfile(f) ? Set(parse(Int, split(l, ',')[1]) for l in readlines(f)[2:end] if !isempty(l)) : Set{Int}()
tables() = length(GTr._PSF2D_CACHE)

function r1_star(i)                                      # same as per_star's ipd_sample part
    tr = get(SCAN_ASTRO, t.gaia_source_id[i], nothing)
    (tr === nothing || length(tr) < 8) && return NaN
    if t.kind[i] == "isolated"
        _, fl = GTr.ccd_observations(m.ipd, m.optics, m.detector, m.windows, t.G[i], 30.0, zeros(length(tr)), zeros(length(tr)); seed = seed_of(t.gaia_source_id[i]))
        return 100 * count(fl) / length(fl)
    end
    dE, dN = offsets(t, i, tr)
    if m.ipd.centring === nothing
        r = GTr.project_al.(dE, dN, tr.psi)
        _, fl = GTr.ccd_observations(m.ipd, m.optics, m.detector, m.windows, t.G[i], lab[i], first.(r), last.(r); seed = seed_of(t.gaia_source_id[i]),
                                     comp_kw(m, t.gaia_source_id[i], t.G[i], lab[i])...)
        return 100 * count(fl) / length(fl)
    end
    sim = simulate(m, tr, PairScene(t.G[i], lab[i], dE, dN); seed = seed_of(t.gaia_source_id[i]))
    return 100 * sum(sim.p_mp) / length(sim.p_mp)
end
function r2_star(i)                                      # same as per_star's ueva_sample part (AGISRobust)
    tr = get(SCAN_ASTRO, u.gaia_source_id[i], nothing)
    (tr === nothing || length(tr) < 8) && return (NaN, NaN, NaN)
    dE, dN = offsets(u, i, tr)
    qm = coalesce(u.q_mist[i], NaN); q = isfinite(qm) && label === :dG_mist ? qm : mlr_q(labu[i])
    sc = PairScene(u.G[i], labu[i], dE, dN; beta_m = q / (1 + q), comp_kw(m, u.gaia_source_id[i], u.G[i], labu[i])...)
    sim = simulate(m, tr, sc; seed = seed_of(u.gaia_source_id[i]))
    N, NF = u.astrometric_n_good_obs_al_dr3[i], u.astrometric_matched_transits_dr3[i]
    a = aggregate(m, tr, sim; N, NF, noise = (u.sig_AL[i], u.sig_att_radec[i], u.sig_cal[i]), G = u.G[i], seed = seed_of(u.gaia_source_id[i]))
    θ = atan.(dE, dN); w = a.p_excluded
    return (a.ueva_excess, a.n_bad / a.n_obs, sum(w) > 0 ? sum(w .* cos.(2 .* (tr.psi .- θ))) / sum(w) : NaN)
end

if PART in ("r1", "r2")
    k, n = parse(Int, ARGS[3]), parse(Int, ARGS[4])
    if PART == "r1"
        idx = collect(eachindex(t.kind))
    else                                                  # contiguous in primary temperature
        tk(i) = (c = comp_kw(m, u.gaia_source_id[i], u.G[i], labu[i]); isempty(c) ? 5800.0 : GTr.teff_grid(c.teff[1]))
        idx = sort(collect(eachindex(u.kind)); by = i -> (tk(i), i))
    end
    lo = (k - 1) * length(idx) ÷ n + 1; hi = k * length(idx) ÷ n; mine = idx[lo:hi]
    f = joinpath(OUT, "$(PART)_$(k)of$(n).csv"); have = done_set(f)
    io = open(f, "a"); isempty(have) && filesize(f) == 0 && println(io, PART == "r1" ? "i,mp" : "i,ex,fbad,sang")
    println("model $MODEL, $PART chunk $k of $n: $(length(mine)) stars, $(length(have)) already done, cache limit $(GTr.PSF2D_MAX[])"); flush(stdout)
    t0 = time(); nd = 0
    for i in mine
        i in have && continue
        v = PART == "r1" ? (r1_star(i),) : r2_star(i)
        println(io, join((i, v...), ',')); flush(io); global nd += 1
        nd % 25 == 0 && (println("  $nd stars, $(round((time() - t0) / 60; digits = 1)) min, $(tables()) tables in cache"); flush(stdout))
    end
    close(io); println("chunk done: $nd stars in $(round((time() - t0) / 60; digits = 1)) min, $(tables()) tables in cache at the end")
elseif PART == "merge"
    mp = fill(NaN, length(t.kind)); ex = fill(NaN, length(u.kind)); fbad = fill(NaN, length(u.kind)); sang = fill(NaN, length(u.kind))
    n1 = 0; n2 = 0
    for f in readdir(OUT; join = true)
        b = basename(f); (startswith(b, "r1_") || startswith(b, "r2_")) || continue
        for l in readlines(f)[2:end]
            isempty(l) && continue
            p = split(l, ','); i = parse(Int, p[1])
            if startswith(b, "r1_"); mp[i] = parse(Float64, p[2]); global n1 += 1
            else; ex[i] = parse(Float64, p[2]); fbad[i] = parse(Float64, p[3]); sang[i] = parse(Float64, p[4]); global n2 += 1; end
        end
    end
    println("merge: $n1 of $(length(t.kind)) ipd_sample rows, $n2 of $(length(u.kind)) ueva_sample rows")
    (n1 == length(t.kind) && n2 == length(u.kind)) || println("WARNING: incomplete; scores below are partial")
    it = Arrow.Table(joinpath(DATA, "iso_sample.arrow")); fi = fill(NaN, length(it.G))       # isolated AGIS base rate (cheap)
    for i in eachindex(it.G)
        tr = get(SCAN_ASTRO, it.gaia_source_id[i], nothing); (tr === nothing || length(tr) < 8) && continue
        NF = it.astrometric_matched_transits_dr3[i]
        a = GTr.agis_update(m.agis, tr, zeros(length(tr)); G = it.G[i], n_ccd = max(1, round(Int, it.astrometric_n_obs_al[i] / NF)),
                            sigma_al = it.sig_AL[i], sigma_att = it.sig_att_radec[i], sigma_cal = it.sig_cal[i], seed = seed_of(it.gaia_source_id[i]))
        fi[i] = a.n_bad / a.n_obs
    end
    rows = score_r1r2((; t, mp, lab, u, ex, labu, fbad, sang, iso = (; it, fi)))
    io = open(ARGS[3], "w"); println(io, "model,key,model_value,dr3,n,d,tol")
    for (name, pre) in (("R1 multi-peak", "R1|"), ("R2 regime", "R2|regime"), ("R2 twins", "R2|twins"), ("R4 rejection", "R4|"))
        sel = [r for r in rows if startswith(r.key, pre)]
        println("  ", name, ": ", count(r -> r.d <= r.tol, sel), "/", length(sel), "  sum d/tol ", round(sum(min(r.d / r.tol, 5.0) for r in sel); digits = 1))
        for r in sel; println(io, join((MODEL, r.key, r.model, r.dr3, r.n, r.d, r.tol), ',')); end
    end
    close(io)
else
    error("part must be r1, r2 or merge")
end
