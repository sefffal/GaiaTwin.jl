# DR3 regression suite for rung 1. Two kinds of check:
#   port   — the Julia rung 1 reproduces the v1 Python predictions, binned
#            (sampling phases differ, so this is statistical, not exact);
#   target — rung 1 vs DR3 / Paper II, inside the v1 regime of validity, at
#            the tolerances set for DR3 (2026-11-01): ±0.3 dex UEVA,
#            ±0.25″ sep50. Known failures outside the regime are @test_broken.
# Writes a scorecard to test/regression/out/.

using GaiaTwin, Test, Arrow, Random
using Base.Threads: @threads
const GTr = GaiaTwin

const DATA = ENV["GAIATWIN_DATA"]
const TGT = joinpath(@__DIR__, "targets")
const OUT = mkpath(joinpath(@__DIR__, "out"))

# ---------------------------------------------------------------- loaders
function read_csv(path)
    lines = readlines(path)
    hdr = split(lines[1], ',')
    rows = [split(l, ',') for l in lines[2:end]]
    parse_cell(s) = (x = tryparse(Float64, s); x === nothing ? String(s) : x)
    return Dict(Symbol(h) => [parse_cell(r[i]) for r in rows] for (i, h) in enumerate(hdr))
end

function write_csv(path, cols::AbstractVector{<:Pair})
    open(path, "w") do io
        println(io, join(first.(cols), ','))
        for i in eachindex(last(cols[1]))
            println(io, join((string(c[i]) for c in last.(cols)), ','))
        end
    end
end

function load_scanlaw()
    t = Arrow.Table(joinpath(DATA, "scanlaw_dr3.arrow"))
    sid, jd, psi, plx = t.source_id, t.jd, t.psi, t.parallax_factor_al
    idx = Dict{Int64,Vector{Int}}()
    for i in eachindex(sid)
        push!(get!(idx, sid[i], Int[]), i)
    end
    return Dict(k => Transits(jd[v], psi[v], plx[v]) for (k, v) in idx)
end

"""Per-transit secondary offsets for a sample row (ORB6 orbit or fixed DR3 offset)."""
function offsets(t, i, tr)
    if t.kind[i] == "orb6"
        return relative_position(t_yr(tr), t.P_yr[i], 1e3 * t.a_arcsec[i], clamp(t.ecc[i], 0.0, 0.999),
                                 t.inc_deg[i], t.Omega_deg[i], t.omega_deg[i], t.T_yr[i])
    end
    n = length(tr)
    return fill(t.dE_mas[i], n), fill(t.dN_mas[i], n)
end

nanmean(x) = (y = filter(!isnan, x); isempty(y) ? NaN : sum(y) / length(y))
function nanmedian(x)
    y = sort(filter(!isnan, x)); n = length(y)
    n == 0 ? NaN : (isodd(n) ? y[(n+1)÷2] : (y[n÷2] + y[n÷2+1]) / 2)
end
geomspace(a, b, n) = exp.(range(log(a), log(b); length = n))
bin_index(x, edges) = searchsortedlast(edges, x)    # numpy.digitize - 1, 1-based

"""
In-regime target bins as (|rung 1 − data|, |v1 Python − data|, tol, margin).
Bins the v1 reference already fails are known failures of rung 1
(@test_broken). `margin` absorbs sampling-phase noise (Julia and numpy draw
different phases): a reference pass needs rung 1 within tol + margin, and a
known failure counts as fixed only within tol − margin, so an unexpected pass
is a real change that must be looked at.
"""
function check_against_reference(bins)
    for (d, dref, tol, margin) in bins
        dref <= tol ? (@test d <= tol + margin) : (@test_broken d <= tol - margin)
    end
end

const M = rung1_v1()
@info "regression model" M Threads.nthreads()
const SCAN = load_scanlaw()

@testset "DR3 regression (rung 1, v1 calibration)" begin

    # ------------------------------------------------------------ R1 ipd_frac_multi_peak
    @testset "R1 ipd_frac_multi_peak vs ρ, ΔG" begin
        t = Arrow.Table(joinpath(DATA, "ipd_sample.arrow"))
        n = length(t.kind)
        mp = fill(NaN, n)
        @threads for i in 1:n
            tr = get(SCAN, t.gaia_source_id[i], nothing)
            (tr === nothing || length(tr) < 8) && continue
            if t.kind[i] == "isolated"
                mp[i] = 0.0; continue
            end
            dE, dN = offsets(t, i, tr)
            r = GTr.project_al.(dE, dN, tr.psi)
            ral, rac = repeat(first.(r), 2), repeat(last.(r), 2)      # 2 sampling phases, as fit_ipd.py
            ph = GTr.sampling_phases(length(ral), t.gaia_source_id[i] % 2^31)
            p = GTr.multipeak_prob(M.multipeak, M.optics, M.detector, M.windows, t.G[i], t.dG[i], ral, rac, ph...)
            mp[i] = 100 * sum(p) / length(p)
        end
        T = read_csv(joinpath(TGT, "ipd_frac_dr3.csv"))
        jl = fill(NaN, length(T[:n]))
        port_ok, tgt = Bool[], Tuple{Bool,NTuple{4,Float64}}[]
        for k in eachindex(jl)
            if T[:kind][k] == "isolated"
                jl[k] = 0.0; continue
            end
            sel = [i for i in 1:n if t.kind[i] == T[:kind][k] && T[:dG_lo][k] < t.dG[i] <= T[:dG_hi][k] &&
                   T[:rho_lo][k] <= t.rho[i] < T[:rho_hi][k]]
            jl[k] = nanmean(mp[sel])
            T[:n][k] >= 10 && push!(port_ok, abs(jl[k] - T[:v1py_mean][k]) <= 3.0)
            # v1 regime: 0.12″ < ρ < 2.5″, ΔG < 4 (partial-resolution-model.md §5)
            inreg = T[:rho_lo][k] >= 0.12 && T[:rho_hi][k] <= 2.5 && T[:dG_hi][k] <= 4.0 && T[:n][k] >= 10
            tol = max(10.0, 3T[:dr3_sem][k])
            push!(tgt, (inreg, (abs(jl[k] - T[:dr3_mean][k]), abs(T[:v1py_mean][k] - T[:dr3_mean][k]), tol, 2.0)))
        end
        write_csv(joinpath(OUT, "ipd_frac_scorecard.csv"),
                  [:kind => T[:kind], :dG_lo => T[:dG_lo], :rho_lo => T[:rho_lo], :n => T[:n],
                   :dr3 => T[:dr3_mean], :v1py => T[:v1py_mean], :julia => round.(jl; digits = 3)])
        @info "R1 port: $(count(port_ok))/$(length(port_ok)) bins within 3 pct-pts of v1 Python"
        @test count(port_ok) >= 0.9 * length(port_ok)
        inreg = [b for (r, b) in tgt if r]
        @info "R1 target (provisional ±max(10 pct-pts, 3 SEM)): $(count(b -> b[1] <= b[3], inreg))/$(length(inreg)) in-regime bins pass"
        check_against_reference(inreg)
        # Known gap F5: ΔG > 4 at 0.2–0.5″ (DR3 ~25 %, model ~0–12 %)
        f5 = [k for k in eachindex(jl) if T[:kind][k] != "isolated" && T[:dG_lo][k] >= 4.0 &&
              T[:rho_lo][k] >= 0.2 && T[:rho_hi][k] <= 0.5 && T[:n][k] >= 10]
        isempty(f5) || @test_broken all(abs(jl[k] - T[:dr3_mean][k]) <= 10 for k in f5)
    end

    # ------------------------------------------------------------ R2 UEVA vs ρ
    @testset "R2 UEVA excess vs ρ, ΔG" begin
        t = Arrow.Table(joinpath(DATA, "ueva_sample.arrow"))
        n = length(t.kind)
        ex = fill(NaN, n)
        @threads for i in 1:n
            tr = get(SCAN, t.gaia_source_id[i], nothing)
            (tr === nothing || length(tr) < 8) && continue
            dE, dN = offsets(t, i, tr)
            sim = simulate(M, tr, PairScene(t.G[i], t.dG[i], dE, dN); seed = t.gaia_source_id[i] % 2^31)
            ex[i] = aggregate(M, tr, sim; N = t.astrometric_n_good_obs_al_dr3[i],
                              NF = t.astrometric_matched_transits_dr3[i]).ueva_excess
        end
        T = read_csv(joinpath(TGT, "ueva_dr3.csv"))
        jl = fill(NaN, length(T[:n]))
        port, inreg, twins = Bool[], NTuple{4,Float64}[], Bool[]
        for k in eachindex(jl)
            sel = [i for i in 1:n if T[:dG_lo][k] < t.dG[i] <= T[:dG_hi][k] && T[:rho_lo][k] <= t.rho[i] < T[:rho_hi][k]]
            jl[k] = nanmedian(log10.(clamp.(ex[sel], 1e-6, Inf)))
            T[:n][k] >= 10 || continue
            push!(port, abs(jl[k] - T[:v1py_med_log][k]) <= 0.15)
            d = abs(jl[k] - T[:dr3_med_log][k])
            # v1 regime: ΔG 1–4, 0.05–1″, ±0.3 dex
            if T[:dG_lo][k] >= 1.0 && T[:dG_hi][k] <= 4.0 && T[:rho_lo][k] >= 0.05 && T[:rho_hi][k] <= 1.0
                push!(inreg, (d, abs(T[:v1py_med_log][k] - T[:dr3_med_log][k]), 0.3, 0.02))
            elseif T[:dG_hi][k] <= 1.0 && T[:rho_hi][k] <= 0.1
                push!(twins, d <= 0.3)          # known failure F3 (twins < 0.1″, ~1.4 dex low)
            end
        end
        write_csv(joinpath(OUT, "ueva_scorecard.csv"),
                  [:dG_lo => T[:dG_lo], :rho_lo => T[:rho_lo], :n => T[:n], :dr3 => T[:dr3_med_log],
                   :v1py => T[:v1py_med_log], :julia => round.(jl; digits = 4)])
        @info "R2 port: $(count(port))/$(length(port)) bins within 0.15 dex of v1 Python"
        @test count(port) >= 0.9 * length(port)
        @info "R2 target ±0.3 dex: $(count(b -> b[1] <= b[3], inreg))/$(length(inreg)) in-regime bins pass"
        check_against_reference(inreg)
        isempty(twins) || @test_broken all(twins)
    end

    # ------------------------------------------------------------ R3 Paper II contrast curves
    @testset "R3 sep50 vs Paper II" begin
        P = read_csv(joinpath(TGT, "paper2_primaries.csv"))
        T = read_csv(joinpath(TGT, "paper2_sep50.csv"))
        RHO = geomspace(0.1, 6.0, 40)
        DG = collect(0.0:0.5:6.0)
        sep50 = Dict{Tuple{String,Float64},Float64}()
        for b in ("bright", "mid", "faint")
            ks = [k for k in eachindex(P[:bin]) if P[:bin][k] == b && haskey(SCAN, Int64(P[:gaia_source_id][k]))]
            grids = [zeros(length(DG), length(RHO)) for _ in ks]
            @threads for q in eachindex(ks)
                k = ks[q]
                sid = Int64(P[:gaia_source_id][k]); tr = SCAN[sid]
                rng = GTr.keyed_rng(sid, :paper2_pa)
                for (a, dg) in enumerate(DG), (j, ρ) in enumerate(RHO)
                    pa = 2π * rand(rng)
                    r = GTr.project_al.(1e3ρ * sin(pa), 1e3ρ * cos(pa), tr.psi)
                    ph = GTr.sampling_phases(length(tr), sid % 2^31 + j; sm = true)
                    ps = GTr.resolve_prob(M.onboard, M.optics, M.detector, P[:G][k], dg, first.(r), last.(r), ph...)
                    grids[q][a, j] = GTr.p_resolved(M.onboard, ps)
                end
            end
            g = sum(grids) ./ length(grids)
            for (a, dg) in enumerate(DG)
                y = accumulate(max, g[a, :])          # monotone envelope, as predict_contrast.py
                j = findfirst(>=(0.5), y)
                sep50[(b, dg)] = j === nothing || j == 1 ? NaN :
                    exp(log(RHO[j-1]) + (0.5 - y[j-1]) / (y[j] - y[j-1]) * (log(RHO[j]) - log(RHO[j-1])))
            end
        end
        rows = [k for k in eachindex(T[:bin]) if haskey(sep50, (T[:bin][k], T[:dG][k]))]
        jl = [sep50[(T[:bin][k], T[:dG][k])] for k in rows]
        write_csv(joinpath(OUT, "paper2_scorecard.csv"),
                  [:bin => T[:bin][rows], :dG => T[:dG][rows], :paper2 => T[:paper2_sep50][rows],
                   :v1py => T[:v1py_sep50][rows], :julia => round.(jl; digits = 4)])
        port = [abs(jl[i] - T[:v1py_sep50][k]) <= 0.1 for (i, k) in enumerate(rows)]
        @info "R3 port: $(count(port))/$(length(port)) sep50 within 0.1″ of v1 Python"
        @test count(port) >= 0.9 * length(port)
        # v1 regime: ΔG ≤ 4 for mid/faint, ΔG ≤ 2 for bright; ±0.25″
        inreg = [abs(jl[i] - T[:paper2_sep50][k]) <= 0.25 for (i, k) in enumerate(rows)
                 if T[:dG][k] <= (T[:bin][k] == "bright" ? 2.0 : 4.0)]
        @info "R3 target ±0.25″: $(count(inreg))/$(length(inreg)) in-regime cells pass"
        @test all(inreg)
        # Known failure F1: large ΔG too optimistic (bright ΔG ≥ 4, all bins ΔG ≥ 6)
        f1 = [abs(jl[i] - T[:paper2_sep50][k]) <= 0.25 for (i, k) in enumerate(rows)
              if (T[:bin][k] == "bright" && T[:dG][k] >= 4) || T[:dG][k] >= 6]
        isempty(f1) || @test_broken all(f1)
    end
end

include("ladder_scores.jl")
include("rvs_scores.jl")
include("phot_scores.jl")
include("rvs_fate_scores.jl")
include("image_proxy_scores.jl")
include("faint_scores.jl")
