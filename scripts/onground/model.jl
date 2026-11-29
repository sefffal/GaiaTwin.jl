# Per-transit source-creation detection probability (scripts/onground/README.md), shared by the calibration
# (calibrate.jl), the comparison (compare.jl) and the export (export_detection.jl).
#
# Per field-of-view transit, the probability that a companion at (ρ_AL, ρ_AC) from a primary of magnitude G,
# ΔG fainter, yields a detection that is matched to a catalogue source of its own:
#
#     p_det = V(G + ΔG) · S(ΔG, ρ) · [D + (1 − D) w(ρ_AL, ρ_AC)]
#     D     = 1 − (1 − D_ob)(1 − D_gr)
#     D_ob  = d_sm · [o + (1 − o) ε_in(ΔG)]                      on-board detection
#     D_gr  = ε_gr · p_mp,c                                      on-ground (IDU multi-peak) detection
#
#   V      the companion's own on-board detection threshold at its magnitude G + ΔG (GaiaTwin `onboard_detect_prob`,
#          the VPU threshold `VPUThreshold`, DR3 calibration data/calib/onground/vpu_threshold.json): the absolute
#          term the relative SM test lacks (det2). It multiplies every channel: the on-ground channel ε_gr stands in
#          for on-board detections the SM model misses (README), and the closure's isolated value is V·S;
#   d_sm   the companion is a separate sky-mapper local maximum whose prominence clears the RELATIVE on-board
#          threshold (rung2_ref's `sm_local_resolve_prob` without its conflict box; sm_components.jl);
#   o      the companion's window is outside the conflict box of the primary (rung2_ref's E4 box,
#          |ρ_AL| > 1279 mas or |ρ_AC| > 736 mas, 20 mas logistic edges): the production table's only route;
#   ε_in   the probability that an on-board detection INSIDE the conflict box (truncated / conflicting window)
#          still yields a matched transit of its own source — the channel that was missing (zero) before;
#          logit ε_in = e0 + e1 ΔG + e2 (G − 9);
#   p_mp,c the IPD multi-peak probability of the response table above its isolated-star floor: the on-ground
#          (IDU) detection of the second peak in the primary's window; ε_gr its efficiency (DR3: see README);
#   S      the N14 contrast veto (rung2_ref's VetoOnboard, data/calib/e4/veto_fit.json, no G slope), the same
#          S that GaiaTempest applies beyond the table's extent;
#   w      the edge closure: 0 inside 2/3 of the extent, rising smoothly (3x² − 2x³) to 1 at the edge, so that
#          p_det at the table's edge equals V·S, GaiaTempest's isolated-star value beyond it.
#
# Catalogue resolution (GaiaTempest `catalogue_resolution_logprob`): P(resolved) = P(Σ_t B_t ≥ N_MIN),
# B_t ~ Bernoulli(p_t), p_t = 0 inside the duplicate radius (DR3 0.18″, DR4 0.12″), p_t from the table inside
# its extent (four-linear, clamped axes) and V(G + ΔG) S(ΔG, ρ) beyond it.

using GaiaTwin, Arrow, JSON, Printf, Random
const GT = GaiaTwin

const N_MIN = 5                  # DR3 minimum matched transits of any source (GaiaTempest CATALOGUE_N_MIN)
const DUP_DR3 = 180.0            # mas, (E)DR3 duplicate radius (Lindegren+2021 §4.4)
const ONB = rung2_ref().onboard  # VetoOnboard{SMResolution}: the production table's on-board layer
ONB isa VetoOnboard || error("rung2_ref onboard is $(typeof(ONB)); the model needs VetoOnboard")
ONB.g_slope == 0 || error("rung2_ref veto has g_slope = $(ONB.g_slope); GaiaTempest's beyond-extent S has none")
const BOX_AL = ONB.inner.conflict_al
const BOX_AC = ONB.inner.conflict_ac
const CLOSURE_U0 = 2 / 3

veto(dG, ρ) = veto_survival(ONB, dG, ρ)
"""The companion's own on-board detection threshold (GaiaTwin VPUThreshold of rung2_ref's on-board model)."""
vpu(G, dG) = THRESHOLD[] ? onboard_detect_prob(ONB, G + dG) : 1.0
"""V · S: the detection probability of a companion outside every window of the primary (beyond the extent)."""
isolated(G, dG, ρ) = vpu(G, dG) * veto(dG, ρ)
# The det1 model (no absolute threshold) is reproduced with THRESHOLD[] = false, for the before/after comparison only.
const THRESHOLD = Ref(true)
box(a, c) = (oa = 1 / (1 + exp(-(abs(a) - BOX_AL) / 20)); oc = 1 / (1 + exp(-(abs(c) - BOX_AC) / 20));
             1 - (1 - oa) * (1 - oc))
function closure(a, c, eal, eac)
    u = max(abs(a) / eal, abs(c) / eac)
    x = clamp((u - CLOSURE_U0) / (1 - CLOSURE_U0), 0.0, 1.0)
    return x * x * (3 - 2x)
end
σ(x) = 1 / (1 + exp(-x))

"""Model parameters: logit ε_in = e0 + e1 ΔG + e2 (G − 9); ε_gr (on-ground efficiency); `closure` on/off
(diagnostics only). e0 = −Inf switches the in-box channel off (the production table's p_sm)."""
Base.@kwdef struct DetParams
    e0::Float64 = -Inf
    e1::Float64 = 0.0
    e2::Float64 = 0.0
    eps_gr::Float64 = 0.0
    closure::Bool = true
end
const G_PIVOT = 9.0
eps_in(θ::DetParams, G, dG) = isfinite(θ.e0) ? σ(θ.e0 + θ.e1 * dG + θ.e2 * (G - G_PIVOT)) : 0.0

struct Grid
    G::Vector{Float64}; dG::Vector{Float64}; ral::Vector{Float64}; rac::Vector{Float64}
    d_sm::Array{Float32,4}; p_mp::Array{Float32,4}; p_sm::Array{Float32,4}   # [ρ_AC, ρ_AL, ΔG, G]
    meta::Dict{String,String}
end

function load_grid(path)
    t = Arrow.Table(path)
    G, dG = sort(unique(collect(Float64, t.G))), sort(unique(collect(Float64, t.dG)))
    ral, rac = sort(unique(collect(Float64, t.rho_al))), sort(unique(collect(Float64, t.rho_ac)))
    dims = (length(rac), length(ral), length(dG), length(G))
    prod(dims) == length(t.G) || error("$path is not a full grid")
    li = LinearIndices(dims)
    for i4 in eachindex(G), i3 in eachindex(dG), i2 in eachindex(ral), i1 in eachindex(rac)
        r = li[i1, i2, i3, i4]
        (t.G[r] == G[i4] && t.dG[r] == dG[i3] && t.rho_al[r] == ral[i2] && t.rho_ac[r] == rac[i1]) ||
            error("$path: rows not ordered G, dG, rho_al, rho_ac (rho_ac fastest) at row $r")
    end
    sh(v) = (any(x -> !isfinite(x), v) && error("$path: non-finite cells"); reshape(collect(Float32, v), dims))
    md = Arrow.getmetadata(t)
    return Grid(G, dG, ral, rac, sh(t.d_sm), sh(t.p_mp), sh(t.p_sm), md === nothing ? Dict{String,String}() : Dict{String,String}(md))
end

"""The detection column on the grid, [ρ_AC, ρ_AL, ΔG, G]; also returns the closure-free column."""
function column(g::Grid, θ::DetParams)
    P = similar(g.d_sm); P0 = similar(g.d_sm)
    eal, eac = g.ral[end], g.rac[end]
    for i4 in eachindex(g.G), i3 in eachindex(g.dG)
        dG = g.dG[i3]; ein = eps_in(θ, g.G[i4], dG); V = vpu(g.G[i4], dG)
        0 <= θ.eps_gr <= 1 || error("eps_gr = $(θ.eps_gr) is not a probability")
        floor_mp = Float64(g.p_mp[end, end, i3, i4])      # isolated-star multi-peak rate (no secondary light)
        floor_mp < 1 || error("p_mp floor is 1 at G $(g.G[i4]), dG $dG")
        for i2 in eachindex(g.ral), i1 in eachindex(g.rac)
            a, c = g.ral[i2], g.rac[i1]
            S = veto(dG, hypot(a, c)); o = box(a, c); d = Float64(g.d_sm[i1, i2, i3, i4])
            Dob = d * (o + (1 - o) * ein)
            pmc = max(Float64(g.p_mp[i1, i2, i3, i4]) - floor_mp, 0.0) / (1 - floor_mp)
            D = 1 - (1 - Dob) * (1 - θ.eps_gr * pmc)
            w = θ.closure ? closure(a, c, eal, eac) : 0.0
            P0[i1, i2, i3, i4] = V * S * D
            P[i1, i2, i3, i4] = V * S * (D + (1 - D) * w)
        end
    end
    return P, P0
end

# GaiaTempest src/response-table.jl `_table_bracket` / `_table_interp`, verbatim in behaviour
@inline function bracket(ax::Vector{Float64}, x::Float64)
    n = length(ax)
    x <= ax[1] && return 1, 0.0
    x >= ax[n] && return n - 1, 1.0
    i = searchsortedlast(ax, x)
    return i, (x - ax[i]) / (ax[i+1] - ax[i])
end
function interp(A::Array{Float32,4}, g::Grid, G, dG, ral, rac)
    i1, w1 = bracket(g.rac, abs(rac)); i2, w2 = bracket(g.ral, abs(ral))
    i3, w3 = bracket(g.dG, dG); i4, w4 = bracket(g.G, G)
    s = 0.0
    @inbounds for a in 0:1, b in 0:1, c in 0:1, d in 0:1
        w = (a == 0 ? 1 - w1 : w1) * (b == 0 ? 1 - w2 : w2) * (c == 0 ? 1 - w3 : w3) * (d == 0 ? 1 - w4 : w4)
        w == 0 && continue
        s += w * A[i1+a, i2+b, i3+c, i4+d]
    end
    return s
end

"""Per-transit p_t as GaiaTempest computes it (companion_detection_prob + the duplicate radius)."""
@inline function p_transit(A, g::Grid, G, dG, ral, rac; dup = DUP_DR3)
    ρ = hypot(ral, rac)
    ρ < dup && return 0.0
    (abs(ral) > g.ral[end] || abs(rac) > g.rac[end]) && return isolated(G, abs(dG), ρ)
    return interp(A, g, G, abs(dG), ral, rac)
end

"""P(Σ B_t ≥ n) for independent Bernoulli p (absorbing recursion, linear space)."""
function pb_tail(p, n::Int = N_MIN)
    l = zeros(n + 1); l[1] = 1.0
    for q in p
        q == 0 && continue
        l[n+1] += l[n] * q
        for j in n:-1:2
            l[j] = l[j] * (1 - q) + l[j-1] * q
        end
        l[1] *= 1 - q
    end
    return l[n+1]
end

# ------------------------------------------------------------------ scan laws and samples
const DATA = get(() -> joinpath(ENV["GAIATWIN_PROJECT"], "gaia/GaiaTwin-regression-data"), ENV, "GAIATWIN_DATA")
const TGT = joinpath(dirname(dirname(@__DIR__)), "test", "regression", "targets")
const CAL = joinpath(dirname(dirname(@__DIR__)), "data", "calib", "onground")

function load_scanlaw(ids::Set{Int64})
    t = Arrow.Table(joinpath(DATA, "scanlaw_dr3.arrow"))
    idx = Dict{Int64,Vector{Int}}()
    for (i, s) in enumerate(t.source_id)
        s in ids && push!(get!(idx, s, Int[]), i)
    end
    return Dict(k => filter(DR3, Transits(t.jd[v], t.psi[v], t.parallax_factor_al[v])) for (k, v) in idx)
end

# a CSV row split on commas outside double quotes (pandas writes interval labels quoted)
function csv_fields(l)
    out = String[]; buf = IOBuffer(); q = false
    for c in l
        if c == '"'; q = !q
        elseif c == ',' && !q; push!(out, String(take!(buf)))
        else; write(buf, c); end
    end
    push!(out, String(take!(buf)))
    return out
end
function read_csv(path)
    L = readlines(path); h = csv_fields(L[1])
    rows = [csv_fields(l) for l in L[2:end] if !isempty(l)]
    all(length(r) == length(h) for r in rows) || error("$path: ragged rows")
    return Dict(Symbol(h[j]) => [r[j] for r in rows] for j in eachindex(h))
end
pf(x) = isempty(x) ? NaN : parse(Float64, x)

"""Geometry of one P(resolved) evaluation: primary G, ΔG, per-transit (ρ_AL, ρ_AC), and a weight."""
struct Job
    G::Float64; dG::Float64; ral::Vector{Float64}; rac::Vector{Float64}
end
# Catalogue resolution needs N_MIN detections at every separation. The Torra+2021 §6 cross-match split rule (a
# cluster within 1″ of an existing source becomes a source of its own only when it holds > 20 % of the
# detections) was tested and not adopted: commit f9f76d0, data/calib/onground/tests/detection_fit_xmsplit.json.
presolved(A, g, j::Job; dup = DUP_DR3) = pb_tail([p_transit(A, g, j.G, j.dG, j.ral[t], j.rac[t]; dup) for t in eachindex(j.ral)])

# Paper II (sidecars/contrast_sensitivity, copied to data/calib/onground/targets): primaries of each G bin with
# their DR3 scan laws, a random position angle per (primary, ΔG, ρ, draw), keyed on the source id.
const P2_DG = collect(0.0:0.5:10.0)
const P2_RHO = exp.(range(log(0.1), log(6.0), length = 48))
function paper2_jobs(scan; npa = 2)
    P = read_csv(joinpath(TGT, "paper2_primaries.csv"))
    jobs = Dict{String,Array{Job,4}}()            # bin => [primary, ΔG, ρ, draw]
    for b in ("bright", "mid", "faint")
        ks = [k for k in eachindex(P[:bin]) if P[:bin][k] == b && haskey(scan, parse(Int64, P[:gaia_source_id][k]))]
        J = Array{Job,4}(undef, length(ks), length(P2_DG), length(P2_RHO), npa)
        for (q, k) in enumerate(ks)
            sid = parse(Int64, P[:gaia_source_id][k]); tr = scan[sid]; G = parse(Float64, P[:G][k])
            rng = GT.keyed_rng(sid, :onground_paper2)
            for a in eachindex(P2_DG), j in eachindex(P2_RHO), d in 1:npa
                pa = 2π * rand(rng); ρ = 1e3 * P2_RHO[j]
                r = GT.project_al.(ρ * sin(pa), ρ * cos(pa), tr.psi)
                J[q, a, j, d] = Job(G, P2_DG[a], first.(r), last.(r))
            end
        end
        jobs[b] = J
    end
    return jobs
end

"""Mean P(resolved) curve per (bin, ΔG) over primaries and draws: Dict bin => [ΔG, ρ]."""
function paper2_curves(A, g, jobs)
    out = Dict{String,Matrix{Float64}}()
    for (b, J) in jobs
        nq, na, nr, nd = size(J)
        acc = zeros(nq, na, nr, nd)
        Threads.@threads for idx in CartesianIndices(J)
            acc[idx] = presolved(A, g, J[idx])
        end
        out[b] = dropdims(sum(acc; dims = (1, 4)); dims = (1, 4)) ./ (nq * nd)
    end
    return out
end

"""Separation (″) where a curve on P2_RHO first reaches level `f` (log interpolation); Inf if never."""
function crossing(y, f)
    j = findfirst(>=(f), y)
    j === nothing && return Inf
    j == 1 && return P2_RHO[1]
    return exp(log(P2_RHO[j-1]) + (f - y[j-1]) / (y[j] - y[j-1]) * (log(P2_RHO[j]) - log(P2_RHO[j-1])))
end

"""Paper II thresholds: Dict bin => (dG, s10, s50, s90, provenance) for ΔG on P2_DG."""
function paper2_targets()
    out = Dict{String,Any}()
    prov = Dict("bright" => d -> d >= 10.5 ? "stat" : d <= 9.0 ? "orb9+interp" : "interp",
                "mid" => d -> d >= 9.5 ? "stat" : d <= 0.25 ? "prior" : "interp",
                "faint" => d -> d >= 8.5 ? "stat" : d <= 0.25 ? "prior" : "interp")
    for b in ("bright", "mid", "faint")
        T = read_csv(joinpath(CAL, "targets", "contrast_sensitivity_$(b)_model_thresholds.csv"))
        dm = pf.(T[:dmag])
        sel = [findfirst(==(d), dm) for d in P2_DG]
        out[b] = (dG = P2_DG, s10 = pf.(T[:sep_10pct])[sel], s50 = pf.(T[:sep_50pct])[sel],
                  s90 = pf.(T[:sep_90pct])[sel], prov = [prov[b](d) for d in P2_DG])
    end
    return out
end

# WDS near-equal pairs (GaiaTwin-faint-twins-20261114/rung2/flip_test/wds_dr3_fates.csv, aggregated in
# data/calib/onground/targets/wds_near_equal_two.csv): fraction with two DR3 sources at the WDS last-epoch
# separation, which the WDS summary rounds to 0.1″. Evaluated on the scan laws of the Paper II mid and faint
# primaries (the WDS rows carry no Gaia source id), ρ uniform within ±0.05″ of the rounded value.
function wds_jobs(scan; ndraw = 8)
    W = read_csv(joinpath(CAL, "targets", "wds_near_equal_two.csv"))
    P = read_csv(joinpath(TGT, "paper2_primaries.csv"))
    ids = [parse(Int64, P[:gaia_source_id][k]) for k in eachindex(P[:bin]) if P[:bin][k] in ("mid", "faint")]
    ids = [i for i in ids if haskey(scan, i)]
    G, dG = pf(W[:G_median][1]), pf(W[:dm_median][1])
    out = Vector{Vector{Job}}()
    for r in pf.(W[:rho2])
        js = Job[]
        for sid in ids
            rng = GT.keyed_rng(sid, :onground_wds); tr = scan[sid]
            for _ in 1:ndraw
                ρ = 1e3 * (r + 0.1 * (rand(rng) - 0.5)); pa = 2π * rand(rng)
                q = GT.project_al.(ρ * sin(pa), ρ * cos(pa), tr.psi)
                push!(js, Job(G, dG, first.(q), last.(q)))
            end
        end
        push!(out, js)
    end
    return (; rho = pf.(W[:rho2]), n = pf.(W[:n]), k = pf.(W[:n_two]), jobs = out)
end
wds_model(A, g, W) = [sum(j -> presolved(A, g, j), js) / length(js) for js in W.jobs]

# ORB6 resolved sample (GAIATWIN_DATA/orb6_resolved_sample.arrow; the E1/E4 on-board fit's data): DR3
# `dr3_resolved` flag against the orbit's per-transit offsets, MIST ΔG, ρ 0.05–6″, ΔG ≤ 9.
function orb6_jobs(scan)
    t = Arrow.Table(joinpath(DATA, "orb6_resolved_sample.arrow"))
    keep = [i for i in eachindex(t.kind) if t.kind[i] == "orb6" && haskey(scan, t.gaia_source_id[i]) &&
            length(scan[t.gaia_source_id[i]]) >= 8 && t.dG[i] <= 9]
    jobs = map(keep) do i
        tr = scan[t.gaia_source_id[i]]
        dE, dN = relative_position(t_yr(tr), t.P_yr[i], 1e3 * t.a_arcsec[i], clamp(t.ecc[i], 0.0, 0.999),
                                   t.inc_deg[i], t.Omega_deg[i], t.omega_deg[i], t.T_yr[i])
        r = GT.project_al.(dE, dN, tr.psi)
        Job(t.G[i], t.dG_mist[i], first.(r), last.(r))
    end
    return (; jobs, y = Bool[t.dr3_resolved[i] for i in keep], rho = [t.rho[i] for i in keep], dG = [t.dG_mist[i] for i in keep])
end
orb6_model(A, g, O) = (p = zeros(length(O.jobs)); Threads.@threads for i in eachindex(O.jobs); p[i] = presolved(A, g, O.jobs[i]); end; p)

# ------------------------------------------------------------------ N14: matched-transit survival and 2p fraction
# DR3-resolved neighbours of Hipparcos primaries within 4″ (GAIATWIN_DATA/pairs_n14.arrow, DR3 positions), against test/regression/targets/n14_survival_vs_rho_dG.csv (mean K_sec/K_prim normalised by the
# field baseline, survivors only: every DR3 secondary has K ≥ 5) and n14_survival_by_G1.csv (`two_param`, the
# fraction of those secondaries with a 2-parameter solution).
# Model per pair: K ~ PoissonBinomial(p_t) over the primary's DR3 transits; survival = E[K | K ≥ 5] / N;
# P(5p-eligible) = P(V ≥ 9) with V the visibility periods (groups of transits separated by > 4 d) holding at least
# one detection (DR3 5p/6p acceptance N_vpu ≥ 9, Lindegren+2021 §4.4; the σ5d cut is not modelled, so the 2p
# fraction is a lower bound); P(2p | resolved) = 1 − P(V ≥ 9)/P(K ≥ 5).
struct PairJob
    job::Job; period::Vector{Int}; rho::Float64; G::Float64; dG::Float64
end
function visibility_periods(jd::AbstractVector)
    o = sortperm(jd); per = zeros(Int, length(jd)); v = 1
    for (k, i) in enumerate(o)
        k > 1 && jd[i] - jd[o[k-1]] > 4.0 && (v += 1)
        per[i] = v
    end
    return per
end
function n14_jobs(scan)
    p = Arrow.Table(joinpath(DATA, "pairs_n14.arrow"))
    out = PairJob[]
    for i in eachindex(p.hip)
        sid = Int64(p.gaia_source_id[i]); tr = get(scan, sid, nothing)
        (tr === nothing || length(tr) < 8) && continue
        r = GT.project_al.(p.dE_mas[i], p.dN_mas[i], tr.psi)
        push!(out, PairJob(Job(p.G[i], p.dG[i], first.(r), last.(r)), visibility_periods(tr.jd),
                           hypot(p.dE_mas[i], p.dN_mas[i]) / 1e3, p.G[i], p.dG[i]))
    end
    return out
end
function pb_pmf(p)
    n = length(p); f = zeros(n + 1); f[1] = 1.0
    for (t, q) in enumerate(p)
        for k in t:-1:1
            f[k+1] = f[k+1] * (1 - q) + f[k] * q
        end
        f[1] *= 1 - q
    end
    return f
end
"""Per pair: (P(K ≥ 5), E[K | K ≥ 5]/N, P(2p | K ≥ 5))."""
function n14_model(A, g, J::Vector{PairJob})
    out = Vector{NTuple{3,Float64}}(undef, length(J))
    Threads.@threads for i in eachindex(J)
        j = J[i].job
        p = [p_transit(A, g, j.G, j.dG, j.ral[t], j.rac[t]) for t in eachindex(j.ral)]
        f = pb_pmf(p); N = length(p)
        pr = sum(f[N_MIN+1:end])
        ek = pr > 0 ? sum((k - 1) * f[k] for k in N_MIN+1:N+1) / pr / N : NaN
        nv = maximum(J[i].period)
        qv = [1 - prod(1 - p[t] for t in eachindex(p) if J[i].period[t] == v) for v in 1:nv]
        p5 = pb_tail(qv, 9)
        out[i] = (pr, ek, pr > 0 ? 1 - p5 / pr : NaN)
    end
    return out
end
