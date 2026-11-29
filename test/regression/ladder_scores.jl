# Ladder scorecard: any TwinModel against the DR3 targets, on MIST ΔG labels and
# the DR3 astrometric span. Shares the helpers of
# runtests.jl. DR3 bin statistics are computed here from the samples, because
# relabelling ΔG moves stars between bins.
#
# The baseline of each rung lives in targets/baseline_<tag>.csv: one row per
# in-regime bin with pass/fail. A bin that passed must keep passing; a known
# failure is @test_broken and becomes an "Unexpected Pass" when fixed. Write a
# baseline with GAIATWIN_WRITE_BASELINE=1.

const GB = [(-0.1, 1.0), (1.0, 2.5), (2.5, 4.0), (4.0, 7.0)]
const SCAN_ASTRO = Dict(k => filter(DR3, tr) for (k, tr) in SCAN)

# Added to every source id before it seeds a simulation, so the scorecard can be repeated on independent
# noise, phases and fields of view (GAIATWIN_SEED_OFFSET=1, 2, …; 0 = the baseline streams).
const SEED_OFFSET = parse(Int, get(ENV, "GAIATWIN_SEED_OFFSET", "0"))

# Parallaxes of the sample sources (scripts/rung2/build_parallax_sidecar.py), for the component spectra.
const PLX = let f = joinpath(DATA, "component_parallax.csv")
    isfile(f) ? Dict(parse(Int64, a) => parse(Float64, b) for (a, b) in (split(l, ',') for l in readlines(f)[2:end])) :
                Dict{Int64,Float64}()
end

"""
Component temperatures and gravities for the rung-2 optics: the MIST main sequence at each
component's absolute G. Empty (both stars keep the default 5800 K spectrum) for other optics,
without a parallax, off the main-sequence grid (giants), or with GAIATWIN_EQUAL_SED=1.
"""
function comp_kw(m, id, G, dG)
    (m.optics isa GTr.WFEOptics && get(ENV, "GAIATWIN_EQUAL_SED", "0") != "1") || return (;)
    p = get(PLX, id, NaN)
    (isfinite(p) && p > 0) || return (;)
    ph = GTr.pair_photometry(G, dG, p)
    ph.in_range || return (;)
    return (; teff = (ph.primary.teff, ph.secondary.teff), logg = (ph.primary.logg, ph.secondary.logg))
end

"""Per-star model quantities for one model: (mp_pct over ipd_sample, ueva_excess over ueva_sample)."""
function per_star(m; label = :dG_mist)
    t = Arrow.Table(joinpath(DATA, "ipd_sample.arrow"))
    n = length(t.kind); mp = fill(NaN, n)
    lab = getproperty(t, label)
    @threads for i in 1:n
        tr = get(SCAN_ASTRO, t.gaia_source_id[i], nothing)
        (tr === nothing || length(tr) < 8) && continue
        if t.kind[i] == "isolated"
            if m.ipd isa GTr.WatershedIPD     # noise-driven false positives are part of the model now
                _, fl = GTr.ccd_observations(m.ipd, m.optics, m.detector, m.windows, t.G[i], 30.0,
                                             zeros(length(tr)), zeros(length(tr)); seed = (t.gaia_source_id[i] + SEED_OFFSET) % 2^31)
                mp[i] = 100 * count(fl) / length(fl)
            else
                mp[i] = 0.0
            end
            continue
        end
        dE, dN = offsets(t, i, tr)
        r = GTr.project_al.(dE, dN, tr.psi)
        if m.ipd isa GTr.WatershedIPD          # flags from the noisy per-CCD segmentation
            if m.ipd.centring === nothing
                _, fl = GTr.ccd_observations(m.ipd, m.optics, m.detector, m.windows, t.G[i], lab[i],
                                             first.(r), last.(r); seed = (t.gaia_source_id[i] + SEED_OFFSET) % 2^31,
                                             comp_kw(m, t.gaia_source_id[i], t.G[i], lab[i])...)
                mp[i] = 100 * count(fl) / length(fl)
            else                               # windows from the on-board detection need p_sm: simulate
                sim = simulate(m, tr, PairScene(t.G[i], lab[i], dE, dN); seed = (t.gaia_source_id[i] + SEED_OFFSET) % 2^31)
                mp[i] = 100 * sum(sim.p_mp) / length(sim.p_mp)
            end
            continue
        end
        ral, rac = repeat(first.(r), 2), repeat(last.(r), 2)
        ph = GTr.sampling_phases(length(ral), (t.gaia_source_id[i] + SEED_OFFSET) % 2^31)
        p = GTr.multipeak_prob(m.multipeak, m.optics, m.detector, m.windows, t.G[i], lab[i], ral, rac, ph...)
        mp[i] = 100 * sum(p) / length(p)
    end
    u = Arrow.Table(joinpath(DATA, "ueva_sample.arrow"))
    nu = length(u.kind); ex = fill(NaN, nu)
    fbad = fill(NaN, nu); sang = fill(NaN, nu)      # R4: model excluded fraction, scan-angle clustering
    p5 = fill(1.0, nu)                              # probability that the model's solution passes the 5p/6p criterion
    robust = m.agis isa GTr.AGISRobust
    labu = getproperty(u, label)
    @threads for i in 1:nu
        tr = get(SCAN_ASTRO, u.gaia_source_id[i], nothing)
        (tr === nothing || length(tr) < 8) && continue
        dE, dN = offsets(u, i, tr)
        qm = coalesce(u.q_mist[i], NaN)
        q = isfinite(qm) && label === :dG_mist ? qm : mlr_q(labu[i])
        sc = PairScene(u.G[i], labu[i], dE, dN; beta_m = q / (1 + q), comp_kw(m, u.gaia_source_id[i], u.G[i], labu[i])...)
        sim = simulate(m, tr, sc; seed = (u.gaia_source_id[i] + SEED_OFFSET) % 2^31)
        N, NF = u.astrometric_n_good_obs_al_dr3[i], u.astrometric_matched_transits_dr3[i]
        if robust
            a = aggregate(m, tr, sim; N, NF, noise = (u.sig_AL[i], u.sig_att_radec[i], u.sig_cal[i]),
                          G = u.G[i], seed = (u.gaia_source_id[i] + SEED_OFFSET) % 2^31)
            ex[i] = a.ueva_excess
            fbad[i] = a.n_bad / a.n_obs
            p5[i] = a.p_five_param
            θ = atan.(dE, dN)                          # PA of the secondary per transit
            w = a.p_excluded
            sang[i] = sum(w) > 0 ? sum(w .* cos.(2 .* (tr.psi .- θ))) / sum(w) : NaN
        else
            ex[i] = aggregate(m, tr, sim; N, NF).ueva_excess
        end
    end
    iso = nothing
    if robust
        it = Arrow.Table(joinpath(DATA, "iso_sample.arrow"))
        ni = length(it.G); fi = fill(NaN, ni)
        @threads for i in 1:ni
            tr = get(SCAN_ASTRO, it.gaia_source_id[i], nothing)
            (tr === nothing || length(tr) < 8) && continue
            NF = it.astrometric_matched_transits_dr3[i]
            a = GTr.agis_update(m.agis, tr, zeros(length(tr)); G = it.G[i],
                                n_ccd = max(1, round(Int, it.astrometric_n_obs_al[i] / NF)),
                                sigma_al = it.sig_AL[i], sigma_att = it.sig_att_radec[i], sigma_cal = it.sig_cal[i],
                                seed = (it.gaia_source_id[i] + SEED_OFFSET) % 2^31)
            fi[i] = a.n_bad / a.n_obs
        end
        iso = (; it, fi)
    end
    return (; t, mp, lab, u, ex, labu, fbad, sang, iso, p5)
end

# DR3 excess of ISOLATED stars over the G23H single-star expectation (median, mas²), by G: the baseline `mu_single`
# is too low for bright stars (and the controls contain unresolved binaries), so wide pairs with bright primaries show
# the same excess as isolated stars. It is added to the model excess so that R2 compares like with like.
# Source: 3,000 isolated controls, rung2/bright_single_star_excess.csv (2026-11-16); G bin upper edges and medians.
const SINGLE_EXTRA_G = [4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 8.0, 9.0, 10.0, 13.0]
const SINGLE_EXTRA = [0.0014, 0.1913, 0.1217, 0.0650, 0.0111, 0.0062, 0.0048, 0.0033, 0.0032, 0.0028, 0.0042]
single_extra(G) = get(ENV, "GAIATWIN_NO_SINGLE_EXTRA", "") == "1" ? 0.0 : SINGLE_EXTRA[clamp(searchsortedfirst(SINGLE_EXTRA_G, G), 1, length(SINGLE_EXTRA))]

"""Weighted median (weights ≥ 0)."""
function wmedian(x, w)
    o = sortperm(x); c = cumsum(w[o]); h = c[end] / 2
    return x[o[findfirst(>=(h), c)]]
end

"""In-regime bins with (key, |model − DR3|, tol, model, DR3, n)."""
function score_r1r2(ps)
    rows = NamedTuple[]
    t, u = ps.t, ps.u
    e1 = geomspace(0.02, 3.0, 22)
    for (g0, g1) in GB, kind in ("orb6", "pair"), k in 1:length(e1)-1
        sel = [i for i in eachindex(t.kind) if t.kind[i] == kind && g0 < ps.lab[i] <= g1 &&
               e1[k] <= t.rho[i] < e1[k+1] && !isnan(ps.mp[i])]
        length(sel) >= 10 || continue
        (e1[k] >= 0.12 && e1[k+1] <= 2.5 && g1 <= 4.0) || continue
        obs = Float64.(t.ipd_frac_multi_peak[sel])
        dr3 = sum(obs) / length(obs); sem = sqrt(sum(abs2, obs .- dr3) / (length(obs) - 1) / length(obs))
        mod = nanmean(ps.mp[sel])
        push!(rows, (; key = "R1|$kind|$g0|$(round(e1[k]; digits = 4))", d = abs(mod - dr3),
                     tol = max(10.0, 3sem), margin = 2.0, model = mod, dr3, n = length(sel)))
    end
    e2 = geomspace(0.02, 3.0, 18)
    for (g0, g1) in GB, k in 1:length(e2)-1
        sel = [i for i in eachindex(u.kind) if g0 < ps.labu[i] <= g1 && e2[k] <= u.rho[i] < e2[k+1] && !isnan(ps.ex[i])]
        length(sel) >= 10 || continue
        reg = g0 >= 1.0 && g1 <= 4.0 && e2[k] >= 0.05 && e2[k+1] <= 1.0
        twin = g1 <= 1.0 && e2[k+1] <= 0.1
        (reg || twin) || continue
        obs = nanmedian(log10.(clamp.(u.ueva_obs[sel] .- u.mu_single[sel], 1e-6, Inf)))
        # The DR3 stars in this sample all have a 5- or 6-parameter solution: for close low-contrast pairs those
        # are the minority with the smallest excess (two thirds of WDS pairs under 1 mag at 0.2-0.4" have only two
        # parameters). The model median is therefore weighted by the model's own probability of passing the
        # publication criterion. GAIATWIN_NO_FATE_WEIGHT=1 restores the unweighted median.
        wsel = (hasproperty(ps, :p5) && get(ENV, "GAIATWIN_NO_FATE_WEIGHT", "") != "1") ? ps.p5[sel] : ones(length(sel))
        mod = sum(wsel) > 0 ? wmedian(log10.(clamp.(ps.ex[sel] .+ single_extra.(u.G[sel]), 1e-6, Inf)), wsel) : NaN
        isnan(mod) && continue
        push!(rows, (; key = "R2|$(reg ? "regime" : "twins")|$g0|$(round(e2[k]; digits = 4))", d = abs(mod - obs),
                     tol = 0.3, margin = 0.02, model = mod, dr3 = obs, n = length(sel)))
    end
    ps.iso === nothing || append!(rows, score_r4(ps))
    return rows
end

"""
R4 (E2): AGIS-excluded fraction 1 − n_good/n_obs, model vs DR3, by ρ × ΔG, by
primary G, and for isolated controls. Provisional tolerance max(0.5 pct-pt,
3 SEM). The scan-angle clustering of model exclusions, ⟨cos 2(ψ − θ)⟩
weighted by P(excluded), is recorded in the scorecard's `model` column under
`R4scan|…`. It has no DR3 counterpart (DR3 has no per-transit flags), so it
becomes a target with DR4's `used_by_agis_al`.
"""
function score_r4(ps)
    rows = NamedTuple[]
    u = ps.u
    f_dr3 = [1 - u.astrometric_n_good_obs_al_dr3[i] / u.astrometric_n_obs_al[i] for i in eachindex(u.kind)]
    function push_bin!(key, sel, fm, fd)
        length(sel) >= 10 || return
        d = fd[sel]; md = sum(d) / length(d); sem = sqrt(sum(abs2, d .- md) / (length(d) - 1) / length(d))
        push!(rows, (; key, d = abs(nanmean(fm[sel]) - md), tol = max(0.005, 3sem), margin = 0.001,
                     model = nanmean(fm[sel]), dr3 = md, n = length(sel)))
    end
    e = geomspace(0.02, 3.0, 10)
    for (g0, g1) in GB, k in 1:length(e)-1
        sel = [i for i in eachindex(u.kind) if g0 < ps.labu[i] <= g1 && e[k] <= u.rho[i] < e[k+1] && !isnan(ps.fbad[i])]
        push_bin!("R4|rho|$g0|$(round(e[k]; digits = 4))", sel, ps.fbad, f_dr3)
        length(sel) >= 10 && push!(rows, (; key = "R4scan|$g0|$(round(e[k]; digits = 4))", d = 0.0, tol = Inf,
                                           margin = 0.0, model = nanmedian(ps.sang[sel]), dr3 = NaN, n = length(sel)))
    end
    GG = [(0.0, 6.0), (6.0, 8.0), (8.0, 10.0), (10.0, 13.0)]
    for (h0, h1) in GG
        sel = [i for i in eachindex(u.kind) if h0 <= u.G[i] < h1 && u.rho[i] < 1.0 && !isnan(ps.fbad[i])]
        push_bin!("R4|G1pairs|$h0", sel, ps.fbad, f_dr3)
        it = ps.iso.it
        fdi = [1 - it.astrometric_n_good_obs_al_dr3[i] / it.astrometric_n_obs_al[i] for i in eachindex(it.G)]
        seli = [i for i in eachindex(it.G) if h0 <= it.G[i] < h1 && !isnan(ps.iso.fi[i])]
        push_bin!("R4|iso|$h0", seli, ps.iso.fi, fdi)
    end
    return rows
end

"""
R5 (E4): per-transit survival of DR3-resolved secondaries (N14), model ⟨p_sm⟩
vs DR3 matched-transit ratio normalised by the field baseline, by (ΔG, ρ).
Provisional tolerance ±0.1.
"""
function score_r5(m)
    p = Arrow.Table(joinpath(DATA, "pairs_n14.arrow"))
    T = read_csv(joinpath(TGT, "n14_survival_vs_rho_dG.csv"))
    n = length(p.hip); ps = fill(NaN, n)
    @threads for i in 1:n
        tr = get(SCAN_ASTRO, p.gaia_source_id[i], nothing)
        (tr === nothing || length(tr) < 8) && continue
        r = GTr.project_al.(p.dE_mas[i], p.dN_mas[i], tr.psi)
        ph = GTr.sampling_phases(length(tr), (p.gaia_source_id[i] + SEED_OFFSET) % 2^31; sm = true)
        q = GTr.resolve_prob(m.onboard, m.optics, m.detector, p.G[i], p.dG[i], first.(r), last.(r), ph...)
        ps[i] = sum(q) / length(q)
    end
    ρ = hypot.(p.dE_mas, p.dN_mas) ./ 1e3
    rows = NamedTuple[]
    for k in eachindex(T[:n])
        (T[:n][k] >= 8) || continue
        d0, d1, r0, r1 = T[:dG_lo][k], T[:dG_hi][k], T[:rho_lo][k], T[:rho_hi][k]
        sel = [i for i in 1:n if d0 < p.dG[i] <= d1 && r0 < ρ[i] <= r1 && !isnan(ps[i])]
        length(sel) >= 8 || continue
        mod = nanmean(ps[sel])
        push!(rows, (; key = "R5|$d0|$r0", d = abs(mod - T[:dr3_norm][k]), tol = 0.1, margin = 0.02,
                     model = mod, dr3 = T[:dr3_norm][k], n = length(sel)))
    end
    return rows
end

"""
R6 (X2): the BP/RP flux-excess factor of the blend, ΔC* = C* − C*(primary alone),
model vs DR3 (DR3: C* − the isolated-control median), by (ρ, ΔG), for ORB6 and
DR3-pair primaries. Only for models whose IPD returns fitted G fluxes
(`WatershedIPD`). Provisional tolerance ±max(0.02, 3 SEM).
"""
function score_r6(m)
    m.ipd isa GTr.WatershedIPD || return NamedTuple[]
    t = Arrow.Table(joinpath(DATA, "ipd_sample.arrow"))
    n = length(t.kind)
    cs_dr3 = [coalesce(t.excess_dr3[i], NaN) - GTr.cstar_baseline(coalesce(t.bp_rp_arch[i], NaN)) for i in 1:n]
    iso = [i for i in 1:n if t.kind[i] == "isolated" && isfinite(cs_dr3[i])]
    base = nanmedian(cs_dr3[iso])
    dmod = fill(NaN, n)
    @threads for i in 1:n
        t.kind[i] == "isolated" && continue
        isfinite(cs_dr3[i]) || continue
        tr = get(SCAN_ASTRO, t.gaia_source_id[i], nothing)
        (tr === nothing || length(tr) < 8) && continue
        plx = coalesce(t.parallax[i], NaN); (isfinite(plx) && plx > 0) || continue
        dE, dN = offsets(t, i, tr)
        sim = simulate(m, tr, PairScene(t.G[i], t.dG_mist[i], dE, dN); seed = (t.gaia_source_id[i] + SEED_OFFSET) % 2^31)
        ph = GTr.pair_photometry(t.G[i], t.dG_mist[i], plx; blended = t.kind[i] == "orb6" && t.rho[i] < 1.0)
        ph.in_range || continue
        r = GTr.release_photometry(sim, ph)
        dmod[i] = r.Cstar - r.Cstar_primary
    end
    rows = NamedTuple[]
    e = geomspace(0.05, 4.0, 10)
    for (g0, g1) in GB, k in 1:length(e)-1
        sel = [i for i in 1:n if t.kind[i] != "isolated" && g0 < t.dG_mist[i] <= g1 && e[k] <= t.rho[i] < e[k+1] &&
               isfinite(dmod[i])]
        length(sel) >= 10 || continue
        d = cs_dr3[sel] .- base
        md = nanmedian(d); sem = 1.25 * sqrt(sum(abs2, d .- sum(d) / length(d)) / (length(d) - 1) / length(d))
        mod = nanmedian(dmod[sel])
        push!(rows, (; key = "R6|$g0|$(round(e[k]; digits = 4))", d = abs(mod - md), tol = max(0.02, 3sem),
                     margin = 0.003, model = mod, dr3 = md, n = length(sel)))
    end
    return rows
end

"""Paper II sep50 per (bin, ΔG); raw first crossing (no envelope) unless `envelope`."""
function score_r3(m; envelope = false, ntarg = 30, DG = collect(0.0:1.0:10.0), nrho = 30)
    P = read_csv(joinpath(TGT, "paper2_primaries.csv"))
    T = read_csv(joinpath(TGT, "paper2_sep50.csv"))
    RHO = geomspace(0.1, 6.0, nrho)
    rows = NamedTuple[]
    for b in ("bright", "mid", "faint")
        ks = [k for k in eachindex(P[:bin]) if P[:bin][k] == b && haskey(SCAN_ASTRO, Int64(P[:gaia_source_id][k]))]
        ks = first(ks, ntarg)
        grids = [zeros(length(DG), length(RHO)) for _ in ks]
        @threads for q in eachindex(ks)
            k = ks[q]; sid = Int64(P[:gaia_source_id][k]); tr = SCAN_ASTRO[sid]
            rng = GTr.keyed_rng(sid, :paper2_pa)
            for (a, dg) in enumerate(DG), (j, ρ) in enumerate(RHO)
                pa = 2π * rand(rng)
                r = GTr.project_al.(1e3ρ * sin(pa), 1e3ρ * cos(pa), tr.psi)
                ph = GTr.sampling_phases(length(tr), (sid + SEED_OFFSET) % 2^31 + j; sm = true)
                ps = GTr.resolve_prob(m.onboard, m.optics, m.detector, P[:G][k], dg, first.(r), last.(r), ph...)
                grids[q][a, j] = GTr.p_resolved(m.onboard, ps)
            end
        end
        g = sum(grids) ./ length(grids)
        for (a, dg) in enumerate(DG)
            y = envelope ? accumulate(max, g[a, :]) : g[a, :]
            j = findfirst(>=(0.5), y)
            s50 = j === nothing ? Inf : j == 1 ? RHO[1] :
                  exp(log(RHO[j-1]) + (0.5 - y[j-1]) / (y[j] - y[j-1]) * (log(RHO[j]) - log(RHO[j-1])))
            kk = findfirst(k -> T[:bin][k] == b && T[:dG][k] == dg, eachindex(T[:bin]))
            kk === nothing && continue
            reg = dg <= (b == "bright" ? 2.0 : 4.0)
            push!(rows, (; key = "R3|$(reg ? "regime" : "largedG")|$b|$dg", d = abs(s50 - T[:paper2_sep50][kk]),
                         tol = 0.25, margin = 0.03, model = s50, dr3 = T[:paper2_sep50][kk], n = length(ks)))
        end
    end
    return rows
end

function write_scorecard(path, rows)
    open(path, "w") do io
        println(io, "key,model,dr3,d,tol,pass,n")
        for r in rows
            println(io, join((r.key, round(r.model; digits = 4), round(r.dr3; digits = 4), round(r.d; digits = 4),
                              r.tol, r.d <= r.tol, r.n), ','))
        end
    end
end

counts(rows, prefix) = (p = [r.d <= r.tol for r in rows if startswith(r.key, prefix)]; "$(count(p))/$(length(p))")

function check_baseline(rows, tag)
    path = joinpath(TGT, "baseline_$tag.csv")
    if get(ENV, "GAIATWIN_WRITE_BASELINE", "") == "1"
        open(path, "w") do io
            println(io, "key,pass")
            foreach(r -> println(io, r.key, ',', r.d <= r.tol), rows)
        end
        @info "wrote baseline $path"
        return
    end
    isfile(path) || (@warn "no baseline for $tag"; return)
    base = Dict(split(l, ',')[1] => split(l, ',')[2] == "true" for l in readlines(path)[2:end])
    for r in rows
        haskey(base, r.key) || continue
        base[r.key] ? (@test r.d <= r.tol + r.margin) : (@test_broken r.d <= r.tol - r.margin)
    end
end

@testset "ladder scorecard (MIST ΔG, DR3 astrometric span)" begin
    models = Pair{String,Any}["rung1_v1" => rung1_v1()]
    isfile(joinpath(GTr.CALIB_E1_DIR, "sm_fit.json")) && push!(models, "rung1p5_e1" => rung1p5_e1(),
                                                               "rung1p5_e2" => rung1p5_e2(),
                                                               "rung2_e3" => rung2_e3(),
                                                               "rung2_e3_nomask" => rung2_e3(mask = false),
                                                               "rung1p5_e4" => rung1p5_e4(),
                                                               "rung2_e3b" => rung2_e3b(),
                                                               "rung2_ref" => rung2_ref(),
                                                               "rung2_wc" => rung2_wc())
    only = get(ENV, "GAIATWIN_LADDER", "")           # e.g. "rung2_e3" to score one model
    isempty(only) || filter!(p -> first(p) in split(only, ','), models)
    for (tag, m) in models
        GC.gc()
        rows = vcat(score_r1r2(per_star(m)), score_r3(m), score_r5(m), score_r6(m))
        write_scorecard(joinpath(OUT, "ladder_$tag.csv"), rows)
        @info "ladder $tag" R1 = counts(rows, "R1|") R4 = counts(rows, "R4|") R5 = counts(rows, "R5|") R6 = counts(rows, "R6|") R2_regime = counts(rows, "R2|regime") R2_twins = counts(rows, "R2|twins") R3_regime = counts(rows, "R3|regime") R3_largedG = counts(rows, "R3|largedG")
        check_baseline(rows, tag)
    end
end
