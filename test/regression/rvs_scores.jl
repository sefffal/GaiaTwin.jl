# R7 (RVS spectrum rung): DR3 RV time-series statistics of ORB6 and DR3-pair
# primaries vs the model, by (ρ, ΔG). Runs when the PHOENIX subset is present
# (GAIATWIN_SPECLIB or the default spectral-libs path) and rv_dr3.arrow exists
# (scripts/rvs/query_rv.py).
#
# The epoch noise floor σ0(G_RVS) is calibrated on the isolated controls from
# their DR3 rv_amplitude_robust: σ_iso = median(amp / d_n), d_n the expected
# range of n standard normals. Pairs are then predicted with no free parameter:
# orbital velocities from the ORB6 elements (q from MIST, ϖ from DR3), the
# window-offset coupling −0.146 km s⁻¹ mas⁻¹ against the rung-2 IPD centroid,
# and the composite spectrum. Target: median log10 rv_amplitude_robust per bin,
# provisional tolerance ±0.15 dex.

using Statistics: median

const RVF = joinpath(DATA, "rv_dr3.arrow")

function expected_range(n; draws = 4000)
    rng = Xoshiro(n)
    s = 0.0
    for _ in 1:draws
        x = randn(rng, n); s += maximum(x) - minimum(x)
    end
    return s / draws
end

function score_r7(m; lib = RVSLibrary(), inst = RVSInstrument())
    t = Arrow.Table(joinpath(DATA, "ipd_sample.arrow"))
    rv = Arrow.Table(RVF)
    rvi = Dict(rv.gaia_source_id[k] => k for k in eachindex(rv.gaia_source_id))
    get_rv(i) = (k = get(rvi, t.gaia_source_id[i], 0); k == 0 ? nothing : k)
    # ---- σ0(G_RVS) from isolated stars
    gb = [-Inf, 6.0, 7.0, 8.0, 9.0, 10.0, Inf]
    dn = Dict{Int,Float64}()
    σbin = [Float64[] for _ in 1:length(gb)-1]
    for i in eachindex(t.kind)
        t.kind[i] == "isolated" || continue
        k = get_rv(i); k === nothing && continue
        n = Int(coalesce(rv.rv_nb_transits[k], 0)); a = coalesce(rv.rv_amplitude_robust[k], NaN); g = coalesce(rv.grvs_mag[k], NaN)
        (n >= 3 && isfinite(a) && isfinite(g)) || continue
        d = get!(() -> expected_range(n), dn, n)
        push!(σbin[searchsortedlast(gb, g)], a / d)
    end
    σ0 = [isempty(v) ? NaN : median(v) for v in σbin]
    @info "R7 epoch floor σ0(G_RVS) [km/s] for G_RVS bins $(gb[2:end-1])" σ0 = round.(σ0; digits = 3)
    σ0_of(g) = (v = σ0[clamp(searchsortedlast(gb, g), 1, length(σ0))]; isfinite(v) ? v : nanmedian(σ0))
    # ---- pairs
    n = length(t.kind)
    amp_m = fill(NaN, n); amp_d = fill(NaN, n)
    @threads for i in 1:n
        k = get_rv(i); k === nothing && continue
        nep = Int(coalesce(rv.rv_nb_transits[k], 0)); a = coalesce(rv.rv_amplitude_robust[k], NaN)
        g = coalesce(rv.grvs_mag[k], NaN); plx = coalesce(t.parallax[i], NaN)
        (nep >= 3 && isfinite(a) && isfinite(g) && isfinite(plx) && plx > 0) || continue
        tr = get(SCAN_ASTRO, t.gaia_source_id[i], nothing)
        (tr === nothing || length(tr) < max(8, nep)) && continue
        iso = t.kind[i] == "isolated"
        dG = iso ? 30.0 : t.dG_mist[i]
        qm = coalesce(t.q_mist[i], NaN); q = isfinite(qm) ? qm : mlr_q(dG)
        βm = q / (1 + q)
        dE, dN = iso ? (zeros(length(tr)), zeros(length(tr))) : offsets(t, i, tr)
        sim = simulate(m, tr, PairScene(t.G[i], dG, dE, dN; beta_m = βm); seed = t.gaia_source_id[i] % 2^31)
        ph = GTr.pair_photometry(t.G[i], min(dG, 12.0), plx; blended = t.kind[i] == "orb6" && t.rho[i] < 1.0)
        ph.in_range || continue
        vo = zeros(length(tr), 2)
        if t.kind[i] == "orb6"
            ty = t_yr(tr)
            for j in eachindex(ty)
                vo[j, 1], vo[j, 2] = GTr.orbit_rv(ty[j], t.P_yr[i], t.a_arcsec[i], clamp(t.ecc[i], 0.0, 0.999),
                                                  t.inc_deg[i], t.omega_deg[i], t.T_yr[i], plx, q)
            end
        end
        # primary: DR3's own template parameters (what DR3 cross-correlated with; the
        # MS-only MIST scene mislabels the many giants among bright Hipparcos stars
        # as hot dwarfs); secondary: MIST main sequence
        tt = coalesce(rv.rv_template_teff[k], NaN); tg = coalesce(rv.rv_template_logg[k], NaN)
        pars = (; teff1 = isfinite(tt) ? tt : ph.primary.teff, logg1 = isfinite(tg) ? tg : ph.primary.logg,
                teff2 = ph.secondary.teff, logg2 = ph.secondary.logg)
        iso && (ph = (; ph.primary, secondary = merge(ph.secondary, (; G = 99.0, RP = 99.0)), ph.in_range))
        r = GTr.rvs_source(lib, inst, m.optics, tr, sim, ph, pars; v_orb = vo, beta_m = βm, n_epochs = nep,
                           sigma0 = σ0_of(g), sigma0_is_total = true, seed = t.gaia_source_id[i] % 2^31)
        amp_m[i] = r.stats.amplitude; amp_d[i] = a
    end
    rows = NamedTuple[]
    # isolated controls: the floor calibration reproduced (by G_RVS bin)
    gr = [coalesce(rv.grvs_mag[something(get_rv(i), 1)], NaN) for i in 1:n]
    for b in 1:length(gb)-1
        sel = [i for i in 1:n if t.kind[i] == "isolated" && isfinite(amp_m[i]) && gb[b] <= gr[i] < gb[b+1]]
        length(sel) >= 10 || continue
        md = median(log10.(max.(amp_d[sel], 1e-3))); mm = median(log10.(max.(amp_m[sel], 1e-3)))
        push!(rows, (; key = "R7iso|$(gb[b])", d = abs(mm - md), tol = 0.15, margin = 0.02, model = mm, dr3 = md, n = length(sel)))
    end
    e = geomspace(0.02, 4.0, 9)
    for (g0, g1) in GB, kk in 1:length(e)-1
        sel = [i for i in 1:n if t.kind[i] != "isolated" && isfinite(amp_m[i]) && g0 < t.dG_mist[i] <= g1 &&
               e[kk] <= t.rho[i] < e[kk+1]]
        length(sel) >= 10 || continue
        md = median(log10.(max.(amp_d[sel], 1e-3))); mm = median(log10.(max.(amp_m[sel], 1e-3)))
        push!(rows, (; key = "R7|$g0|$(round(e[kk]; digits = 4))", d = abs(mm - md), tol = 0.15, margin = 0.02,
                     model = mm, dr3 = md, n = length(sel)))
    end
    return rows
end

if isfile(RVF) && isdir(GTr.speclib_dir())
    @testset "R7 RVS spectrum rung (rung2_ref)" begin
        rows = score_r7(rung2_ref())
        write_scorecard(joinpath(OUT, "r7_rung2_ref.csv"), rows)
        @info "R7" pairs = counts(rows, "R7|") isolated = counts(rows, "R7iso|")
        check_baseline(rows, "rung2_ref_rvs")
    end
else
    @info "Skipping R7 (needs rv_dr3.arrow from scripts/rvs/query_rv.py and the PHOENIX subset)"
end
