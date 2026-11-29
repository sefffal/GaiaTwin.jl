# R7f (RVS fates): DR3 deblended-transit fraction
# rv_nb_deblended_transits / rv_nb_transits, the surviving-transit ratio
# rv_nb_transits / (scan-law transits) of published sources (R7ntr, relative to the
# isolated median), and RV availability (radial_velocity published, which needs
# ≥ 2 surviving transits and < 10 % of them double-lined) of ORB6 and DR3-pair primaries vs the model (`rvs_fates`), by (ρ, ΔG).
# Isolated controls set the two baselines: the deblended fraction from unrelated
# neighbours (iso_rate) and the availability of single stars (a_iso), which
# multiplies the model's P(published). RVS transit counts are scaled from the
# astrometric ones by the isolated median ratio. Provisional tolerance ±0.1 in
# each fraction. Needs phot_dr3.arrow (scripts/phot/query_phot.py).

function score_rvs_fates(m; inst = RVSInstrument(), deblend_min_ac = 530.0, n_min = 2, dv_min = 25.0)
    t = Arrow.Table(joinpath(DATA, "ipd_sample.arrow"))
    ph = Arrow.Table(PHF)
    phi = Dict(ph.gaia_source_id[k] => k for k in eachindex(ph.gaia_source_id))
    n = length(t.kind)
    fdb_d = fill(NaN, n); has_d = fill(NaN, n); ntr = fill(0, n); nsv_d = fill(NaN, n)
    for i in 1:n
        k = get(phi, t.gaia_source_id[i], 0); k == 0 && continue
        tr = get(SCAN_ASTRO, t.gaia_source_id[i], nothing)
        (tr === nothing || length(tr) < 8) && continue
        ntr[i] = length(tr)
        nr = coalesce(ph.rv_nb_transits[k], 0)
        has_d[i] = nr > 0
        nr > 0 && (fdb_d[i] = coalesce(ph.rv_nb_deblended_transits[k], 0) / nr; nsv_d[i] = nr / length(tr))
    end
    iso = [i for i in 1:n if t.kind[i] == "isolated" && isfinite(has_d[i])]
    iso_rate = nanmean(fdb_d[iso]); a_iso = nanmean(has_d[iso])
    ratio = nanmedian([coalesce(ph.rv_nb_transits[phi[t.gaia_source_id[i]]], 0) / ntr[i] for i in iso if has_d[i] == 1])
    @info "R7f isolated baselines" iso_rate a_iso rvs_per_astro_transit = ratio
    fdb_m = fill(NaN, n); has_m = fill(NaN, n); nsv_m = fill(NaN, n)
    @threads for i in 1:n
        (t.kind[i] != "isolated" && isfinite(has_d[i])) || continue
        plx = coalesce(t.parallax[i], NaN); (isfinite(plx) && plx > 0) || continue
        tr = SCAN_ASTRO[t.gaia_source_id[i]]
        dE, dN = offsets(t, i, tr)
        sim = simulate(m, tr, PairScene(t.G[i], t.dG_mist[i], dE, dN); seed = t.gaia_source_id[i] % 2^31)
        phot = GTr.pair_photometry(t.G[i], min(t.dG_mist[i], 12.0), plx; blended = t.kind[i] == "orb6" && t.rho[i] < 1.0)
        phot.in_range || continue
        g1 = grvs_from_g_rp(phot.primary.G, phot.primary.RP); g2 = grvs_from_g_rp(phot.secondary.G, phot.secondary.RP)
        # DR3 pairs are catalogue-resolved by selection; ORB6 pairs as the on-board model says
        p_cat = t.kind[i] == "pair" ? 1.0 : GTr.p_resolved(m.onboard, sim.p_sm)
        vo = nothing
        if t.kind[i] == "orb6"                     # orbital RVs: double lines from the orbit as well as the window coupling
            qm = coalesce(t.q_mist[i], NaN); q = isfinite(qm) ? qm : mlr_q(t.dG_mist[i])
            ty = t_yr(tr); vo = zeros(length(tr), 2)
            for j in eachindex(ty)
                vo[j, 1], vo[j, 2] = GTr.orbit_rv(ty[j], t.P_yr[i], t.a_arcsec[i], clamp(t.ecc[i], 0.0, 0.999),
                                                  t.inc_deg[i], t.omega_deg[i], t.T_yr[i], plx, q)
            end
        end
        f = rvs_fates(sim, g1, g2; p_cat, inst, iso_rate, deblend_min_ac, v_orb = vo, dv_min)
        fdb_m[i] = sum(f.p_deblended) / length(f.p_deblended)
        nsv_m[i] = ratio * (1 - sum(f.p_removed) / length(f.p_removed))
        has_m[i] = a_iso * rv_published_prob(f; n_epochs = max(2, round(Int, ratio * length(tr))), n_min,
                                             seed = t.gaia_source_id[i] % 2^31)
    end
    rows = NamedTuple[]
    e = geomspace(0.02, 4.0, 13)
    for (g0, g1) in GB, kk in 1:length(e)-1
        sel = [i for i in 1:n if isfinite(has_m[i]) && g0 < t.dG_mist[i] <= g1 && e[kk] <= t.rho[i] < e[kk+1]]
        length(sel) >= 10 || continue
        push!(rows, (; key = "R7avail|$g0|$(round(e[kk]; digits = 4))", d = abs(nanmean(has_m[sel]) - nanmean(has_d[sel])),
                     tol = 0.1, margin = 0.01, model = nanmean(has_m[sel]), dr3 = nanmean(has_d[sel]), n = length(sel)))
        sd = [i for i in sel if isfinite(fdb_d[i])]
        length(sd) >= 10 || continue
        push!(rows, (; key = "R7ntr|$g0|$(round(e[kk]; digits = 4))", d = abs(nanmedian(nsv_m[sd]) - nanmedian(nsv_d[sd])) / ratio,
                     tol = 0.15, margin = 0.01, model = nanmedian(nsv_m[sd]) / ratio, dr3 = nanmedian(nsv_d[sd]) / ratio, n = length(sd)))
        push!(rows, (; key = "R7deb|$g0|$(round(e[kk]; digits = 4))", d = abs(nanmean(fdb_m[sd]) - nanmean(fdb_d[sd])),
                     tol = 0.1, margin = 0.01, model = nanmean(fdb_m[sd]), dr3 = nanmean(fdb_d[sd]), n = length(sd)))
    end
    return rows
end

if isfile(PHF)
    @testset "R7f RVS fates (rung2_ref)" begin
        rows = score_rvs_fates(rung2_ref())
        write_scorecard(joinpath(OUT, "rvsfate_rung2_ref.csv"), rows)
        @info "R7f" deblended = counts(rows, "R7deb|") surviving = counts(rows, "R7ntr|") availability = counts(rows, "R7avail|")
        check_baseline(rows, "rung2_ref_rvsfate")
    end
end
