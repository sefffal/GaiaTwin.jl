# P1 (epoch photometry): the DR3 per-CCD G flux scatter proxy
# s = phot_g_mean_flux_error · √phot_g_n_obs / phot_g_mean_flux of ORB6 and DR3-pair
# primaries vs the model, by (ρ, ΔG). Runs when phot_dr3.arrow exists
# (scripts/phot/query_phot.py).
#
# The relative calibration floor σ_floor(G) is calibrated on the isolated controls
# (quadrature difference of the DR3 proxy and the modelled photon + read-noise
# scatter, by G bin). Pairs are then predicted with no free parameter: the per-CCD
# G flux of the IPD fit from the noisy windows, scattered by the floor. Target:
# median log10 s per bin, provisional tolerance ±0.1 dex. P2 (data only for now)
# records the DR3 phot_variable_flag = VARIABLE rate per bin against the isolated
# rate.

const PHF = joinpath(DATA, "phot_dr3.arrow")

ccd_rel_scatter(F) = (v = vec(F); μ = sum(v) / length(v); sqrt(sum(abs2, v .- μ) / (length(v) - 1)) / μ)

function score_phot(m)
    t = Arrow.Table(joinpath(DATA, "ipd_sample.arrow"))
    ph = Arrow.Table(PHF)
    phi = Dict(ph.gaia_source_id[k] => k for k in eachindex(ph.gaia_source_id))
    n = length(t.kind)
    s_obs = fill(NaN, n); s_mod = fill(NaN, n); var = fill(false, n); has = fill(false, n)
    for i in 1:n
        k = get(phi, t.gaia_source_id[i], 0); k == 0 && continue
        f, e, no = coalesce(ph.phot_g_mean_flux[k], NaN), coalesce(ph.phot_g_mean_flux_error[k], NaN), coalesce(ph.phot_g_n_obs[k], 0)
        (isfinite(f) && isfinite(e) && no > 10) || continue
        s_obs[i] = e * sqrt(no) / f
        var[i] = ph.phot_variable_flag[k] == "VARIABLE"; has[i] = true
    end
    @threads for i in 1:n
        isfinite(s_obs[i]) || continue
        tr = get(SCAN_ASTRO, t.gaia_source_id[i], nothing)
        (tr === nothing || length(tr) < 8) && continue
        seed = (t.gaia_source_id[i] + parse(Int, get(ENV, "GAIATWIN_SEED_OFFSET", "0"))) % 2^31
        if t.kind[i] == "isolated"
            _, _, gf = GTr.ccd_observations(m.ipd, m.optics, m.detector, m.windows, t.G[i], 30.0,
                                            zeros(length(tr)), zeros(length(tr)); seed, return_flux = true)
        else
            dE, dN = offsets(t, i, tr)
            gf = simulate(m, tr, PairScene(t.G[i], t.dG_mist[i], dE, dN); seed).ccd_g_flux
        end
        s_mod[i] = ccd_rel_scatter(gf)
    end
    # ---- σ_floor(G) from isolated stars
    gb = [-Inf, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, Inf]
    fl = map(1:length(gb)-1) do b
        sel = [i for i in 1:n if t.kind[i] == "isolated" && isfinite(s_mod[i]) && gb[b] <= t.G[i] < gb[b+1]]
        length(sel) < 10 ? NaN : GTr.phot_floor(nanmedian(s_obs[sel]), nanmedian(s_mod[sel]))
    end
    @info "P1 relative per-CCD G floor by G bin $(gb[2:end-1])" floor = round.(fl; digits = 4)
    fl_of(g) = (v = fl[clamp(searchsortedlast(gb, g), 1, length(fl))]; isfinite(v) ? v : nanmedian(fl))
    s_tot = [hypot(s_mod[i], fl_of(t.G[i])) for i in 1:n]
    rows = NamedTuple[]
    for b in 1:length(gb)-1
        sel = [i for i in 1:n if t.kind[i] == "isolated" && isfinite(s_mod[i]) && gb[b] <= t.G[i] < gb[b+1]]
        length(sel) >= 10 || continue
        md = nanmedian(log10.(s_obs[sel])); mm = nanmedian(log10.(s_tot[sel]))
        push!(rows, (; key = "P1iso|$(gb[b])", d = abs(mm - md), tol = 0.1, margin = 0.02, model = mm, dr3 = md, n = length(sel)))
    end
    viso = (sel = [i for i in 1:n if t.kind[i] == "isolated" && has[i]]; count(var[sel]) / max(length(sel), 1))
    e = geomspace(0.02, 4.0, 13)
    for (g0, g1) in GB, kk in 1:length(e)-1
        sel = [i for i in 1:n if t.kind[i] != "isolated" && isfinite(s_mod[i]) && g0 < t.dG_mist[i] <= g1 &&
               e[kk] <= t.rho[i] < e[kk+1]]
        length(sel) >= 10 || continue
        md = nanmedian(log10.(s_obs[sel])); mm = nanmedian(log10.(s_tot[sel]))
        push!(rows, (; key = "P1|$g0|$(round(e[kk]; digits = 4))", d = abs(mm - md), tol = 0.1, margin = 0.02,
                     model = mm, dr3 = md, n = length(sel)))
        push!(rows, (; key = "P2|$g0|$(round(e[kk]; digits = 4))", d = 0.0, tol = Inf, margin = 0.0,
                     model = viso, dr3 = count(var[sel]) / length(sel), n = length(sel)))
    end
    return rows
end

if isfile(PHF)
    @testset "P1 epoch-photometry scatter (rung2_ref)" begin
        rows = score_phot(rung2_ref())
        write_scorecard(joinpath(OUT, "phot_rung2_ref.csv"), rows)
        @info "P1" pairs = counts(rows, "P1|") isolated = counts(rows, "P1iso|")
        check_baseline(filter(r -> !startswith(r.key, "P2"), rows), "rung2_ref_phot")
    end
else
    @info "Skipping P1 (needs phot_dr3.arrow from scripts/phot/query_phot.py)"
end
