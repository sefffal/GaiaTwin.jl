# W1 (fainter target beside a brighter neighbour): DR3 UEVA of the
# FAINTER star of a pair, relative to isolated controls of the same G, against the
# model with the roles swapped (the bright star as a ΔG < 0 neighbour, window
# priority on, simulated on the bright star's scan law). Sample from
# scripts/faint/build_faint_sample.py (faint_sample.arrow, faint_controls.arrow).
# Observable per bin: median log10(UEVA / μ_single) of the faint stars minus the
# controls' median at their G (DR3), against the model's log10 UEVA with the
# neighbour minus the same star simulated alone on the same transits (so the
# model's own single-star calibration offset cancels, as the controls' does in
# DR3). Provisional tolerance ±0.15 dex.

const FSF = joinpath(DATA, "faint_sample.arrow")

function score_faint(m)
    F = Arrow.Table(FSF); C = Arrow.Table(joinpath(DATA, "faint_controls.arrow"))
    nm(x) = coalesce(x, NaN)
    gb = collect(4.0:1.0:17.0)
    cr = [begin
              s = [nm(C.ueva_obs[i]) / nm(C.mu_single[i]) for i in eachindex(C.ueva_obs)
                   if gb[b] <= nm(C.phot_g_mean_mag_dr3[i]) < gb[b+1] && nm(C.mu_single[i]) > 0 && isfinite(nm(C.ueva_obs[i]))]
              length(s) >= 20 ? nanmedian(log10.(max.(s, 1e-4))) : NaN
          end for b in 1:length(gb)-1]
    n = length(F.G)
    obs = fill(NaN, n); mod = fill(NaN, n)
    for i in 1:n
        b = searchsortedlast(gb, nm(F.G[i])); (1 <= b < length(gb)) || continue
        r = nm(F.ueva_obs[i]) / nm(F.mu_single[i])
        (isfinite(r) && r > 0 && isfinite(cr[b])) && (obs[i] = log10(r) - cr[b])
    end
    @threads for i in 1:n
        isfinite(obs[i]) || continue
        tr = get(SCAN_ASTRO, F.bright_source_id[i], nothing)
        (tr === nothing || length(tr) < 8) && continue
        N, NF = Float64(nm(F.astrometric_n_good_obs_al_dr3[i])), Float64(nm(F.astrometric_matched_transits_dr3[i]))
        (N > 10 && NF > 5) || continue
        all(isfinite, (nm(F.sig_AL[i]), nm(F.sig_att_radec[i]), nm(F.sig_cal[i]))) || continue
        sc = PairScene(F.G[i], F.dG[i], F.dE_nb_mas[i], F.dN_nb_mas[i]; beta_m = 0.0, n = length(tr))
        sim = simulate(m, tr, sc; seed = F.gaia_source_id[i] % 2^31)
        count(.!sim.excluded) >= 6 || continue
        a = aggregate(m, tr, sim; N, NF, noise = (F.sig_AL[i], F.sig_att_radec[i], F.sig_cal[i]), G = F.G[i],
                      seed = F.gaia_source_id[i] % 2^31)
        s0 = simulate(m, tr, PairScene(F.G[i], 30.0, 0.0, 0.0; beta_m = 0.0, n = length(tr)); seed = F.gaia_source_id[i] % 2^31)
        a0 = aggregate(m, tr, s0; N, NF, noise = (F.sig_AL[i], F.sig_att_radec[i], F.sig_cal[i]), G = F.G[i],
                       seed = F.gaia_source_id[i] % 2^31)
        mod[i] = log10(max(a.ueva, 1e-8)) - log10(max(a0.ueva, 1e-8))
    end
    rows = NamedTuple[]
    for (g0, g1) in ((-3.0, 0.0), (-6.0, -3.0), (-9.0, -6.0)), (r0, r1) in ((0.6, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 3.0), (3.0, 5.0), (5.0, 10.0))
        sel = [i for i in 1:n if isfinite(mod[i]) && g0 < F.dG[i] <= g1 && r0 <= F.rho[i] < r1]
        length(sel) >= 10 || continue
        md = nanmedian(obs[sel]); mm = nanmedian(mod[sel])
        push!(rows, (; key = "W1|$g0|$r0", d = abs(mm - md), tol = 0.15, margin = 0.02, model = mm, dr3 = md, n = length(sel)))
    end
    return rows
end

if isfile(FSF)
    @testset "W1 faint target beside a bright neighbour (rung2_ref)" begin
        rows = score_faint(rung2_ref())
        write_scorecard(joinpath(OUT, "faint_rung2_ref.csv"), rows)
        @info "W1" faint_targets = counts(rows, "W1|")
        check_baseline(rows, "rung2_ref_faint")
    end
end
