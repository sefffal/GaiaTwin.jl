# I1/I2 (image proxies): DR3 ipd_frac_odd_win and duplicated_source of
# ORB6 and DR3-pair primaries by (ρ, ΔG). An odd window (truncated or multi-gate)
# "invariably means" the VPU detected a nearby source, so the model is
# I1 = 100 · mean_t[p_sm,t · overlap_t · fainter_t], with overlap when the
# secondary's own AF window intersects the target's (|ρ_AL| < 2 hw_al, |ρ_AC| <
# 2 hw_ac of the 18 × 12 window), and only if the target is the fainter of the two:
# a window conflict truncates the lower-priority (fainter) window. Without that
# rule the model gives 13–50 % at 0.7–1.7″ where DR3 primaries show 0.00 %
# (2026-11-06). The isolated rate is added as a baseline. Tolerance max(5 pct-pt,
# 3 SEM). I2 (duplicated_source rate) is data only for now. Needs phot_dr3.arrow.

function score_image_proxies(m)
    t = Arrow.Table(joinpath(DATA, "ipd_sample.arrow"))
    ph = Arrow.Table(PHF)
    phi = Dict(ph.gaia_source_id[k] => k for k in eachindex(ph.gaia_source_id))
    n = length(t.kind)
    ow_d = fill(NaN, n); dup = fill(false, n); ow_m = fill(NaN, n)
    for i in 1:n
        k = get(phi, t.gaia_source_id[i], 0); k == 0 && continue
        ow_d[i] = coalesce(ph.ipd_frac_odd_win[k], NaN); dup[i] = ph.duplicated_source[k]
    end
    iso = [i for i in 1:n if t.kind[i] == "isolated" && isfinite(ow_d[i])]
    base = nanmean(ow_d[iso]); dup_iso = count(dup[iso]) / length(iso)
    hal, hac = 9 * GTr.PIX_AL, 6 * GTr.PIX_AC
    @threads for i in 1:n
        (t.kind[i] != "isolated" && isfinite(ow_d[i])) || continue
        tr = get(SCAN_ASTRO, t.gaia_source_id[i], nothing)
        (tr === nothing || length(tr) < 8) && continue
        dE, dN = offsets(t, i, tr)
        sim = simulate(m, tr, PairScene(t.G[i], t.dG_mist[i], dE, dN); seed = t.gaia_source_id[i] % 2^31)
        ov = (abs.(sim.r_al) .< 2hal) .& (abs.(sim.r_ac) .< 2hac)
        fainter = t.dG_mist[i] < 0                 # the catalogue primary is the brighter one here
        ow_m[i] = base + (100 - base) * fainter * sum(clamp.(sim.p_sm, 0, 1) .* ov) / length(ov)
    end
    rows = NamedTuple[]
    e = geomspace(0.02, 4.0, 13)
    for (g0, g1) in GB, kk in 1:length(e)-1
        sel = [i for i in 1:n if isfinite(ow_m[i]) && g0 < t.dG_mist[i] <= g1 && e[kk] <= t.rho[i] < e[kk+1]]
        length(sel) >= 10 || continue
        o = ow_d[sel]; md = nanmean(o); sem = sqrt(sum(abs2, o .- md) / (length(o) - 1) / length(o))
        push!(rows, (; key = "I1|$g0|$(round(e[kk]; digits = 4))", d = abs(nanmean(ow_m[sel]) - md), tol = max(5.0, 3sem),
                     margin = 0.5, model = nanmean(ow_m[sel]), dr3 = md, n = length(sel)))
        push!(rows, (; key = "I2|$g0|$(round(e[kk]; digits = 4))", d = 0.0, tol = Inf, margin = 0.0,
                     model = dup_iso, dr3 = count(dup[sel]) / length(sel), n = length(sel)))
    end
    return rows
end

if isfile(PHF)
    @testset "I1 odd windows (rung2_ref)" begin
        rows = score_image_proxies(rung2_ref())
        write_scorecard(joinpath(OUT, "imgproxy_rung2_ref.csv"), rows)
        @info "I1" odd_windows = counts(rows, "I1|")
        check_baseline(filter(r -> startswith(r.key, "I1"), rows), "rung2_ref_imgproxy")
    end
end
