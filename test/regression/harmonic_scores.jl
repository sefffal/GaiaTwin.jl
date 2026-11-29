# H1: 2ψ harmonic of the per-CCD G flux against DR3 `ipd_gof_harmonic_amplitude` (in (E)DR3
# that column was computed from the IPD G flux, not the IPD goodness of fit, so it is scored as a flux statistic).
# Amplitude = sqrt(c2² + s2²) of ln F = c0 + c2 cos 2ψ + s2 sin 2ψ over the AF observations of a source. The floor
# (isolated stars: uncalibrated IPD fluxes) is the quadrature difference of the DR3 and model medians of isolated
# stars and is added in quadrature to every pair. Bins: |ΔG| × ρ with ≥ 10 pairs; target = median, tol 0.1 dex.
# Needs phot_dr3.arrow (scripts/phot/query_phot.py). Include after ladder_scores.jl's definitions.

function flux_harmonic(F, psi)
    y = Float64[]; c = Float64[]; s = Float64[]
    for t in axes(F, 2), k in axes(F, 1)
        f = F[k, t]; (isfinite(f) && f > 0) || continue
        push!(y, log(f)); push!(c, cos(2psi[t])); push!(s, sin(2psi[t]))
    end
    length(y) < 20 && return NaN
    b = hcat(ones(length(y)), c, s) \ y
    return hypot(b[2], b[3])
end

function score_h1(m)
    t = Arrow.Table(joinpath(DATA, "ipd_sample.arrow")); ph = Arrow.Table(joinpath(DATA, "phot_dr3.arrow"))
    phi = Dict(ph.gaia_source_id[k] => k for k in eachindex(ph.gaia_source_id))
    n = length(t.kind); obs = fill(NaN, n); mod = fill(NaN, n)
    for i in 1:n
        k = get(phi, t.gaia_source_id[i], 0); k == 0 && continue
        obs[i] = coalesce(ph.ipd_gof_harmonic_amplitude[k], NaN)
    end
    @threads for i in 1:n
        isfinite(obs[i]) || continue
        tr = get(SCAN_ASTRO, t.gaia_source_id[i], nothing)
        (tr === nothing || length(tr) < 8) && continue
        seed = (t.gaia_source_id[i] + SEED_OFFSET) % 2^31
        if t.kind[i] == "isolated"
            _, _, gf = GTr.ccd_observations(m.ipd, m.optics, m.detector, m.windows, t.G[i], 30.0, zeros(length(tr)), zeros(length(tr)); seed, return_flux = true)
        else
            (ismissing(t.dG_mist[i]) || !isfinite(t.dG_mist[i])) && continue
            dE, dN = offsets(t, i, tr)
            gf = simulate(m, tr, PairScene(t.G[i], t.dG_mist[i], dE, dN); seed).ccd_g_flux
        end
        mod[i] = flux_harmonic(gf, tr.psi)
    end
    iso = [i for i in 1:n if t.kind[i] == "isolated" && isfinite(mod[i])]
    fl = sqrt(max(nanmedian(obs[iso])^2 - nanmedian(mod[iso])^2, 0.0))
    @info "H1 flux-harmonic floor from isolated stars" floor = round(fl; digits = 4) n = length(iso)
    rows = NamedTuple[]
    re = [0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.6, 0.8, 1.2, 2.0, 4.0]
    for (g0, g1) in ((0.0, 1.0), (1.0, 2.5), (2.5, 5.0), (5.0, 12.0)), k in 1:length(re)-1
        sel = [i for i in 1:n if t.kind[i] != "isolated" && isfinite(mod[i]) && !ismissing(t.rho[i]) &&
               g0 < abs(t.dG_mist[i]) <= g1 && re[k] < t.rho[i] <= re[k+1]]
        length(sel) >= 10 || continue
        md = log10(nanmedian(obs[sel])); mm = log10(nanmedian(hypot.(mod[sel], fl)))
        push!(rows, (; key = "H1|$g0|$(re[k])", d = abs(mm - md), tol = 0.1, margin = 0.02, model = mm, dr3 = md, n = length(sel)))
    end
    return rows
end
