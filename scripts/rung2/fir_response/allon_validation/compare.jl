# Response tables against the allon simulator and the test set on the test set's actual pair transits.
#
#   julia --project=<GaiaTempest> compare.jl <geometry.arrow> <val dir> <stars.arrow> <out.txt> <table1.arrow> [<table2.arrow> ...]
#
# (response-colour) Each table is read twice: with the pair's colours (GaiaTempest `colour_scales` at the stars' MIST
# BP − RP, from validate_sim.jl) for the own-SED comparison, and at the base colour (`UNIT_COLOUR`, both 5800 K) for
# the table-colour comparison; "colour off" rows show the own-SED comparison without the colour parameters. The IPD
# flux: the table's g_frac against the simulated (pair − single) flux / f, both colour conventions.
#
# Per table, read with GaiaTempest's own reader and lookups (FoVResponse: the transit's field-of-view column, the
# sign rule for rho_al < 0, |dG|, beyond-extent rules):
#   centroid  predicted offset c(G, dG, rho)·rho_al against the simulated noise-cancelled shift (pair minus same-seed
#             single star) on the same transit, at the table's colour convention (_tab) and with the stars' own SEDs
#             (_col); pulls in units of the test set's per-transit error sigma_t; star-level mean residuals.
#   multipeak per-transit flag probability p = p0 + (1 - p0) min(p_mp_transit, 0.99) (GaiaTempest ipd_flag_prob,
#             p0 = 1e-3) against the simulated flags (any of 9 windows) and the test set's realised `ipd` flags
#             (stars whose image holds only the companion); Bernoulli log-likelihood per transit, calibration bins.
#   detection the test set's det flag against p0 + (1 - p0) min(w q, 0.99), q = companion_detection_prob,
#             w the flag's region (stars with only the companion in the image; field sources can still set flags).
#   loss      the test set's loss flag against GaiaTempest's loss model (LossFates on the star's 5p design and
#             sigma_t) with the displacement = the table's predicted shift, and with the simulated shift (oracle).
using GaiaTempest, Arrow, Statistics, Printf
const GT = GaiaTempest
geo = Arrow.Table(ARGS[1]); S = Arrow.Table(ARGS[3]); outp = ARGS[4]; tabs = ARGS[5:end]
vfiles = filter(f -> endswith(f, ".arrow"), readdir(ARGS[2]; join = true))
V = Dict{Tuple{Int,Int},NamedTuple}()
for f in vfiles
    v = Arrow.Table(f)
    for i in eachindex(v.t)
        V[(v.star_id[i], v.t[i])] = (; st = v.shift_tab[i], sc = v.shift_col[i], mt = v.nmp_tab[i] > 0, mc = v.nmp_col[i] > 0,
                                     gt = v.gfrac_tab[i], gc = v.gfrac_col[i], bh = v.bprp_h[i], bc = v.bprp_c[i])
    end
end
srow = Dict(S.star_id[i] => i for i in eachindex(S.star_id))
keep = [i for i in eachindex(geo.t) if haskey(V, (geo.star_id[i], geo.t[i]))]
nneg = length(unique(geo.star_id[i] for i in keep if geo.Gc[i] < geo.Gh[i]))
keep = [i for i in keep if geo.Gc[i] >= geo.Gh[i]]   # a companion brighter than the host is resolved (labelling rule): not a table pair
nonf = count(i -> !(isfinite(V[(geo.star_id[i], geo.t[i])].st) && isfinite(V[(geo.star_id[i], geo.t[i])].sc)), keep)
println("$(length(keep)) transits with simulator output, $(length(unique(geo.star_id[keep]))) stars (dG >= 0; $nneg stars with dG < 0 left out); $nonf transits without a finite simulated centroid (window lost) left out of the centroid terms")
io = open(outp, "w")
println(io, "$(length(keep)) transits, $(length(unique(geo.star_id[keep]))) stars (dG >= 0; $nneg stars with dG < 0 left out); $nonf transits without a finite simulated centroid left out of the centroid terms")
pr(x...) = (println(io, x...); println(x...))
bern(y, p) = y ? log(p) : log1p(-p)
REF = 57936.375
for tp in tabs
    R = load_response_table(tp)
    pr("\n=== ", basename(tp), "  (", R.meta.table_version, "; ΔG ≤ ", R.dG[end], ")")
    det0 = DetectionFates(Int8[0])
    eal, eac = response_extent(R)
    rows = NamedTuple[]
    for sid in unique(geo.star_id[keep])
        ii = [i for i in keep if geo.star_id[i] == sid]
        r = srow[sid]; n = length(S.epoch[r])
        F = FoVResponse(R, collect(Int8, S.fov[r]))
        Gh = geo.Gh[ii[1]]; dG = geo.Gc[ii[1]] - Gh
        pred = zeros(length(ii)); pmp = zeros(length(ii)); q = zeros(length(ii))
        predt = zeros(length(ii)); pmpt = zeros(length(ii)); pred0 = zeros(length(ii)); gpc = zeros(length(ii)); gpt = zeros(length(ii))
        v1 = V[(sid, geo.t[ii[1]])]
        cs = colour_scales(R, Gh, dG, v1.bh, v1.bc)          # the pair's colours (dG >= 0: the host is the table's primary)
        U = UNIT_COLOUR
        for (k, i) in enumerate(ii)
            t = geo.t[i]; ral = geo.ral[i]; rac = geo.rac[i]
            inside = abs(ral) <= eal && abs(rac) <= eac
            pred[k] = inside ? GT.centroid_frac_sym_t(F, t, Gh, dG, ral, rac, cs)[1] * ral : 0.0
            predt[k] = inside ? GT.centroid_frac_sym_t(F, t, Gh, dG, ral, rac, U)[1] * ral : 0.0
            pmp[k] = inside ? ipd_multipeak_prob_t(F, t, Gh, abs(dG), dG < 0 ? -ral : ral, abs(rac), cs) : 0.0
            pmpt[k] = inside ? ipd_multipeak_prob_t(F, t, Gh, abs(dG), dG < 0 ? -ral : ral, abs(rac), U) : 0.0
            gpc[k] = inside ? ipd_flux_frac(F, Gh, min(dG, R.dG[end]), ral, rac, cs) : 0.0
            gpt[k] = inside ? ipd_flux_frac(F, Gh, min(dG, R.dG[end]), ral, rac, U) : 0.0
            q[k] = detection_region_weight(det0, hypot(ral, rac)) * companion_detection_prob(det0, R, Gh, dG, ral, rac)
        end
        # loss: GaiaTempest's model on the star's own design, displacement on every transit (0 where not a pair transit)
        ψ = collect(S.scan_pos_angle[r]); fal = collect(S.parallax_factor_al[r]); dt = (collect(S.epoch[r]) .- REF) ./ 365.25
        W = hcat(fal, sin.(ψ), cos.(ψ), dt .* sin.(ψ), dt .* cos.(ψ)); σ = collect(S.centroid_pos_error_al[r])
        L = LossFates(collect(Int8, S.loss[r]), W, σ)
        tt = geo.t[ii]
        sp = zeros(n); ss = zeros(n)
        sp[tt] .= pred; ss[tt] .= [(x = V[(sid, t)].sc; isfinite(x) ? x : 0.0) for t in tt]
        plp = loss_prob(L, sp, zeros(n))[tt]; pls = loss_prob(L, ss, zeros(n))[tt]
        for (k, i) in enumerate(ii)
            v = V[(sid, geo.t[i])]
            push!(rows, (; sid, G = Gh, dG, ral = geo.ral[i], rac = geo.rac[i], sig = geo.sig_t[i], pred = pred[k], predt = predt[k],
                         st = v.st, sc = v.sc, mt = v.mt, mc = v.mc, pmp = pmp[k], pmpt = pmpt[k], ipd = geo.ipd[i], det = geo.det[i],
                         q = q[k], nimg = geo.n_img[i], loss = geo.loss[i], plp = plp[k], pls = pls[k], gt = v.gt, gc = v.gc,
                         gpc = gpc[k], gpt = gpt[k]))
        end
    end
    # --- centroid
    for (lab, sel) in (("all", r -> true), ("G<=13", r -> r.G <= 13), ("13<G<=19", r -> 13 < r.G <= 19), ("G>19", r -> r.G > 19),
                       ("rho<300", r -> hypot(r.ral, r.rac) < 300), ("300-1500", r -> 300 <= hypot(r.ral, r.rac) < 1500),
                       ("|rac| 900-1500", r -> 900 <= abs(r.rac) < 1500 && abs(r.ral) < 1800), (">=1500", r -> hypot(r.ral, r.rac) >= 1500))
        x = filter(r -> sel(r) && isfinite(r.st) && isfinite(r.sc), rows); isempty(x) && continue
        for (ref, f, pf_) in (("sim_tab", r -> r.st, r -> r.predt), ("sim_col", r -> r.sc, r -> r.pred), ("sim_col colour off", r -> r.sc, r -> r.predt))
            z = [(f(r) - pf_(r)) / r.sig for r in x]; z0 = [f(r) / r.sig for r in x]
            pr(@sprintf("centroid %-15s vs %s: N %6d  rms pull %8.3f  mean %+7.3f  frac|z|>3 %.3f  chi2/N %9.2f  (no-response chi2/N %9.2f)  rms resid %.3f mas",
                        lab, ref, length(x), sqrt(mean(abs2, z)), mean(z), mean(abs.(z) .> 3), mean(abs2, z), mean(abs2, z0),
                        sqrt(mean(abs2, [f(r) - pf_(r) for r in x]))))
        end
    end
    # star-level: mean residual over a star's transits in units of its sigma/sqrt(N)
    for (ref, f, pf_) in (("sim_tab", r -> r.st, r -> r.predt), ("sim_col", r -> r.sc, r -> r.pred))
        zs = Float64[]
        for sid in unique(r.sid for r in rows)
            x = filter(r -> r.sid == sid && isfinite(r.st) && isfinite(r.sc), rows); isempty(x) && continue
            push!(zs, mean(f(r) - pf_(r) for r in x) / (sqrt(mean(abs2, [r.sig for r in x])) / sqrt(length(x))))
        end
        pr(@sprintf("centroid star-mean residual vs %s: %d stars, rms z %.2f, median |z| %.2f, frac |z|>3 %.3f", ref, length(zs),
                    sqrt(mean(abs2, zs)), median(abs.(zs)), mean(abs.(zs) .> 3)))
    end
    # --- multipeak
    for (ref, f, sel, pm_) in (("sim_tab", r -> r.mt, r -> true, r -> r.pmpt), ("sim_col", r -> r.mc, r -> true, r -> r.pmp),
                          ("sim_col colour off", r -> r.mc, r -> true, r -> r.pmpt),
                          ("testset ipd (n_img 1)", r -> r.ipd == 1, r -> r.nimg == 1 && r.ipd >= 0, r -> r.pmp))
        pf(r) = 1e-3 + (1 - 1e-3) * clamp(pm_(r), 0.0, 0.99)
        x = filter(sel, rows)
        ll = sum(bern(f(r), pf(r)) for r in x)
        pr(@sprintf("multipeak vs %-22s N %6d  observed rate %.3f  predicted %.3f  loglik/N %.4f", ref, length(x), mean(f.(x)), mean(pf.(x)), ll / length(x)))
        for (lo, hi) in ((0, 0.05), (0.05, 0.3), (0.3, 0.7), (0.7, 0.95), (0.95, 1.01))
            b = filter(r -> lo <= pm_(r) < hi, x); isempty(b) && continue
            pr(@sprintf("    p_mp_transit in [%.2f, %.2f): N %6d predicted %.3f observed %.3f", lo, hi, length(b), mean(pf.(b)), mean(f.(b))))
        end
    end
    # --- IPD flux: the secondary's share in the primary's amplitude, transit by transit (the catalogue G averages it)
    for (lab, sel) in (("all", r -> true), ("rho<300", r -> hypot(r.ral, r.rac) < 300), ("300-1500", r -> 300 <= hypot(r.ral, r.rac) < 1500),
                       (">=1500", r -> hypot(r.ral, r.rac) >= 1500))
        x = filter(r -> sel(r) && isfinite(r.gt) && isfinite(r.gc), rows); isempty(x) && continue
        for (ref, f, pf_) in (("sim_tab", r -> r.gt, r -> r.gpt), ("sim_col", r -> r.gc, r -> r.gpc), ("sim_col colour off", r -> r.gc, r -> r.gpt))
            d = [f(r) - pf_(r) for r in x]
            # star means: what the catalogue G sees (the flux error x f of each star, mag)
            sm = Float64[]
            for sid in unique(r.sid for r in x)
                y = filter(r -> r.sid == sid, x)
                push!(sm, 1.0857 * mean(f(r) - pf_(r) for r in y) * exp10(-0.4 * y[1].dG) / (1 + exp10(-0.4 * y[1].dG)))
            end
            pr(@sprintf("IPD flux %-9s vs %-18s: N %6d  mean resid %+.4f  rms resid %.4f  (sim mean %.4f)  star-mean G error rms %.4f mag, max %.4f",
                        lab, ref, length(x), mean(d), sqrt(mean(abs2, d)), mean(f.(x)), sqrt(mean(abs2, sm)), maximum(abs.(sm))))
        end
    end
    # --- detection
    x = filter(r -> r.nimg == 1, rows)
    pd(r) = 0.002 + (1 - 0.002) * min(r.q, 0.99)
    pr(@sprintf("detection vs testset det (n_img 1): N %d  observed %.3f  predicted %.3f  loglik/N %.4f", length(x), mean(r.det == 1 for r in x),
                mean(pd.(x)), mean(bern(r.det == 1, pd(r)) for r in x)))
    for (lo, hi) in ((0, 0.05), (0.05, 0.3), (0.3, 0.7), (0.7, 1.01))
        b = filter(r -> lo <= r.q < hi, x); isempty(b) && continue
        pr(@sprintf("    q in [%.2f, %.2f): N %6d predicted %.3f observed %.3f", lo, hi, length(b), mean(pd.(b)), mean(r.det == 1 for r in b)))
    end
    # --- reverse response: the stars whose companion is the BRIGHTER star (dG < 0, left out above). The simulator's
    # shift is then the host's own window, pulled by the companion: the table's c_frac_rev / p_mp_transit_rev at the
    # companion's G (both at the base colour, as the simulated shift_tab), against no response (GaiaTempest before them)
    rr = NamedTuple[]
    for sid in unique(geo.star_id[i] for i in eachindex(geo.t) if haskey(V, (geo.star_id[i], geo.t[i])) && geo.Gc[i] < geo.Gh[i])
        ii = [i for i in eachindex(geo.t) if geo.star_id[i] == sid && haskey(V, (sid, geo.t[i]))]
        Gc = geo.Gc[ii[1]]; adG = geo.Gh[ii[1]] - Gc
        for i in ii
            v = V[(sid, geo.t[i])]; ral = geo.ral[i]; rac = geo.rac[i]
            inside = abs(ral) <= eal && abs(rac) <= eac
            push!(rr, (; sid, ral, rac, sig = geo.sig_t[i], st = v.st, mt = v.mt,
                       pred = inside ? centroid_frac_rev(R, Gc, min(adG, R.dG[end]), abs(ral), abs(rac)) * ral : 0.0,
                       pmp = inside ? ipd_multipeak_prob_rev(R, Gc, min(adG, R.dG[end]), abs(ral), abs(rac)) : 0.0))
        end
    end
    if !isempty(rr)
        x = filter(r -> isfinite(r.st), rr)
        zr = [(r.st - r.pred) / r.sig for r in x]; zr0 = [r.st / r.sig for r in x]
        pr(@sprintf("reverse centroid (dG < 0, %d stars) vs sim_tab: N %d  chi2/N %.3f (no reverse response %.3f)  rms resid %.3f mas (none %.3f)  mean sim shift %+.3f pred %+.3f mas",
                    length(unique(r.sid for r in x)), length(x), mean(abs2, zr), mean(abs2, zr0), sqrt(mean(abs2, [r.st - r.pred for r in x])),
                    sqrt(mean(abs2, [r.st for r in x])), mean(r.st for r in x), mean(r.pred for r in x)))
        for sid in unique(r.sid for r in x)
            y = filter(r -> r.sid == sid, x)
            pr(@sprintf("    star %d: N %d  mean sim %+.3f  mean pred %+.3f mas  star-mean z %+.2f (none %+.2f)", sid, length(y), mean(r.st for r in y),
                        mean(r.pred for r in y), mean(r.st - r.pred for r in y) / (sqrt(mean(abs2, [r.sig for r in y])) / sqrt(length(y))),
                        mean(r.st for r in y) / (sqrt(mean(abs2, [r.sig for r in y])) / sqrt(length(y)))))
        end
        pfr(r) = 1e-3 + (1 - 1e-3) * clamp(r.pmp, 0.0, 0.99)
        pr(@sprintf("reverse multipeak vs sim_tab: N %d  observed rate %.3f  predicted %.3f  loglik/N %.4f (no reverse response %.4f)", length(x),
                    mean(r.mt for r in x), mean(pfr.(x)), mean(bern(r.mt, pfr(r)) for r in x), mean(bern(r.mt, 1e-3) for r in x)))
    end
    # --- loss
    pr(@sprintf("loss vs testset loss: N %d  observed %.4f  predicted (table shift) %.4f loglik/N %.4f  (simulated shift: %.4f, %.4f)",
                length(rows), mean(r.loss == 1 for r in rows), mean(r.plp for r in rows), mean(bern(r.loss == 1, clamp(r.plp, 1e-9, 1 - 1e-9)) for r in rows),
                mean(r.pls for r in rows), mean(bern(r.loss == 1, clamp(r.pls, 1e-9, 1 - 1e-9)) for r in rows)))
end
close(io)
