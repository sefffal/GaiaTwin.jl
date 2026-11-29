# Scorecard of the source-creation detection model against DR3, a reference model vs the calibrated p_det.
#
#   julia +1.12.1 -t 12 --project=scripts scripts/onground/compare.jl <sm_components.arrow> <detection_fit.json> <out.csv> [ref_fit.json]
#
# The reference (column model_production) is the production p_sm (d_sm · box · S, no VPU threshold) or, with a
# fourth argument, that fit's p_det WITHOUT the VPU threshold (the det1 model: ref_fit.json = det1's
# detection_fit.json, git show b71d3b0:data/calib/onground/detection_fit.json). model_det is the given fit with the
# threshold (det2).
#
# Rows (key, model_production, model_det, dr3, tol, pass_production, pass_det, provenance):
#   P2|<bin>|<ΔG>|s10/s50/s90   Paper II thresholds (″); regime ΔG ≤ 4 (mid, faint) / ≤ 2 (bright), tolerance ±0.25″
#                               (R3's) on all three levels; larger ΔG reported with the same
#                               tolerance but marked `largedG` (known open);
#   WDS|<ρ>                     P(two DR3 sources), near-equal pairs, tolerance ±0.05;
#   N14|<ΔG>|<ρ>                matched-transit survival of resolved companions, tolerance ±0.1 (R5's);
#   N14_2p|<ΔG>|<ρ>             the model's 2p lower bound (V < 9) against DR3's 2p fraction: pass if model ≤ DR3 + 0.05;
#   ORB6|<G>|<ρ>                resolved fraction of ORB6 pairs (ΔG < 3), tolerance ±max(0.1, 2 SE);
#   EDGE|<G>|<ΔG>|<axis>        |p at the table edge − S beyond it| (GaiaTempest continuity), tolerance 1e-3;
#   CURVE|<bin>|<ΔG>|<ρ>        mean P(resolved) of the Paper II primaries (no DR3 value; the problem statement's
#                               numbers).

include(joinpath(@__DIR__, "model.jl"))
const GRIDF, FITF, OUTF = ARGS[1], ARGS[2], ARGS[3]
g = load_grid(GRIDF)
fit = JSON.parsefile(FITF)
θ = DetParams(e0 = fit["e0"], e1 = fit["e1"], e2 = fit["e2"], eps_gr = fit["eps_gr"])
REFF = get(ARGS, 4, "")
θp = isempty(REFF) ? DetParams(closure = false) :        # production p_sm (d_sm · box · S)
     (r = JSON.parsefile(REFF); DetParams(e0 = r["e0"], e1 = r["e1"], e2 = r["e2"], eps_gr = r["eps_gr"]))
EPS_LAB = JSON.parsefile(joinpath(GT.CALIB_E4_DIR, "sm_fit.json"))["epsilon"]

P2 = read_csv(joinpath(TGT, "paper2_primaries.csv"))
O6t = Arrow.Table(joinpath(DATA, "orb6_resolved_sample.arrow")); PN = Arrow.Table(joinpath(DATA, "pairs_n14.arrow"))
scan = load_scanlaw(union(Set(parse.(Int64, P2[:gaia_source_id])), Set{Int64}(collect(skipmissing(O6t.gaia_source_id))),
                          Set{Int64}(Int64.(PN.gaia_source_id))))
J = paper2_jobs(scan; npa = 4); W = wds_jobs(scan); O = orb6_jobs(scan); N14 = n14_jobs(scan)
T = paper2_targets()
TN = read_csv(joinpath(TGT, "n14_survival_vs_rho_dG.csv")); TB = read_csv(joinpath(TGT, "n14_survival_by_G1.csv"))

rows = NamedTuple[]
row!(key, mp, md, dr3, tol, prov; pass = (m -> abs(m - dr3) <= tol)) =
    push!(rows, (; key, mp, md, dr3, tol, pp = pass(mp), pd = pass(md), prov))

res = Dict{Symbol,Any}()
for (nm, th, thr) in ((:prod, θp, false), (:det, θ, true))
    THRESHOLD[] = thr                                    # the reference has no VPU threshold; every evaluation below
    A, _ = column(g, th)
    res[nm] = (; A, C = paper2_curves(A, g, J), w = wds_model(A, g, W), o = orb6_model(A, g, O), n = n14_model(A, g, N14))
end
for b in ("bright", "mid", "faint"), (a, dG) in enumerate(P2_DG)
    tg = T[b]; k = findfirst(==(dG), tg.dG)
    reg = dG <= (b == "bright" ? 2.0 : 4.0)
    for (lv, f, tv) in (("s10", 0.1, tg.s10[k]), ("s50", 0.5, tg.s50[k]), ("s90", 0.9, tg.s90[k]))
        row!("P2|$b|$dG|$lv", crossing(res[:prod].C[b][a, :], f), crossing(res[:det].C[b][a, :], f), tv, 0.25,
             (reg ? "regime;" : "largedG;") * tg.prov[k])
    end
end
for (j, r) in enumerate(W.rho)
    row!("WDS|$r", res[:prod].w[j], res[:det].w[j], W.k[j] / W.n[j], 0.05, "data")
end
function n14bin(r, sel, c)
    w = [r[i][1] for i in sel]; s = [r[i][c] for i in sel]; ok = isfinite.(s) .& (w .> 0)
    sum(w[ok] .* s[ok]) / sum(w[ok])
end
for k in eachindex(TN[:n])
    pf(TN[:n][k]) >= 8 || continue
    d0, d1, r0, r1 = pf(TN[:dG_lo][k]), pf(TN[:dG_hi][k]), pf(TN[:rho_lo][k]), pf(TN[:rho_hi][k])
    sel = [i for i in eachindex(N14) if d0 < N14[i].dG <= d1 && r0 < N14[i].rho <= r1]
    length(sel) >= 8 || continue
    row!("N14|$d0|$r0", n14bin(res[:prod].n, sel, 2), n14bin(res[:det].n, sel, 2), pf(TN[:dr3_norm][k]), 0.1, "data;survivors")
    kb = [q for q in eachindex(TB[:n]) if TB[:db][q] == "($(TN[:dG_lo][k]), $(TN[:dG_hi][k])]" && TB[:rb][q] == "($(TN[:rho_lo][k]), $(TN[:rho_hi][k])]"]
    n2 = sum(pf(TB[:n][q]) for q in kb; init = 0.0)
    if n2 >= 8
        tp = sum(pf(TB[:n][q]) * pf(TB[:two_param][q]) for q in kb) / n2
        row!("N14_2p|$d0|$r0", n14bin(res[:prod].n, sel, 3), n14bin(res[:det].n, sel, 3), tp, 0.05, "data;lower-bound";
             pass = m -> !(m > tp + 0.05))
    end
end
Gs = [j.G for j in O.jobs]
for (g0, g1) in ((0, 6), (6, 8), (8, 13)), (r0, r1) in ((0.18, 0.3), (0.3, 0.45), (0.45, 0.7), (0.7, 1.0), (1.0, 1.5), (1.5, 6.0))
    sel = [i for i in eachindex(O.y) if g0 <= Gs[i] < g1 && r0 <= O.rho[i] < r1 && O.dG[i] < 3]
    length(sel) >= 5 || continue
    y = sum(O.y[sel]) / length(sel); se = sqrt(max(y * (1 - y), 0.05) / length(sel))
    m(p) = sum(EPS_LAB .+ (1 - 2EPS_LAB) .* p[sel]) / length(sel)
    row!("ORB6|$g0-$g1|$r0-$r1", m(res[:prod].o), m(res[:det].o), y, max(0.1, 2se), "data;n=$(length(sel))")
end
# continuity at the table edge, GaiaTempest's rule: inside the extent the table, beyond it S
for G in (5.0, 8.0, 12.0, 17.0, 19.0), dG in (0.0, 3.0, 6.0, 9.0), (ax, f) in (("al", r -> (r, 0.0)), ("ac", r -> (0.0, r)), ("diag", r -> (r, r)))
    e = g.ral[end]
    ain, cin = f(e - 1e-6); aout, cout = f(e + 1e-6)
    pin_p = interp(res[:prod].A, g, G, dG, ain, cin); pin_d = interp(res[:det].A, g, G, dG, ain, cin)
    s = veto(dG, hypot(aout, cout)); sv = s * onboard_detect_prob(ONB, G + dG)
    row!("EDGE|$G|$dG|$ax", abs(pin_p - s), abs(pin_d - sv), 0.0, 1e-3, "continuity")
end
for b in ("mid", "bright"), dG in (0.0, 3.0, 6.0), ρ in (0.3, 0.4, 0.5, 0.6, 0.8, 0.9, 1.0, 1.1, 1.25, 1.5)
    a = findfirst(==(dG), P2_DG)
    yp = res[:prod].C[b][a, :]; yd = res[:det].C[b][a, :]
    ip(y) = (j = searchsortedlast(P2_RHO, ρ); j < 1 ? y[1] : j >= length(P2_RHO) ? y[end] :
             y[j] + (y[j+1] - y[j]) * (log(ρ) - log(P2_RHO[j])) / (log(P2_RHO[j+1]) - log(P2_RHO[j])))
    push!(rows, (; key = "CURVE|$b|$dG|$ρ", mp = ip(yp), md = ip(yd), dr3 = NaN, tol = NaN, pp = true, pd = true, prov = "P(resolved)"))
end
open(OUTF, "w") do io
    println(io, "key,model_production,model_det,dr3,tol,pass_production,pass_det,provenance")
    for r in rows
        println(io, join((r.key, round(r.mp; digits = 4), round(r.md; digits = 4), round(r.dr3; digits = 4), r.tol, r.pp, r.pd, r.prov), ','))
    end
end
cnt(pfx, f) = (s = [r for r in rows if startswith(r.key, pfx) && f(r)]; (count(r -> r.pp, s), count(r -> r.pd, s), length(s)))
for (lab, pfx, f) in (("Paper II regime", "P2|", r -> startswith(r.prov, "regime")), ("Paper II large dG", "P2|", r -> startswith(r.prov, "largedG")),
                      ("WDS", "WDS|", r -> true), ("N14 survival", "N14|", r -> true), ("N14 2p bound", "N14_2p|", r -> true),
                      ("ORB6", "ORB6|", r -> true), ("edge", "EDGE|", r -> true))
    a, b, n = cnt(pfx, f)
    @printf("%-18s production %2d/%2d   p_det %2d/%2d\n", lab, a, n, b, n)
end
println("wrote $OUTF")
