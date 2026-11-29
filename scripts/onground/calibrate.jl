# Fit the in-box (and on-ground) detection efficiencies of the source-creation model (model.jl) to DR3.
#
#   julia +1.12.1 -t 12 --project=scripts scripts/onground/calibrate.jl <sm_components.arrow> [maxiter]
#
# Free: e0, e1, e2 (logit ε_in = e0 + e1 ΔG + e2 (G − 9)) and ε_gr (logit-parametrised). Fixed: everything else
# (the SM test, the conflict box and the N14 veto of the production table; the companion's VPU threshold
# (GaiaTwin VPUThreshold, data/calib/onground/vpu_threshold.json); N_MIN = 5; DR3 duplicate radius 0.18″).
# The det1 fit (b71d3b0, no threshold) is evaluated first, without and with the threshold, for the before/after.
# Likelihood, all DR3:
#   ORB6   Bernoulli on `dr3_resolved` (1,2xx pairs, G 2.5–11), p = ε + (1 − 2ε) P(resolved), ε = 0.0700549 the
#          label-error rate of the E4 on-board fit (data/calib/e4/sm_fit.json), held fixed;
#   WDS    binomial on the number of near-equal pairs with two DR3 sources at ρ = 0.2, 0.3, 0.4″;
#   N14    Gaussian on the binned matched-transit survival of DR3-resolved Hipparcos companions (ΔG < 6,
#          ρ 0.5–2″), model = E[K | K ≥ 5]/N weighted by P(resolved), σ² = 0.2²/n + 0.05² (0.2: spread of the
#          per-pair survival; 0.05: the field-baseline normalisation and the scan-law prediction).
# Paper II is NOT in the likelihood: its thresholds below ΔG 8.5–9.5 (mid, faint) are a prior joined to the
# large-ΔG data, and its bright-bin low-ΔG anchor is ORB9, the same orbit catalogue as ORB6 (double counting).
# It is the scored comparison (compare.jl).
# Writes data/calib/onground/detection_fit.json.

include(joinpath(@__DIR__, "model.jl"))

const GRIDF = ARGS[1]
const MAXITER = parse(Int, get(ARGS, 2, "200"))
const EPS_LAB = JSON.parsefile(joinpath(GT.CALIB_E4_DIR, "sm_fit.json"))["epsilon"]

g = load_grid(GRIDF)
P2 = read_csv(joinpath(TGT, "paper2_primaries.csv"))
O6t = Arrow.Table(joinpath(DATA, "orb6_resolved_sample.arrow"))
PN = Arrow.Table(joinpath(DATA, "pairs_n14.arrow"))
ids = union(Set(parse.(Int64, P2[:gaia_source_id])), Set{Int64}(collect(skipmissing(O6t.gaia_source_id))),
            Set{Int64}(Int64.(PN.gaia_source_id)))
t0 = time(); scan = load_scanlaw(ids)
println("scan laws: $(length(scan)) ($(round(time() - t0; digits = 1)) s)"); flush(stdout)
O = orb6_jobs(scan); W = wds_jobs(scan); N14 = n14_jobs(scan)
TN = read_csv(joinpath(TGT, "n14_survival_vs_rho_dG.csv"))
n14_bins = [k for k in eachindex(TN[:n]) if pf(TN[:rho_hi][k]) <= 2.0 && pf(TN[:dG_hi][k]) <= 6.0 && pf(TN[:n][k]) >= 8]
n14_sel = [[i for i in eachindex(N14) if pf(TN[:dG_lo][k]) < N14[i].dG <= pf(TN[:dG_hi][k]) &&
            pf(TN[:rho_lo][k]) < N14[i].rho <= pf(TN[:rho_hi][k])] for k in n14_bins]
println("ORB6 $(length(O.jobs)) pairs ($(sum(O.y)) resolved); WDS $(Int.(W.n)) pairs; N14 $(length(N14)) pairs in $(length(n14_bins)) bins")

unpack(x) = DetParams(e0 = x[1], e1 = x[2], e2 = x[3], eps_gr = σ(x[4]))

function terms(θ)
    A, _ = column(g, θ)
    po = orb6_model(A, g, O)
    l_orb6 = -sum(O.y[i] ? log(EPS_LAB + (1 - 2EPS_LAB) * po[i]) : log(1 - EPS_LAB - (1 - 2EPS_LAB) * po[i]) for i in eachindex(po))
    pw = wds_model(A, g, W)
    l_wds = -sum(W.k[j] * log(max(pw[j], 1e-12)) + (W.n[j] - W.k[j]) * log(max(1 - pw[j], 1e-12)) for j in eachindex(pw))
    r = n14_model(A, g, N14)
    surv = map(n14_sel) do sel
        w = [r[i][1] for i in sel]; s = [r[i][2] for i in sel]
        ok = isfinite.(s) .& (w .> 0)
        sum(w[ok] .* s[ok]) / sum(w[ok])
    end
    two = map(n14_sel) do sel
        w = [r[i][1] for i in sel]; s = [r[i][3] for i in sel]
        ok = isfinite.(s) .& (w .> 0)
        sum(w[ok] .* s[ok]) / sum(w[ok])
    end
    l_n14 = sum(begin
        n = pf(TN[:n][k]); σ2 = 0.2^2 / n + 0.05^2
        (surv[q] - pf(TN[:dr3_norm][k]))^2 / (2σ2)
    end for (q, k) in enumerate(n14_bins))
    return (; l_orb6, l_wds, l_n14, total = l_orb6 + l_wds + l_n14, pw, surv, two, po)
end

function neldermead(f, x0, step; maxiter = 200, xtol = 1e-3, ftol = 0.05)
    n = length(x0)
    α, β, γ, δ = 1.0, 1.0 + 2 / n, 0.75 - 1 / 2n, 1.0 - 1 / n
    S = [copy(x0)]; for i in 1:n; x = copy(x0); x[i] += step[i]; push!(S, x); end
    F = [f(x) for x in S]
    for it in 1:maxiter
        o = sortperm(F); S, F = S[o], F[o]
        (maximum(maximum(abs.(s .- S[1])) for s in S) < xtol && F[end] - F[1] < ftol) && break
        c = sum(S[1:n]) / n
        xr = c .+ α .* (c .- S[end]); fr = f(xr)
        if fr < F[1]
            xe = c .+ β .* (xr .- c); fe = f(xe)
            fe < fr ? ((S[end], F[end]) = (xe, fe)) : ((S[end], F[end]) = (xr, fr))
        elseif fr < F[n]
            S[end], F[end] = xr, fr
        else
            xc = fr < F[end] ? c .+ γ .* (xr .- c) : c .- γ .* (c .- S[end]); fc = f(xc)
            if fc < min(fr, F[end]); S[end], F[end] = xc, fc
            else; for i in 2:n+1; S[i] = S[1] .+ δ .* (S[i] .- S[1]); F[i] = f(S[i]); end; end
        end
        it % 5 == 0 && (println("  it $it  nll = $(round(minimum(F); digits = 2))  x = $(round.(S[argmin(F)]; digits = 3))"); flush(stdout))
    end
    i = argmin(F); return S[i], F[i]
end

# before/after: the det1 parameters (git b71d3b0) without the threshold (det1 itself) and with it (no refit)
const DET1 = JSON.parse(read(`git -C $(@__DIR__) show b71d3b0:data/calib/onground/detection_fit.json`, String))
θ1 = DetParams(e0 = DET1["e0"], e1 = DET1["e1"], e2 = DET1["e2"], eps_gr = DET1["eps_gr"])
THRESHOLD[] = false; det1 = terms(θ1); THRESHOLD[] = true; det1v = terms(θ1)
@printf("det1 params, no threshold (det1): nll ORB6 %.2f  WDS %.2f  N14 %.2f  total %.2f\n", det1.l_orb6, det1.l_wds, det1.l_n14, det1.total)
@printf("det1 params, with threshold:      nll ORB6 %.2f  WDS %.2f  N14 %.2f  total %.2f\n", det1v.l_orb6, det1v.l_wds, det1v.l_n14, det1v.total)
base = terms(DetParams(closure = false))
@printf("production p_sm: nll ORB6 %.1f  WDS %.1f  N14 %.1f\n", base.l_orb6, base.l_wds, base.l_n14); flush(stdout)
x0 = [DET1["e0"], DET1["e1"], DET1["e2"], log(DET1["eps_gr"] / (1 - DET1["eps_gr"]))]   # start at det1
xb, fb = neldermead(x -> terms(unpack(x)).total, x0, [0.5, 0.15, 0.15, 1.5]; maxiter = MAXITER)
θ = unpack(xb); fit = terms(θ)
# the on-ground channel switched off, everything else refitted: is ε_gr needed by DR3?
xn, fn = neldermead(x -> terms(unpack(vcat(x, -Inf))).total, xb[1:3], [0.3, 0.1, 0.1]; maxiter = MAXITER)
fit0 = terms(unpack(vcat(xn, -Inf)))
@printf("fit: e0 %.3f e1 %.3f e2 %.3f eps_gr %.4f   nll ORB6 %.1f WDS %.1f N14 %.1f total %.2f\n",
        θ.e0, θ.e1, θ.e2, θ.eps_gr, fit.l_orb6, fit.l_wds, fit.l_n14, fit.total)
@printf("fit, eps_gr = 0: e0 %.3f e1 %.3f e2 %.3f   nll ORB6 %.1f WDS %.1f N14 %.1f total %.2f (Δ = %.2f)\n",
        xn..., fit0.l_orb6, fit0.l_wds, fit0.l_n14, fit0.total, fit0.total - fit.total)
@printf("WDS P(two) 0.2/0.3/0.4″: DR3 %.3f %.3f %.3f  fit %.3f %.3f %.3f\n", (W.k ./ W.n)..., fit.pw...)
for (q, k) in enumerate(n14_bins)
    @printf("N14 ΔG %s–%s ρ %s–%s: survival DR3 %.2f model %.2f (production %.2f); model 2p lower bound %.2f\n",
            TN[:dG_lo][k], TN[:dG_hi][k], TN[:rho_lo][k], TN[:rho_hi][k], pf(TN[:dr3_norm][k]), fit.surv[q], base.surv[q], fit.two[q])
end
# the adopted DR3 model: ε_gr is kept only if DR3 asks for it (Δnll > 2 per parameter); otherwise 0
use_gr = fit0.total - fit.total > 2.0
θa = use_gr ? θ : unpack(vcat(xn, -Inf)); fa = use_gr ? fit : fit0
mkpath(CAL)
out = Dict(
    "model" => "p_det = V(G + dG) * S(dG, rho) * [D + (1 - D) w], D = 1 - (1 - d_sm [o + (1 - o) eps_in]) (1 - eps_gr p_mp_c), V the companion's VPU threshold; see scripts/onground/model.jl",
    "version" => "det2",
    "threshold" => Dict(string(f) => getfield(ONB.inner.vpu, f) for f in fieldnames(VPUThreshold)),
    "threshold_source" => "GaiaTwin VPUThreshold defaults = data/calib/onground/vpu_threshold.json (scripts/onground/fit_vpu_threshold.py)",
    "det1_comparison" => Dict("params" => Dict(k => DET1[k] for k in ("e0", "e1", "e2", "eps_gr")),
        "nll_no_threshold" => Dict("orb6" => det1.l_orb6, "wds" => det1.l_wds, "n14" => det1.l_n14, "total" => det1.total),
        "nll_with_threshold" => Dict("orb6" => det1v.l_orb6, "wds" => det1v.l_wds, "n14" => det1v.l_n14, "total" => det1v.total),
        "wds_no_threshold" => det1.pw, "n14_no_threshold" => det1.surv),
    "eps_in" => "logit eps_in = e0 + e1 dG + e2 (G - $(G_PIVOT)), G the primary's (table) magnitude",
    "e0" => θa.e0, "e1" => θa.e1, "e2" => θa.e2, "eps_gr" => θa.eps_gr,
    "eps_gr_free_fit" => Dict("e0" => θ.e0, "e1" => θ.e1, "e2" => θ.e2, "eps_gr" => θ.eps_gr, "nll" => fit.total),
    "eps_gr_zero_fit" => Dict("e0" => xn[1], "e1" => xn[2], "e2" => xn[3], "nll" => fit0.total),
    "eps_gr_adopted_rule" => "kept only if it lowers the DR3 nll by more than 2; DR3 created no sources from IDU multi-peak detections (Holl+2023b §3.1), DR4 does (Holl+2023b §7.7; DR4 data model matched_multi_peak_transits)",
    "nll" => Dict("orb6" => fa.l_orb6, "wds" => fa.l_wds, "n14" => fa.l_n14, "total" => fa.total),
    "nll_production_p_sm" => Dict("orb6" => base.l_orb6, "wds" => base.l_wds, "n14" => base.l_n14, "total" => base.total),
    "wds_two" => Dict("rho" => W.rho, "dr3" => W.k ./ W.n, "model" => fa.pw, "model_production" => base.pw),
    "n14" => [Dict("dG" => (pf(TN[:dG_lo][k]), pf(TN[:dG_hi][k])), "rho" => (pf(TN[:rho_lo][k]), pf(TN[:rho_hi][k])),
                   "dr3" => pf(TN[:dr3_norm][k]), "model" => fa.surv[q], "model_production" => base.surv[q],
                   "model_2p_lower_bound" => fa.two[q]) for (q, k) in enumerate(n14_bins)],
    "fixed" => Dict("N_MIN" => N_MIN, "dup_radius_mas_DR3" => DUP_DR3, "eps_label_orb6" => EPS_LAB,
                    "box_al_mas" => BOX_AL, "box_ac_mas" => BOX_AC, "veto" => sprint(show, ONB),
                    "closure_u0" => CLOSURE_U0, "G_pivot" => G_PIVOT),
    "inputs" => Dict("sm_components" => GRIDF, "sm_components_meta" => g.meta,
                     "orb6" => joinpath(DATA, "orb6_resolved_sample.arrow"), "n14" => joinpath(DATA, "pairs_n14.arrow"),
                     "n14_targets" => joinpath(TGT, "n14_survival_vs_rho_dG.csv"),
                     "wds" => joinpath(CAL, "targets", "wds_near_equal_two.csv"), "scanlaw" => joinpath(DATA, "scanlaw_dr3.arrow")),
    "date" => "2026-11-27")
const FITOUT = joinpath(CAL, "detection_fit.json")
open(FITOUT, "w") do io; JSON.print(io, out, 1); end
println("wrote ", FITOUT, use_gr ? " (eps_gr kept)" : " (eps_gr = 0 adopted)")
