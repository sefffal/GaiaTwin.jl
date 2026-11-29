# E1 refit: refit the rung-1.5 IPD and on-board parameters on the
# DR3 calibration samples, with MIST ΔG labels, the flight window table, the
# gate table, the full SM field and the DR3 astrometric span.
#
#   GAIATWIN_DATA=... julia --project=scripts scripts/fit_e1.jl [ipd|sm|both] [maxiter]
#
# Same likelihoods as GaiaTempest fwdmodel/calib/fit_ipd.py and fit_sm.py:
#   IPD: beta-binomial on k = round(ipd_frac/100 · n_obs_al), mean p0 + (1−p0)·model,
#        concentration φ, 3 % uniform outlier component; free σ_AL, σ_AC, log κ,
#        log η, logit p0, log φ (the window is no longer free: it is the flight table).
#   SM:  Bernoulli on the ORB6 `dr3_resolved` flag (ρ 0.05–6″, ΔV ≤ 9), with the
#        exact Poisson-binomial P(resolved) and an explicit label-error rate ε
#        (p = ε + (1 − 2ε) p_model: ORB6 orbit/identification errors); free
#        log κ_SM, log η_SM, n_min, conflict_al, conflict_ac, logit ε.
#        Paper II held out.
# Writes data/calib/e1/{ipd_fit,sm_fit}.json.

using GaiaTwin, Arrow, JSON
using SpecialFunctions: loggamma, logbeta
const GT = GaiaTwin

const DATA = ENV["GAIATWIN_DATA"]
const OUTDIR = mkpath(joinpath(dirname(@__DIR__), "data", "calib", "e1"))

function load_scanlaw()
    t = Arrow.Table(joinpath(DATA, "scanlaw_dr3.arrow"))
    idx = Dict{Int64,Vector{Int}}()
    for (i, s) in enumerate(t.source_id)
        push!(get!(idx, s, Int[]), i)
    end
    return Dict(k => filter(DR3, Transits(t.jd[v], t.psi[v], t.parallax_factor_al[v])) for (k, v) in idx)
end

function offsets(t, i, tr)
    if t.kind[i] == "orb6"
        return relative_position(t_yr(tr), t.P_yr[i], 1e3 * t.a_arcsec[i], clamp(t.ecc[i], 0.0, 0.999),
                                 t.inc_deg[i], t.Omega_deg[i], t.omega_deg[i], t.T_yr[i])
    end
    n = length(tr)
    return fill(t.dE_mas[i], n), fill(t.dN_mas[i], n)
end

"""Adaptive Nelder–Mead (Gao & Han 2012), minimising f from x0 with initial steps `step`."""
function neldermead(f, x0, step; maxiter = 300, xtol = 1e-2, ftol = 0.3, log = true)
    n = length(x0)
    α, β, γ, δ = 1.0, 1.0 + 2 / n, 0.75 - 1 / 2n, 1.0 - 1 / n
    S = [copy(x0)]
    for i in 1:n
        x = copy(x0); x[i] += step[i]; push!(S, x)
    end
    F = [f(x) for x in S]
    for it in 1:maxiter
        o = sortperm(F); S, F = S[o], F[o]
        if maximum(maximum(abs.(s .- S[1])) for s in S) < xtol && F[end] - F[1] < ftol
            break
        end
        c = sum(S[1:n]) / n
        xr = c .+ α .* (c .- S[end]); fr = f(xr)
        if fr < F[1]
            xe = c .+ β .* (xr .- c); fe = f(xe)
            fe < fr ? (S[end], F[end]) = (xe, fe) : (S[end], F[end]) = (xr, fr)
        elseif fr < F[n]
            S[end], F[end] = xr, fr
        else
            xc = fr < F[end] ? c .+ γ .* (xr .- c) : c .- γ .* (c .- S[end])
            fc = f(xc)
            if fc < min(fr, F[end])
                S[end], F[end] = xc, fc
            else
                for i in 2:n+1
                    S[i] = S[1] .+ δ .* (S[i] .- S[1]); F[i] = f(S[i])
                end
            end
        end
        log && it % 10 == 0 && println("  it $it  f = $(round(minimum(F); digits = 2))  x = $(round.(S[argmin(F)]; digits = 3))")
        flush(stdout)
    end
    i = argmin(F)
    return S[i], F[i]
end

clear_psf_cache() = lock(() -> empty!(GT._PSF_CACHE), GT._PSF_LOCK)

# ---------------------------------------------------------------- IPD
function ipd_problem(scan)
    t = Arrow.Table(joinpath(DATA, "ipd_sample.arrow"))
    keep = [i for i in eachindex(t.kind) if haskey(scan, t.gaia_source_id[i]) && length(scan[t.gaia_source_id[i]]) >= 8]
    jobs = map(keep) do i
        tr = scan[t.gaia_source_id[i]]
        iso = t.kind[i] == "isolated"
        dE, dN = iso ? (zeros(length(tr)), zeros(length(tr))) : offsets(t, i, tr)
        r = GT.project_al.(dE, dN, tr.psi)
        ral, rac = repeat(first.(r), 2), repeat(last.(r), 2)
        ph = GT.sampling_phases(length(ral), t.gaia_source_id[i] % 2^31)
        (; iso, G = t.G[i], dG = t.dG_mist[i], ral, rac, ph,
         n = Float64(t.astrometric_n_obs_al[i]), frac = Float64(t.ipd_frac_multi_peak[i]))
    end
    return jobs
end

function ipd_unpack(x)
    optics = SeparablePSF(sigma_al = clamp(x[1], 1, 150), sigma_ac = clamp(x[2], 1, 400))
    mp = ProminenceMultipeak(kappa = exp(clamp(x[3], -3, 4)), eta = exp(clamp(x[4], -12, 0)))
    return optics, mp, 1 / (1 + exp(-x[5])), exp(x[6])
end

function ipd_nll(jobs, x)
    optics, mp, p0, φ = ipd_unpack(x)
    m = rung1p5(optics = optics, multipeak = mp)
    clear_psf_cache()
    nll = 0.0
    for j in jobs
        pm = j.iso ? 0.0 :
             sum(GT.multipeak_prob(m.multipeak, m.optics, m.detector, m.windows, j.G, j.dG, j.ral, j.rac, j.ph...)) / length(j.ral)
        μ = clamp(p0 + (1 - p0) * pm, 1e-4, 1 - 1e-4)
        n = j.n; k = clamp(round(j.frac / 100 * n), 0, n)
        a, b = μ * φ, (1 - μ) * φ
        lbb = loggamma(n + 1) - loggamma(k + 1) - loggamma(n - k + 1) + logbeta(k + a, n - k + b) - logbeta(a, b)
        l1, l2 = log(0.97) + lbb, log(0.03) - log(n + 1)
        ll = max(l1, l2) + log1p(exp(-abs(l1 - l2)))
        isfinite(ll) && (nll -= ll)
    end
    return nll
end

# ---------------------------------------------------------------- SM
function sm_problem(scan)
    t = Arrow.Table(joinpath(DATA, "orb6_resolved_sample.arrow"))
    keep = [i for i in eachindex(t.kind) if haskey(scan, t.gaia_source_id[i]) && length(scan[t.gaia_source_id[i]]) >= 8 &&
            t.dG[i] <= 9]
    map(keep) do i
        tr = scan[t.gaia_source_id[i]]
        dE, dN = offsets(t, i, tr)
        r = GT.project_al.(dE, dN, tr.psi)
        (; G = t.G[i], dG = t.dG_mist[i], ral = first.(r), rac = last.(r),
         ph = GT.sampling_phases(length(tr), t.gaia_source_id[i] % 2^31; sm = true), y = t.dr3_resolved[i])
    end
end

sm_unpack(x) = SMResolution(kappa_sm = exp(clamp(x[1], -3, 5)), eta_sm = exp(clamp(x[2], -8, 3)),
                            n_min = clamp(x[3], 1, 40), conflict_al = clamp(x[4], 0, 3000),
                            conflict_ac = clamp(x[5], 0, 3000), field = :full, exact = true)
sm_eps(x) = length(x) > 5 ? 0.5 / (1 + exp(-x[6])) : 0.0

# GAIATWIN_VETO=1: refit the on-board parameters with the E4 contrast veto in
# place (data/calib/e4/veto_fit.json); output goes to data/calib/e4/sm_fit.json.
const WITH_VETO = get(ENV, "GAIATWIN_VETO", "") == "1"
function with_veto(on)
    WITH_VETO || return on
    v = JSON.parsefile(joinpath(GT.CALIB_E4_DIR, "veto_fit.json"))
    return VetoOnboard(inner = on, c = v["c"], a = v["a"], w = v["w"], floor = v["floor"])
end

function sm_nll(jobs, x, optics)
    m = rung1p5(optics = optics, onboard = with_veto(sm_unpack(x)))
    nll = 0.0
    for j in jobs
        ps = GT.resolve_prob(m.onboard, m.optics, m.detector, j.G, j.dG, j.ral, j.rac, j.ph...)
        ε = sm_eps(x)
        p = clamp(ε + (1 - 2ε) * GT.p_resolved(m.onboard, ps), 1e-3, 1 - 1e-3)
        nll -= j.y ? log(p) : log(1 - p)
    end
    return nll
end

# ---------------------------------------------------------------- main
function main(what = "both", maxiter = 300)
    scan = load_scanlaw()
    v1 = JSON.parsefile(joinpath(GT.CALIB_DIR, "ipd_fit.json"))
    x_ipd = Float64.(v1["x"])
    if what in ("ipd", "both") && !WITH_VETO
        jobs = ipd_problem(scan)
        println("IPD sample: $(length(jobs)) stars"); flush(stdout)
        t0 = time(); f0 = ipd_nll(jobs, x_ipd)
        println("IPD nll at v1 = $(round(f0; digits = 1))  ($(round(time() - t0; digits = 1)) s/eval)"); flush(stdout)
        x_ipd, f = neldermead(x -> ipd_nll(jobs, x), x_ipd, [8.0, 40.0, 0.5, 0.5, 0.5, 0.3]; maxiter, ftol = 0.5)
        optics, mp, p0, φ = ipd_unpack(x_ipd)
        open(joinpath(OUTDIR, "ipd_fit.json"), "w") do io
            JSON.print(io, Dict("x" => x_ipd, "nll" => f, "nll_v1" => f0, "n" => length(jobs), "p0" => p0, "phi" => φ,
                                "names" => ["sigma_al", "sigma_ac", "log_kappa", "log_eta", "logit_p0", "log_phi"],
                                "params" => Dict("sigma_al" => optics.sigma_al, "sigma_ac" => optics.sigma_ac,
                                                 "kappa" => mp.kappa, "eta" => mp.eta)), 1)
        end
        println("IPD done: nll $(round(f0; digits = 1)) -> $(round(f; digits = 1)); x = $(round.(x_ipd; digits = 3))")
    end
    if isfile(joinpath(OUTDIR, "ipd_fit.json"))
        x_ipd = Float64.(JSON.parsefile(joinpath(OUTDIR, "ipd_fit.json"))["x"])
    end
    if what in ("sm", "both")
        optics, _, _, _ = ipd_unpack(x_ipd)
        clear_psf_cache()
        jobs = sm_problem(scan)
        x0 = vcat(Float64.(JSON.parsefile(joinpath(GT.CALIB_DIR, "sm_fit.json"))["x"]), -3.0)
        println("SM sample: $(length(jobs)) ORB6 pairs"); flush(stdout)
        t0 = time(); f0 = sm_nll(jobs, x0, optics)
        println("SM nll at v1 = $(round(f0; digits = 1))  ($(round(time() - t0; digits = 1)) s/eval)"); flush(stdout)
        x, f = neldermead(x -> sm_nll(jobs, x, optics), x0, [0.5, 0.5, 2.0, 200.0, 200.0, 1.0]; maxiter)
        on = sm_unpack(x)
        open(joinpath(WITH_VETO ? mkpath(GT.CALIB_E4_DIR) : OUTDIR, "sm_fit.json"), "w") do io
            JSON.print(io, Dict("x" => x, "nll" => f, "nll_v1" => f0, "n_orb6" => length(jobs), "epsilon" => sm_eps(x),
                                "kappa_sm" => on.kappa_sm, "eta_sm" => on.eta_sm, "n_min" => on.n_min,
                                "conflict_al" => on.conflict_al, "conflict_ac" => on.conflict_ac), 1)
        end
        println("SM done: nll $(round(f0; digits = 1)) -> $(round(f; digits = 1)); x = $(round.(x; digits = 3))")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(get(ARGS, 1, "both"), parse(Int, get(ARGS, 2, "300")))
end
