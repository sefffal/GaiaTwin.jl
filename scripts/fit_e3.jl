# E3 fit: the significance thresholds of the rung-2 watershed IPD
# (κ, η), on DR3 ipd_frac_multi_peak with the beta-binomial likelihood of
# fit_e1.jl. The multi-peak flag and the masking come from the same
# segmentation, so these two parameters also set which secondaries are masked
# out of the centroid (and so the UEVA, R2). Blur and window are fixed at E1.
#
#   GAIATWIN_DATA=... julia --project=scripts scripts/fit_e3.jl [maxiter] [stride]
# `stride` subsamples the IPD sample (every stride-th star) to keep each
# evaluation cheap; the noisy windows use all 9 AF CCDs per transit.
# Writes data/calib/e3/ipd_fit.json.

include(joinpath(@__DIR__, "fit_e1.jl"))      # loaders, neldermead, likelihood pieces

const OUT3 = mkpath(joinpath(dirname(@__DIR__), "data", "calib", "e3"))

function e3_problem(scan, stride)
    t = Arrow.Table(joinpath(DATA, "ipd_sample.arrow"))
    keep = [i for i in eachindex(t.kind) if haskey(scan, t.gaia_source_id[i]) && length(scan[t.gaia_source_id[i]]) >= 8]
    keep = keep[1:stride:end]
    map(keep) do i
        tr = scan[t.gaia_source_id[i]]
        iso = t.kind[i] == "isolated"
        dE, dN = iso ? (zeros(length(tr)), zeros(length(tr))) : offsets(t, i, tr)
        r = GT.project_al.(dE, dN, tr.psi)
        (; G = t.G[i], dG = iso ? 30.0 : t.dG_mist[i], ral = first.(r), rac = last.(r), seed = t.gaia_source_id[i] % 2^31,
         n = Float64(t.astrometric_n_obs_al[i]), frac = Float64(t.ipd_frac_multi_peak[i]))
    end
end

function e3_nll(jobs, x, base)
    ipd = WatershedIPD(kappa = exp(clamp(x[1], -2, 3)), eta = exp(clamp(x[2], -12, 0)))
    p0, φ = 1 / (1 + exp(-x[3])), exp(x[4])
    nll = 0.0
    for j in jobs
        _, fl = GT.ccd_observations(ipd, base.optics, base.detector, base.windows, j.G, j.dG, j.ral, j.rac; seed = j.seed)
        pm = count(fl) / length(fl)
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

function main_e3(maxiter = 150, stride = 3)
    scan = load_scanlaw()
    base = rung1p5_e1()
    jobs = e3_problem(scan, stride)
    x0 = [log(3.0), log(1e-3), -4.8, 2.0]
    t0 = time(); f0 = e3_nll(jobs, x0, base)
    println("E3 IPD sample: $(length(jobs)) stars; nll at κ=3, η=1e-3: $(round(f0; digits = 1)) ($(round(time() - t0; digits = 1)) s/eval)")
    flush(stdout)
    x, f = neldermead(x -> e3_nll(jobs, x, base), x0, [0.5, 1.0, 0.5, 0.3]; maxiter, ftol = 0.5)
    open(joinpath(OUT3, "ipd_fit.json"), "w") do io
        JSON.print(io, Dict("x" => x, "nll" => f, "nll_x0" => f0, "n" => length(jobs), "stride" => stride,
                            "kappa" => exp(x[1]), "eta" => exp(x[2]), "p0" => 1 / (1 + exp(-x[3])), "phi" => exp(x[4])), 1)
    end
    println("E3 done: nll $(round(f0; digits = 1)) -> $(round(f; digits = 1)); κ = $(round(exp(x[1]); digits = 3)), η = $(round(exp(x[2]); sigdigits = 3))")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main_e3(parse(Int, get(ARGS, 1, "150")), parse(Int, get(ARGS, 2, "3")))
end
