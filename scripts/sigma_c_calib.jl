# Empirical per-transit centroid-response model error σ_c, calibrated on the DR3
# UEVA residuals (R2) of rung2_ref / rung2_wc. GaiaTempest principle 0 ("best
# physics where reliable, calibrate the rest").
#
# For every pair in ueva_sample the model is simulated once. Per-transit errors
#     δ_t ~ N(0, s² ρ_AL,t² + f²)     (one draw per transit, shared by its CCDs)
# are then added to the per-CCD centroids, and the robust AGIS update is re-run
# on a grid of s (fractional, dimensionless) and f (floor, mas). Common random
# numbers across the grid. In each (ΔG, ρ, G) bin the calibrated value is the
# one at which the model's median log10 UEVA excess equals DR3's; bootstrap
# over sources gives the 16–84 % interval. Bins where the model already
# exceeds DR3 at s = f = 0 are reported as "over": the response there is
# biased, and no added noise can fix it.
#
# usage:
#   GT_ROOT=$PWD GAIATWIN_DATA=... julia --project=scripts scripts/sigma_c_calib.jl [model] [out.csv]
#   model: rung2_ref (default) or rung2_wc

using GaiaTwin, Test, Arrow, Random, Printf, Statistics
using Base.Threads: @threads
const GTr = GaiaTwin
const R = joinpath(ENV["GT_ROOT"], "test", "regression")
src = read(joinpath(R, "runtests.jl"), String)
include_string(Main, replace(src[1:findfirst("@testset", src).start-1], "@__DIR__" => repr(R)))
lad = read(joinpath(R, "ladder_scores.jl"), String)
include_string(Main, lad[1:findfirst("@testset \"ladder", lad).start-1])

const S_GRID = [0.0, 0.005, 0.01, 0.015, 0.02, 0.03, 0.04, 0.06, 0.08, 0.12, 0.2]
const F_GRID = [0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.45, 0.7, 1.0, 1.5]
const G_BINS = [(-Inf, 8.0), (8.0, 10.0), (10.0, 13.0), (13.0, Inf)]
const RHO_BINS = geomspace(0.02, 1.0, 10)

function run_grid(m)
    u = Arrow.Table(joinpath(DATA, "ueva_sample.arrow"))
    n = length(u.kind)
    exs = fill(NaN, n, length(S_GRID)); exf = fill(NaN, n, length(F_GRID))
    ral2 = fill(NaN, n)
    @threads for i in 1:n
        tr = get(SCAN_ASTRO, u.gaia_source_id[i], nothing)
        (tr === nothing || length(tr) < 8) && continue
        dE, dN = offsets(u, i, tr)
        qm = coalesce(u.q_mist[i], NaN)
        q = isfinite(qm) ? qm : mlr_q(u.dG_mist[i])
        sc = PairScene(u.G[i], u.dG_mist[i], dE, dN; beta_m = q / (1 + q))
        seed = u.gaia_source_id[i] % 2^31
        sim = simulate(m, tr, sc; seed)
        X = sim.ccd_centroid
        z = randn(Xoshiro(seed + 1), size(X, 2))          # common random numbers across the grid
        ral2[i] = mean(abs2, sim.r_al)
        noise = (u.sig_AL[i], u.sig_att_radec[i], u.sig_cal[i])
        μ, _ = GTr.ueva_single(u.astrometric_n_good_obs_al_dr3[i], u.astrometric_matched_transits_dr3[i], noise...)
        ex(Y) = GTr.agis_update(m.agis, tr, Y; G = u.G[i], sigma_al = noise[1], sigma_att = noise[2],
                            sigma_cal = noise[3], seed).ueva - μ
        for (k, s) in enumerate(S_GRID)
            exs[i, k] = ex(X .+ (s .* abs.(sim.r_al) .* z)')
        end
        for (k, f) in enumerate(F_GRID)
            exf[i, k] = ex(X .+ (f .* z)')
        end
    end
    return (; u, exs, exf, ral2)
end

lg(x) = log10(clamp(x, 1e-6, Inf))

"""Grid value at which the median model log excess matches `target` (linear interpolation)."""
function match(grid, ex, sel, target)
    med = [nanmedian(lg.(ex[sel, k])) for k in eachindex(grid)]
    med[1] >= target && return 0.0, true
    for k in 2:length(grid)
        if med[k] >= target
            w = (target - med[k-1]) / (med[k] - med[k-1])
            return grid[k-1] + w * (grid[k] - grid[k-1]), false
        end
    end
    return Inf, false
end

function calibrate(res; nboot = 200)
    u = res.u
    obs = [lg(u.ueva_obs[i] - u.mu_single[i]) for i in eachindex(u.kind)]
    rows = NamedTuple[]
    for (g0, g1) in GB, (G0, G1) in vcat([(-Inf, Inf)], G_BINS), k in 1:length(RHO_BINS)-1
        sel = [i for i in eachindex(u.kind) if g0 < u.dG_mist[i] <= g1 && RHO_BINS[k] <= u.rho[i] < RHO_BINS[k+1] &&
               G0 <= u.G[i] < G1 && isfinite(res.exs[i, 1]) && isfinite(obs[i])]
        length(sel) >= 15 || continue
        tgt = nanmedian(obs[sel])
        s, over = match(S_GRID, res.exs, sel, tgt); f, _ = match(F_GRID, res.exf, sel, tgt)
        rng = Xoshiro(k + 100 * round(Int, 10g0) + (isfinite(G0) ? round(Int, G0) : 0))
        sb = Float64[]; fb = Float64[]
        for _ in 1:nboot
            b = sel[rand(rng, 1:length(sel), length(sel))]
            t = nanmedian(obs[b])
            push!(sb, match(S_GRID, res.exs, b, t)[1]); push!(fb, match(F_GRID, res.exf, b, t)[1])
        end
        q(v, p) = (w = sort(v); w[clamp(round(Int, p * length(w)), 1, length(w))])
        push!(rows, (; dG_lo = g0, dG_hi = g1, G_lo = G0, G_hi = G1, rho_lo = RHO_BINS[k], rho_hi = RHO_BINS[k+1], n = length(sel),
                     rho_al_rms = sqrt(nanmedian(res.ral2[sel])),
                     dr3 = tgt, model0 = nanmedian(lg.(res.exs[sel, 1])), over,
                     s, s_lo = q(sb, 0.16), s_hi = q(sb, 0.84), f, f_lo = q(fb, 0.16), f_hi = q(fb, 0.84)))
    end
    return rows
end

function main(tag = "rung2_ref", out = joinpath(ENV["GT_ROOT"], "tables", "sigma_c_$(tag).csv"))
    m = tag == "rung2_ref" ? rung2_ref() : tag == "rung2_wc" ? rung2_wc() : error("model $tag")
    rows = calibrate(run_grid(m))
    mkpath(dirname(out))
    open(out, "w") do io
        println(io, join(keys(rows[1]), ","))
        for r in rows
            println(io, join((v isa AbstractFloat ? @sprintf("%.4g", v) : string(v) for v in values(r)), ","))
        end
    end
    println("wrote $out ($(length(rows)) bins)")
end
main(ARGS...)
