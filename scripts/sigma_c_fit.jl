# Fit σ_c(ρ_AL, ΔG) = sqrt((a(ΔG) c_frac)² + b²), a(ΔG) = a0 + a1 min(ΔG, 2.5), to the per-bin calibration of
# scripts/sigma_c_calib.jl (all-G bins, those where the model is below DR3), with
# c_frac from the E1 response (rung1p5_e1, what GaiaTempest's table holds), and
# write the calibrated grid GaiaTempest reads: tables/sigma_c_grid_<tag>.csv
# (columns dG, rho_al, c_frac_e1, sigma_c, sigma_c_lo, sigma_c_hi).
#
#   julia --project=scripts scripts/sigma_c_fit.jl [rung2_ref|rung2_wc]
using GaiaTwin, Printf, Random, Statistics
const GT = GaiaTwin

const DG_MID = Dict(-0.1 => 0.45, 1.0 => 1.75, 2.5 => 3.25, 4.0 => 5.5)

function cfrac(m, dG, r; G = 8.0)
    r <= 0 && return (f = 10^(-0.4dG); f / (1 + f))
    c = 0.0
    for k in 1:8
        c += GT.centroid_offset(m.ipd, m.optics, m.detector, m.windows, G, dG, [r], [0.0], GT.sampling_phases(1, 11 + k)...)[1]
    end
    return c / 8 / r
end

function readbins(path)
    L = readlines(path); h = split(L[1], ',')
    rows = [Dict(zip(h, split(l, ','))) for l in L[2:end]]
    filter(r -> r["G_lo"] == "-Inf" && r["G_hi"] == "Inf" && r["over"] == "false", rows)
end

aof(a0, a1, dG) = a0 + a1 * min(dG, 2.5)
sig(a0, a1, b, c, dG) = sqrt((aof(a0, a1, dG) * c)^2 + b^2)
function fit(x, d, y, e)
    best = (Inf, 0.0, 0.0, 0.0)
    for a0 in 0.0:0.0025:0.15, a1 in 0.0:0.0025:0.06, b in 0.0:0.00025:0.006
        χ = sum(((sig.(a0, a1, b, x, d) .- y) ./ e) .^ 2)
        χ < best[1] && (best = (χ, a0, a1, b))
    end
    return best
end

function main(tag = "rung2_ref")
    root = dirname(@__DIR__)
    bins = readbins(joinpath(root, "tables", "sigma_c_$(tag).csv"))
    e1 = rung1p5_e1()
    x = [cfrac(e1, DG_MID[parse(Float64, b["dG_lo"])], parse(Float64, b["rho_al_rms"])) for b in bins]
    y = [parse(Float64, b["s"]) for b in bins]
    e = [max((parse(Float64, b["s_hi"]) - parse(Float64, b["s_lo"])) / 2, 0.001) for b in bins]
    d = [DG_MID[parse(Float64, b["dG_lo"])] for b in bins]
    χ, a0, a1, b = fit(x, d, y, e)
    @printf("%s: a0 = %.4f, a1 = %.4f, b = %.5f, χ² = %.1f for %d bins\n", tag, a0, a1, b, χ, length(y))
    for (bb, xi, di, yi, ei) in zip(bins, x, d, y, e)
        @printf("  ΔG %s ρ_AL %5s c_frac %.4f  s %.4f ± %.4f  model %.4f\n", bb["dG_lo"], bb["rho_al_rms"], xi, yi, ei,
                sig(a0, a1, b, xi, di))
    end
    # bootstrap the fit over bins (each bin redrawn within its 16–84 % interval)
    rng = Xoshiro(1); ab = NTuple{3,Float64}[]
    for _ in 1:100
        k = rand(rng, eachindex(y), length(y))
        _, p0, p1, p2 = fit(x[k], d[k], y[k] .+ e[k] .* randn(rng, length(k)), e[k])
        push!(ab, (p0, p1, p2))
    end
    # bootstrap fits; the grid below takes the 16–84 % envelope of σ_c over them (correlated parameters)
    qs(v) = (w = sort(v); (w[16], w[84]))
    @printf("  bootstrap 16–84 %%: a0 %s, a1 %s, b %s\n", qs(getindex.(ab, 1)), qs(getindex.(ab, 2)), qs(getindex.(ab, 3)))
    # grid in the v2 form: fractional term from this fit's a0, a1 and its
    # bootstrap; the floor is a CONSTANT f in mas (scripts/sigma_c_floor_test.jl):
    # best 0.075 mas, 95 % upper limit 0.35 mas. The fitted b·ρ_AL term is not used.
    fbest, f95 = SIGMA_C_V2.f_mas, SIGMA_C_V2.f_mas_95
    afr(p, dG) = p[1] + p[2] * min(dG, 2.5)
    out = joinpath(root, "tables", "sigma_c_grid_$(tag).csv")
    open(out, "w") do io
        println(io, "# v2: sigma_transit = sqrt((sigma_c*rho_al)^2 + f^2), sigma_c = (a0 + a1*min(dG,2.5))*c_frac, a0 = $a0, a1 = $a1, f = $fbest mas (95% <= $f95); lo/hi = bootstrap 16-84 % (hi also takes f at its 95% limit); calibrated on DR3 UEVA, G < 13 (WC0) only")
        println(io, "dG,rho_al,c_frac_e1,sigma_c,sigma_c_lo,sigma_c_hi,sigma_transit_mas,sigma_transit_mas_hi")
        for dG in 0.0:0.25:6.0, r in vcat(0.0:10.0:200.0, 225.0:25.0:600.0)
            c = cfrac(e1, dG, r)
            v = sort([afr(p, dG) * c for p in ab]); lo, hi = v[16], v[84]
            sc = (a0 + a1 * min(dG, 2.5)) * c
            @printf(io, "%.2f,%.0f,%.5f,%.5f,%.5f,%.5f,%.4f,%.4f\n", dG, r, c, sc, lo, hi, hypot(sc * r, fbest), hypot(hi * r, f95))
        end
    end
    println("wrote $out")
end
main(ARGS...)
