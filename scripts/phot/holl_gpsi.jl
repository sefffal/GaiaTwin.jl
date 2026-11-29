# Check the epoch-photometry layer against Holl+2023b §5.2: for a close pair the
# IPD G varies with the AL separation as G(ρ_AL) = G_p + g exp(−½ (ρ_AL / b)²),
# g = −2.5 log(1 + f), with b = 74–90 mas in their noiseless simulations and
# ≈ 100 mas in fits to real data. Fits b for rung2_ref at several (G, ΔG).
#
# usage: julia --project=scripts scripts/phot/holl_gpsi.jl
using GaiaTwin, Printf, Statistics
const GT = GaiaTwin
m = rung2_ref()
ral = collect(0.0:10.0:300.0)
println("G,dG,b_fit_mas,rms_resid_mmag")
for G in (8.0, 10.0, 12.0), dG in (0.5, 1.0, 2.0, 3.0)
    n = 60
    dGm = Float64[]
    for r in ral
        _, _, gf = ccd_observations(m.ipd, m.optics, m.detector, m.windows, G, dG, fill(r, n), zeros(n);
                                    seed = 5, return_flux = true)
        push!(dGm, -2.5log10(mean(gf)))         # G − G_primary
    end
    g = -2.5log10(1 + 10^(-0.4dG))
    best = (Inf, 0.0)
    for b in 40.0:0.5:200.0
        res = dGm .- g .* exp.(-0.5 .* (ral ./ b) .^ 2)
        χ = sum(abs2, res); χ < best[1] && (best = (χ, b))
    end
    @printf("%.0f,%.1f,%.1f,%.2f\n", G, dG, best[2], 1e3sqrt(best[1] / length(ral)))
end
