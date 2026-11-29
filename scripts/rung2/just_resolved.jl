# Diagnostic of the just-resolved regime (0.15-0.6 arcsec): what the fit does transit by transit as the
# along-scan separation changes. Default rung2_wfe, G = 8, uniform scan angles, equal spectra.
# Per (dG, rho) and |rho_AL| bin: how often the second peak is masked, the fitted position relative to
# the PRIMARY (mean, scatter between CCDs at fixed geometry) and the fitted flux in units of the total.
using GaiaTwin, Printf, Random
const GT = GaiaTwin
m = rung2_wfe()
mean_(x) = sum(x) / length(x); sd_(x) = length(x) > 1 ? (μ = mean_(x); sqrt(sum(abs2, x .- μ) / (length(x) - 1))) : NaN
T = 360; G = 8.0; rng = Xoshiro(3)
println("dG,rho,ral_lo,ral_hi,n_transits,masked_frac,pos_mean,pos_sd_all,pos_sd_within_transit,photocentre_mean,flux_mean,flux_sd,frac_on_primary,frac_on_secondary")
for dG in (0.5, 1.5, 3.0), ρ in (150.0, 250.0, 400.0, 600.0)
    θ = 2π .* rand(rng, T); ral = ρ .* cos.(θ); rac = ρ .* sin.(θ); fov = rand(rng, 1:2, T); f = 10^(-0.4dG)
    c, fl, gf = ccd_observations(m.ipd, m.optics, m.detector, m.windows, G, dG, ral, rac; seed = 9, fov, return_flux = true)
    edges = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0] .* ρ
    for b in 1:5
        sel = [t for t in 1:T if edges[b] <= abs(ral[t]) < edges[b+1] + (b == 5)]
        isempty(sel) && continue
        s = sign.(ral[sel])                                   # fold: positive = towards the secondary
        pos = vec(c[:, sel] .* s')                            # position relative to the primary, towards the secondary
        within = mean_([sd_(c[:, t]) for t in sel])
        flx = vec(gf[:, sel]) ./ (1 + f)
        onp = count(x -> abs(x) < 0.15ρ, pos) / length(pos)
        ons = mean_([abs(c[k, t] - ral[t]) < 0.15ρ for t in sel for k in 1:size(c, 1)])
        @printf("%g,%g,%.0f,%.0f,%d,%.2f,%.1f,%.1f,%.1f,%.1f,%.3f,%.3f,%.2f,%.2f\n", dG, ρ, edges[b], edges[b+1], length(sel), sum(fl[:, sel]) / length(fl[:, sel]),
                mean_(pos), sd_(pos), within, f / (1 + f) * mean_(abs.(ral[sel])), mean_(flx), sd_(flx), onp, ons)
    end
    flush(stdout)
end
println("done")
