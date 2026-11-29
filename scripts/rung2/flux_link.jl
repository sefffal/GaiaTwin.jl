# The photometric link seen in DR3 (near twins' G scatter rises with separation and correlates
# with the astrometric excess): fitted G flux of a blend over random scan angles, rung-2 optics.
using GaiaTwin, Printf, Random
const GT = GaiaTwin
m = rung2_ref()
mk(w) = GT.WatershedIPD(; Dict{Symbol,Any}(f => getfield(m.ipd, f) for f in fieldnames(typeof(m.ipd)))..., weights = w)
mean_(x) = sum(x) / length(x); sd_(x) = (μ = mean_(x); sqrt(sum(abs2, x .- μ) / (length(x) - 1)))
T = 300; G = 8.0; rng = Xoshiro(1)
println("weights,coma,dG,rho,flux_sd_per_ccd_pct,single_flux_sd_pct,excess_pct,flux_fov1_minus_fov2_pct,ast_sd_per_ccd_mas,ast_sd_transit_mas,corr_absflux_absast")
for w in (:data, :model), coma in (0.0, 15.0, 25.0), dG in (0.0, 1.0), ρ in (38.0, 62.0, 87.0, 125.0)
    ipd = mk(w)
    o = WFEOptics(wfe = WFE(coma_al = coma), sigma_al = coma == 0 ? 22.7 : 21.3, sigma_ac = 290.0)
    θ = 2π .* rand(rng, T); ral = ρ .* cos.(θ); rac = ρ .* sin.(θ); fov = rand(rng, 1:2, T); f = 10^(-0.4dG)
    c, _, gf = ccd_observations(ipd, o, m.detector, m.windows, G, dG, ral, rac; seed = 9, fov, return_flux = true)
    ci, _, gi = ccd_observations(ipd, o, m.detector, m.windows, G - 2.5log10(1 + f), 30.0, zeros(T), zeros(T); seed = 10, fov, return_flux = true)
    rel = gf ./ (1 + f); s = 100 * sd_(vec(rel)); si = 100 * sd_(vec(gi))
    res = c .- (f / (1 + f)) .* ral'                       # centroid minus photocentre
    ft = vec(sum(rel; dims = 1)) ./ 9; at = vec(sum(res; dims = 1)) ./ 9
    d = 100 * (mean_(ft[fov .== 1]) - mean_(ft[fov .== 2]))
    x = abs.(ft .- mean_(ft)); y = abs.(at .- mean_(at)); cr = sum((x .- mean_(x)) .* (y .- mean_(y))) / ((T - 1) * sd_(x) * sd_(y))
    @printf("%s,%g,%g,%g,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.2f\n", w, coma, dG, ρ, s, si, sqrt(max(s^2 - si^2, 0)), d, sd_(vec(res)), sd_(at), cr)
    flush(stdout)
end
println("done")
