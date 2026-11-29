# Check of the mechanism found in twins2d.jl: asymmetric PSF + variance-weighted fit => blend offset
# of opposite sign in the two fields of view. Exact twins, G = 8 and 15, along scan.
using GaiaTwin, Printf
const GT = GaiaTwin
m = rung2_ref()
mk(w) = GT.WatershedIPD(; Dict{Symbol,Any}(f => getfield(m.ipd, f) for f in fieldnames(typeof(m.ipd)))..., weights = w)
mean_(x) = sum(x) / length(x); sd_(x) = (μ = mean_(x); sqrt(sum(abs2, x .- μ) / (length(x) - 1)))
T = 120
println("G,weights,coma_nm,dG,rho_al,mean_fov1,mean_fov2,half_difference,sd_ccd_within_fov1,single_sd_ccd")
for G in (8.0, 15.0), w in (:data, :model), coma in (10.0, 20.0, 30.0, 45.0), dG in (0.0, 1.0), ρ in (30.0, 50.0, 75.0, 100.0)
    (w == :model && coma != 30.0) && continue
    (G == 15.0 && coma != 30.0) && continue
    o = WFEOptics(wfe = WFE(coma_al = coma), sigma_al = 30.0, sigma_ac = 290.0)
    ipd = mk(w); f = 10^(-0.4dG)
    c1, _ = ccd_observations(ipd, o, m.detector, m.windows, G, dG, fill(ρ, T), zeros(T); seed = 5, fov = fill(1, T))
    c2, _ = ccd_observations(ipd, o, m.detector, m.windows, G, dG, fill(ρ, T), zeros(T); seed = 6, fov = fill(2, T))
    ci, _ = ccd_observations(ipd, o, m.detector, m.windows, G, 30.0, zeros(T), zeros(T); seed = 7, fov = fill(1, T))
    ph = f / (1 + f) * ρ
    @printf("%g,%s,%g,%g,%g,%.3f,%.3f,%.3f,%.3f,%.3f\n", G, w, coma, dG, ρ, mean_(c1) - ph, mean_(c2) - ph, (mean_(c1) - mean_(c2)) / 2, sd_(vec(c1)), sd_(vec(ci)))
    flush(stdout)
end
println("done")
