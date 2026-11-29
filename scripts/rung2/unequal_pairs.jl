# Unequal near-resolved pairs with each star's own spectrum (maximum-likelihood fit, coma 12 nm,
# FWHM 1.80 px): the AL offset from the photocentre per field of view, for a hot primary with a
# cool companion against the same pair with both stars given the primary's spectrum.
using GaiaTwin, Printf
const GT = GaiaTwin
m = rung2_ref()
ipd = GT.WatershedIPD(; Dict{Symbol,Any}(f => getfield(m.ipd, f) for f in fieldnames(typeof(m.ipd)))..., weights = :model)
o = WFEOptics(wfe = WFE(coma_al = 12.0), sigma_al = 22.4, sigma_ac = 290.0)
mean_(x) = sum(x) / length(x)
T = 80; G = 8.0
println("template_colour,primary_K,secondary_K,dG,rho_al,template_K,offset_fov1,offset_fov2,mean_offset,half_difference")
for (t1, t2, dG) in ((6500.0, 6500.0, 2.0), (6500.0, 4000.0, 2.0), (6500.0, 3300.0, 4.0), (6500.0, 6500.0, 4.0), (4500.0, 4500.0, 1.0), (4500.0, 3500.0, 1.0),
                     (9000.0, 9000.0, 3.0), (9000.0, 4500.0, 3.0)), ρ in (50.0, 100.0), col in (:nu_eff, :g_mean, :default)
    (t1 == t2 && col != :nu_eff && col != :default) && continue
    tp = DPACTemplate(colour = col)
    f = 10^(-0.4dG); ph = f / (1 + f) * ρ
    c1, _ = ccd_observations(ipd, o, m.detector, m.windows, G, dG, fill(ρ, T), zeros(T); seed = 5, fov = fill(1, T), teff = (t1, t2), template = tp)
    c2, _ = ccd_observations(ipd, o, m.detector, m.windows, G, dG, fill(ρ, T), zeros(T); seed = 6, fov = fill(2, T), teff = (t1, t2), template = tp)
    a, b = mean_(c1) - ph, mean_(c2) - ph
    @printf("%s,%g,%g,%g,%g,%.0f,%.3f,%.3f,%.3f,%.3f\n", col, t1, t2, dG, ρ, GT.template_teff(tp, (t1, t2), (4.5, 4.5), f), a, b, (a + b) / 2, (b - a) / 2); flush(stdout)
end
println("done")
