# CCD effects on near twins and on single stars (rung-2 optics, coma 20 nm, FWHM 1.80 px).
# For each effect alone: single-star scatter (must stay near DR3's ~0.05 mas excess) and the
# exact-twin and dG = 1 offsets per field of view at 50 and 75 mas along scan, at G = 8 and 11.
using GaiaTwin, Printf
const GT = GaiaTwin
m = rung2_ref()
ipd = GT.WatershedIPD(; (f => getfield(m.ipd, f) for f in fieldnames(typeof(m.ipd)))...)
mean_(x) = sum(x) / length(x); sd_(x) = (μ = mean_(x); sqrt(sum(abs2, x .- μ) / (length(x) - 1)))
tr(c) = vec(sum(c; dims = 1)) ./ size(c, 1)
configs = [
  ("none",            nothing),
  ("effects_off",     CCDEffects()),
  ("bf_3e-7",         CCDEffects(bf_al = 3e-7, bf_ac = 1e-7)),
  ("bf_1e-6",         CCDEffects(bf_al = 1e-6, bf_ac = 3e-7)),
  ("cti_30",          CCDEffects(cti_traps = 30.0)),
  ("cti_300",         CCDEffects(cti_traps = 300.0)),
  ("gvpu_0.3_1.0",    CCDEffects(gvpu_sigma = 0.3, gvpu_sigma_sat = 1.0)),
  ("fwc_scatter_0.1", CCDEffects(fwc_colscatter = 0.1)),
  ("all",             CCDEffects(bf_al = 3e-7, bf_ac = 1e-7, cti_traps = 30.0, gvpu_sigma = 0.3, gvpu_sigma_sat = 1.0, fwc_colscatter = 0.1)),
]
T = 100
println("coma,G,config,single_mean,single_sd_ccd,single_sd_transit,sat_frac_note,dG,rho,mean_fov1,mean_fov2,half_diff,sd_ccd_fov1,sd_transit_fov1")
for coma in (20.0, 0.0), G in (8.0, 11.0), (tag, fx) in configs
    o = WFEOptics(wfe = WFE(coma_al = coma), sigma_al = coma == 0 ? 24.8 : 23.9, sigma_ac = 290.0)
    ci, _ = ccd_observations(ipd, o, m.detector, m.windows, G, 30.0, zeros(2T), zeros(2T); seed = 7, effects = fx)
    for dG in (0.0, 1.0), ρ in (50.0, 75.0)
        f = 10^(-0.4dG); ph = f / (1 + f) * ρ
        c1, _ = ccd_observations(ipd, o, m.detector, m.windows, G, dG, fill(ρ, T), zeros(T); seed = 5, fov = fill(1, T), effects = fx)
        c2, _ = ccd_observations(ipd, o, m.detector, m.windows, G, dG, fill(ρ, T), zeros(T); seed = 6, fov = fill(2, T), effects = fx)
        @printf("%g,%g,%s,%.3f,%.3f,%.3f,,%g,%g,%.3f,%.3f,%.3f,%.3f,%.3f\n", coma, G, tag, mean_(ci), sd_(vec(ci)), sd_(tr(ci)), dG, ρ,
                mean_(c1) - ph, mean_(c2) - ph, (mean_(c2) - mean_(c1)) / 2, sd_(vec(c1)), sd_(tr(c1)))
        flush(stdout)
    end
end
println("done")
