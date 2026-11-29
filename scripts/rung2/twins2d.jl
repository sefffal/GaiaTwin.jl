# First experiment on rung-2 optics: near twins at G = 8 (2-D windows), which ingredients turn
# the blend's broadening into AL centroid scatter. Writes scratch/twins2d.csv.
using GaiaTwin, Printf
const GT = GaiaTwin
m = rung2_ref()
ipd = GT.WatershedIPD(; (f => getfield(m.ipd, f) for f in fieldnames(typeof(m.ipd)))...)
mean_(x) = sum(x) / length(x); var_(x) = (μ = mean_(x); sum(abs2, x .- μ) / (length(x) - 1))
function summ(c)
    ct = vec(sum(c; dims = 1)) ./ size(c, 1); ck = vec(sum(c; dims = 2)) ./ size(c, 2)
    (; mean = mean_(ct), sd_tr = sqrt(var_(ct)), sd_ccd = sqrt(var_(vec(c))), sd_static = sqrt(var_(ck)))
end
base = WFEOptics(sigma_al = 30.0, sigma_ac = 290.0)
coma = WFEOptics(wfe = WFE(coma_al = 30.0), sigma_al = 30.0, sigma_ac = 290.0)
full = WFEOptics(wfe = WFE(coma_al = 30.0, astig = 20.0, cross_ac = 15.0), ccd_defocus = 40.0, sigma_al = 30.0, sigma_ac = 290.0)
drift = OpticsVariation(wfe = WFE(defocus_al = 20.0, coma_al = 10.0, astig = 10.0), levels = 3)
configs = [
  ("A v1blur47 noWFE",        WFEOptics(sigma_al = 47.0, sigma_ac = 290.0), DPACTemplate(), nothing, (0.0, 0.0)),
  ("B sig30 noWFE",           base, DPACTemplate(), nothing, (0.0, 0.0)),
  ("C coma30 mirrored",       coma, DPACTemplate(), nothing, (0.0, 0.0)),
  ("D full WFE + CCD defocus", full, DPACTemplate(), nothing, (0.0, 0.0)),
  ("E D + drift",             full, DPACTemplate(), drift, (0.0, 0.0)),
  ("F E, AC fixed",           full, DPACTemplate(fit_ac = false), drift, (0.0, 0.0)),
  ("G D, template not per FoV", full, DPACTemplate(per_fov = false), nothing, (0.0, 0.0)),
]
G = 8.0; T = 150
open(joinpath(@__DIR__, "twins2d.csv"), "w") do io
    println(io, "config,dG,rho,theta,photocentre,mean,bias,sd_ccd,sd_tr,sd_static,iso_mean,iso_sd_ccd,iso_sd_tr,iso_sd_static")
    for (tag, o, tmpl, var, bf) in configs
        t0 = time()
        ci, _ = ccd_observations(ipd, o, m.detector, m.windows, G, 30.0, zeros(2T), zeros(2T); seed = 11, template = tmpl, variation = var, bf)
        iso = summ(ci)
        for dG in (0.0, 0.5), ρ in (30.0, 50.0, 75.0, 100.0), θ in (0.0, 45.0)
            ral, rac = ρ * cosd(θ), ρ * sind(θ); f = 10^(-0.4dG)
            c, _ = ccd_observations(ipd, o, m.detector, m.windows, G, dG, fill(ral, T), fill(rac, T); seed = 23, template = tmpl, variation = var, bf)
            s = summ(c); ph = f / (1 + f) * ral
            @printf(io, "%s,%g,%g,%g,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f\n", tag, dG, ρ, θ, ph, s.mean, s.mean - ph - iso.mean,
                    s.sd_ccd, s.sd_tr, s.sd_static, iso.mean, iso.sd_ccd, iso.sd_tr, iso.sd_static)
            flush(io)
        end
        println(tag, " done in ", round(time() - t0; digits = 0), " s; tables cached: ", length(GT._PSF2D_CACHE)); flush(stdout)
    end
end
println("done")
