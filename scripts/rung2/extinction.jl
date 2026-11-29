# Interstellar extinction on the rung-2 optics: colour, image width, and the twin shift per field of view, for a
# 5800 K star (and a 6500 + 4500 K pair) behind A_0 = 0, 0.5, 1, 2 mag. Default rung2_wfe, G = 8.
using GaiaTwin, Printf
const GT = GaiaTwin
m = rung2_wfe(centring = nothing); o = m.optics
mean_(x) = sum(x) / length(x); T = 80
println("A0,nu_eff_5800,fwhm_px_5800,template_K,single_mean_mas,twin50_half_diff,twin75_half_diff,pair6500_4500_dG2_100mas_mean_offset")
for a0 in (0.0, 0.5, 1.0, 2.0)
    fw = lsf_moments(psf2d(o; teff = 5800.0, a0)).fwhm / GT.PIX_AL
    ci, _ = ccd_observations(m.ipd, o, m.detector, m.windows, 8.0, 30.0, zeros(T), zeros(T); seed = 3, fov = fill(1, T), a0)
    hd = Float64[]
    for ρ in (50.0, 75.0)
        c1, _ = ccd_observations(m.ipd, o, m.detector, m.windows, 8.0, 0.0, fill(ρ, T), zeros(T); seed = 5, fov = fill(1, T), a0)
        c2, _ = ccd_observations(m.ipd, o, m.detector, m.windows, 8.0, 0.0, fill(ρ, T), zeros(T); seed = 6, fov = fill(2, T), a0)
        push!(hd, (mean_(c2) - mean_(c1)) / 2)
    end
    f = 10^(-0.8); ph = f / (1 + f) * 100
    p1, _ = ccd_observations(m.ipd, o, m.detector, m.windows, 8.0, 2.0, fill(100.0, T), zeros(T); seed = 5, fov = fill(1, T), teff = (6500.0, 4500.0), a0)
    p2, _ = ccd_observations(m.ipd, o, m.detector, m.windows, 8.0, 2.0, fill(100.0, T), zeros(T); seed = 6, fov = fill(2, T), teff = (6500.0, 4500.0), a0)
    @printf("%g,%.3f,%.3f,%.0f,%.3f,%.3f,%.3f,%.3f\n", a0, nu_eff(5800.0; a0), fw, GT.template_teff(DPACTemplate(), (5800.0, 5800.0), (4.5, 4.5), 1.0; a0), mean_(ci), hd[1], hd[2], (mean_(p1) + mean_(p2)) / 2 - ph)
    flush(stdout)
end
println("done")
