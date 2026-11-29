# Independent single-star constraints on the AL asymmetry: for each coma
# amplitude, with the blur set so the AL FWHM is 1.80 px at 5800 K,
#   - chromaticity with a default-colour template, d(position)/d(nu_eff) [mas per um^-1]
#     (EDR3 C': typically 0-6, up to 10-18 on corner CCDs),
#   - FWHM change from nu_eff 1.24 to 1.72 (published: about 10 % narrower),
#   - the twin shift per field of view at 50 and 75 mas along scan.
using GaiaTwin, Printf
const GT = GaiaTwin
m = rung2_ref()
ipd = GT.WatershedIPD(; (f => getfield(m.ipd, f) for f in fieldnames(typeof(m.ipd)))...)
mean_(x) = sum(x) / length(x)
nueff(teff) = nu_eff(teff)
const T143 = let lo = 3000.0, hi = 7000.0          # the temperature whose nu_eff is the default colour 1.43
    for _ in 1:30
        mid = (lo + hi) / 2; nueff(mid) < 1.43 ? (lo = mid) : (hi = mid)
    end
    (lo + hi) / 2
end
println("SED source: ", GT.sed_library() === nothing ? "blackbody placeholder" : "PHOENIX x EDR3 passband", "; T(nu_eff = 1.43) = ", round(T143), " K")
fwhm(o; teff = T143) = lsf_moments(psf2d(o; teff)).fwhm / GT.PIX_AL
function tune(coma)
    lo, hi = 5.0, 45.0
    for _ in 1:12
        mid = (lo + hi) / 2
        fwhm(WFEOptics(wfe = WFE(coma_al = coma), sigma_al = mid, sigma_ac = 290.0)) > 1.80 ? (hi = mid) : (lo = mid)
    end
    return (lo + hi) / 2
end
teffs = (3000.0, 3500.0, 4000.0, 5000.0, 5800.0, 7500.0, 10000.0)
println("nu_eff: ", [round(nueff(t); digits = 3) for t in teffs])
println("coma_nm,sigma_al,fwhm_3000,fwhm_T143,fwhm_10000,chromaticity_mas_per_invum,twin50,twin75,twin50_dG1")
T = 80; G = 8.0
for coma in (0.0, 10.0, 20.0, 30.0, 45.0)
    σ = tune(coma)
    o = WFEOptics(wfe = WFE(coma_al = coma), sigma_al = σ, sigma_ac = 290.0)
    pos = Float64[]
    for te in teffs
        c, _ = ccd_observations(ipd, o, m.detector, m.windows, G, 30.0, zeros(T), zeros(T); seed = 3, fov = fill(1, T),
                                teff = (te, te), template = DPACTemplate(teff = T143))
        push!(pos, mean_(c))
    end
    ν = nueff.(teffs); νm = mean_(ν); slope = sum((ν .- νm) .* (pos .- mean_(pos))) / sum(abs2, ν .- νm)
    tw = Float64[]
    for (ρ, dG) in ((50.0, 0.0), (75.0, 0.0), (50.0, 1.0))
        c1, _ = ccd_observations(ipd, o, m.detector, m.windows, G, dG, fill(ρ, T), zeros(T); seed = 5, fov = fill(1, T), teff = (T143, T143))
        c2, _ = ccd_observations(ipd, o, m.detector, m.windows, G, dG, fill(ρ, T), zeros(T); seed = 6, fov = fill(2, T), teff = (T143, T143))
        push!(tw, (mean_(c2) - mean_(c1)) / 2)
    end
    @printf("%g,%.1f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f\n", coma, σ, fwhm(o; teff = 3000.0), fwhm(o), fwhm(o; teff = 10000.0), slope, tw...)
    flush(stdout)
end
println("done")
