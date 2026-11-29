# Six-parameter (default-colour) sources: the field-of-view-signed colour shift and its removal by the pseudocolour.
# Single stars of several temperatures at G = 8 on a real scan law, fitted with the default-colour template,
# solved with five parameters (the colour shift stays in the residuals) and with six (pseudocolour).
using GaiaTwin, Printf, Random
const GT = GaiaTwin
mean_(x) = sum(x) / length(x)
rng = Xoshiro(4); T = 60
jd = 2456900.0 .+ sort(1000 .* rand(rng, T)); ψ = 2π .* rand(rng, T)
tr = Transits(jd, ψ, sin.(ψ .+ 2π .* (jd .- 2456900) ./ 365.25))
m6 = rung2_wfe(template = DPACTemplate(colour = :default)); m5 = rung2_wfe()
println("chromatic coefficient (mas per inverse micron), FoV 1 / FoV 2, CCD 5: ", round(chromatic_coeff(m6.optics; fov = 1, ccd = 5); digits = 2), " / ", round(chromatic_coeff(m6.optics; fov = 2, ccd = 5); digits = 2))
println("teff,nu_eff_minus_1.43,excess_colour_known_mas2,excess_default_colour_5p,excess_default_colour_6p,pseudocolour_fit")
noise = (0.1, 0.07, 0.03)
for te in (3500.0, 4073.0, 5000.0, 5800.0, 6500.0, 8000.0)
    sc = PairScene(tr, 8.0, 30.0, 0.0, 0.0; beta_m = 0.0, teff = (te, te))
    s5 = simulate(m5, tr, sc; seed = 21); a5 = aggregate(m5, tr, s5; N = 9T, NF = T, noise, G = 8.0, seed = 3)
    s6 = simulate(m6, tr, sc; seed = 21)
    a6 = aggregate(m6, tr, s6; N = 9T, NF = T, noise, G = 8.0, seed = 3)
    a6_5p = aggregate(m6, tr, merge(s6, (; chroma = nothing)); N = 9T, NF = T, noise, G = 8.0, seed = 3)
    @printf("%g,%.3f,%.4f,%.4f,%.4f,%.3f\n", te, nu_eff(te) - 1.43, a5.ueva_excess, a6_5p.ueva_excess, a6.ueva_excess, a6.pseudocolour)
    flush(stdout)
end
println("done")
