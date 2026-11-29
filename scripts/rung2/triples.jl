# A third star in the window: its effect on the fitted position of a close pair and of a single star.
# Default rung2_wfe, G = 8, uniform scan angles; the third star is dG3 fainter than the primary at rho3 from it.
using GaiaTwin, Printf, Random
const GT = GaiaTwin
m = rung2_wfe(); rng = Xoshiro(2); T = 240
mean_(x) = sum(x) / length(x); sd_(x) = (μ = mean_(x); sqrt(sum(abs2, x .- μ) / (length(x) - 1)))
jd0 = 2457000.0 .+ sort(900 .* rand(rng, T)); tr = Transits(jd0, 2π .* rand(rng, T), zeros(T))
println("inner_pair,dG3,rho3_mas,rms_centroid_minus_photocentre_mas,rms_without_third,rms_shift_from_third_mas,photocentre_shift_rms_mas")
for (lab, dG, ρ) in (("single", 30.0, 0.0), ("twin 60 mas", 0.0, 60.0), ("dG 2 at 150 mas", 2.0, 150.0)), dG3 in (2.0, 4.0, 6.0), ρ3 in (100.0, 300.0, 600.0)
    sc = PairScene(tr, 8.0, dG, ρ, 0.0; beta_m = 0.0)
    s0 = simulate(m, tr, sc; seed = 11)
    s3 = simulate(m, tr, sc; seed = 11, third = (; dG = dG3, dE = 0.0, dN = ρ3, teff = 4500.0))
    @printf("%s,%g,%g,%.2f,%.2f,%.2f,%.2f\n", lab, dG3, ρ3, sd_(s3.centroid .- s3.photocentre), sd_(s0.centroid .- s0.photocentre),
            sd_(s3.centroid .- s0.centroid), sd_(s3.photocentre .- s0.photocentre))
    flush(stdout)
end
println("done")
