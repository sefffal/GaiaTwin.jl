# Gate noise on single stars: per-CCD and per-transit centroid scatter of an isolated star when the gate is chosen
# from a noisy on-board magnitude, for several noise levels, with and without masking of bloomed neighbours.
using GaiaTwin, Printf
const GT = GaiaTwin
m = rung2_wfe()
mean_(x) = sum(x) / length(x); sd_(x) = (μ = mean_(x); sqrt(sum(abs2, x .- μ) / (length(x) - 1)))
T = 300
println("G,gvpu_sigma_mag,mask_bloom,sd_per_ccd_mas,sd_per_transit_mas,robust_sd_per_ccd_mas,frac_ccd_beyond_1mas")
for G in (6.0, 8.0, 9.5, 11.0, 12.3), σ in (0.0, 0.3, 0.6, 1.0), mb in (true, false)
    (σ == 0.0 && !mb) && continue
    fx = CCDEffects(gvpu_sigma = σ, gvpu_sigma_sat = σ, mask_bloom = mb)
    c, _ = ccd_observations(m.ipd, m.optics, m.detector, m.windows, G, 30.0, zeros(T), zeros(T); seed = 7, effects = fx)
    v = sort(vec(c)); rs = (v[round(Int, 0.84 * length(v))] - v[round(Int, 0.16 * length(v))]) / 2
    @printf("%g,%g,%s,%.3f,%.3f,%.3f,%.3f\n", G, σ, mb, sd_(vec(c)), sd_(vec(sum(c; dims = 1)) ./ size(c, 1)), rs, count(x -> abs(x) > 1, v) / length(v))
    flush(stdout)
end
println("done")
