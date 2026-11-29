# Window centring from the on-board detection.
#
# Per FoV transit the SM detection of the source sits at the light centroid of
# whatever the VPU saw as one object: the blend photocentre (G-band flux
# weights) when the secondary is not detected separately, the primary's peak
# when it is (probability p_sm, the on-board model). The detection position has
# an error, larger for SM-saturated (bright) stars. All windows of the transit
# (AF, XP, RVS) are placed at that position; companion light inside each window,
# and the AF fit's starting point, then vary with scan angle.
#
# The position errors are assumptions, not published DPAC numbers: σ_AL = 20 mas
# and σ_AC = 60 mas (≈ 0.17 SM 2×2 samples) for unsaturated SM images, × 3 when
# the SM image saturates (G < `sat_G` ≈ 12).
#
# `peak_sep`: the photocentre rule only holds while the SM image is one peak.
# Once the pair is two SM peaks (separation > `peak_sep` SM samples, 118 × 354 mas)
# the VPU object is centred on the brighter peak even when the secondary gets no
# window of its own. `peak_sep = Inf` keeps the pure photocentre rule. DR3's
# ipd_frac_multi_peak at 0.6–1.2″ (R1) rules that out: photocentre-centred
# windows put both twins inside the AF window and raise R1 to ~90 % vs 60 %.

"""
    OnboardCentring(; sigma_al = 20.0, sigma_ac = 60.0, sat_G = 12.0, sat_factor = 3.0, peak_sep = 1.5)

Per-transit window centres from the on-board detection; see the file header.
"""
Base.@kwdef struct OnboardCentring
    sigma_al::Float64 = 20.0
    sigma_ac::Float64 = 60.0
    sat_G::Float64 = 12.0
    sat_factor::Float64 = 3.0
    peak_sep::Float64 = 1.5
end

"""
    window_centres(c, G, dG, r_al, r_ac, p_sm, rng) -> (xc, yc, merged)

Window centre per transit relative to the primary (mas, AL and AC), and whether the VPU saw the pair as ONE object
on that transit (`merged`: the secondary neither detected separately nor a separate SM peak). The merged object's
flux sets the on-board magnitude, hence the AF gate ([`ccd_observations`](@ref) `f_onboard`); a separate secondary
adds nothing to it.
"""
const SM_SAMPLE_AL, SM_SAMPLE_AC = 2PIX_AL, 2PIX_AC    # SM 2 × 2 binned samples, mas

function window_centres(c::OnboardCentring, G, dG, r_al, r_ac, p_sm, rng)
    f = 10^(-0.4dG); βf = f / (1 + f)
    s = G < c.sat_G ? c.sat_factor : 1.0
    T = length(r_al)
    xc = zeros(T); yc = zeros(T); merged = falses(T)
    for t in 1:T
        separate = rand(rng) < p_sm[t] || hypot(r_al[t] / SM_SAMPLE_AL, r_ac[t] / SM_SAMPLE_AC) > c.peak_sep
        merged[t] = !separate
        xc[t] = (separate ? 0.0 : βf * r_al[t]) + s * c.sigma_al * randn(rng)
        yc[t] = (separate ? 0.0 : βf * r_ac[t]) + s * c.sigma_ac * randn(rng)
    end
    return xc, yc, merged
end
