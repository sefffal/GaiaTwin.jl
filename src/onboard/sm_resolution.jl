# On-board resolution of the secondary.
#   rung 0: IdealOnboard — every transit observed; the secondary never gets
#           its own detection, so the pair is always one (photocentre) source.
#   rung 1: SMResolution — prominence test on the 2 × 2-binned sky-mapper
#           image, a window-conflict box, and "resolved in ≥ n_min transits".
# Rung 1.5: bright-source veto P_veto(G₁, ΔG, ρ_AL, ρ_AC),
# double-detection merge, gate inheritance, G_VPU noise, the source-list
# cascade. Rung 2: pixel-level VPA emulator.

"""Rung 0: no separate detection of the secondary in any transit."""
struct IdealOnboard <: AbstractOnboard end

"""
    VPUThreshold(; g_lim, sigma_core, sigma_wide, f_wide)

The on-board (VPU) detection threshold of a source in its own right, per field-of-view transit. The VPU detects a
source in the sky mapper, estimates its magnitude G_VPU from the SM flux, confirms it in AF1, and assigns a window
only when G_VPU ≤ 20.7 (Gaia Collaboration, Prusti+2016 §7.5: "set to G = 20.7 mag … the onboard magnitude
estimation … has an error of ∼0.1 mag … incompleteness starting just fainter than 20 mag, whereas object detections
as faint as 21 mag are present"; Cantat-Gaudin+2023 §2.4). With G_VPU = G + e, e a two-Gaussian mixture,

    P(detected | G) = (1 − f_wide) Φ((g_lim − G)/sigma_core) + f_wide Φ((g_lim − G)/sigma_wide).

The defaults are the DR3 calibration (`scripts/onground/fit_vpu_threshold.py` → `data/calib/onground/
vpu_threshold.json`): matched transits of a random 300k DR3 subset at |b| > 30°, relative to bright sources in the
same HEALPix pixel, truncated at N_min = 5. It is relative to an isolated G 15–18.5 star, so it is 1 at bright G
(dead time and other losses common to all magnitudes are not in it). The core width (0.12 mag) agrees with Prusti's
0.1 mag; the wide component (80 %, 0.56 mag) carries the rest of the faint-end loss (on-board data deletion of faint
objects, Prusti+2016 §3.3.6; AF1 confirmation; SM calibration variations). The SM photon noise is negligible
(0.07 mag at G 20.7). Fitted alone, one Gaussian gives g_lim 20.70, σ 0.42.
"""
Base.@kwdef struct VPUThreshold
    g_lim::Float64 = 20.7032
    sigma_core::Float64 = 0.1241
    sigma_wide::Float64 = 0.5574
    f_wide::Float64 = 0.8010
end

"""
    vpu_detect_prob(v::VPUThreshold, G)

Per-transit probability that a source of magnitude `G` (its own G, not its host's) passes the on-board detection
threshold ([`VPUThreshold`](@ref)).
"""
vpu_detect_prob(v::VPUThreshold, G) =
    (1 - v.f_wide) * ndtr((v.g_lim - G) / v.sigma_core) + v.f_wide * ndtr((v.g_lim - G) / v.sigma_wide)

"""
    SMResolution(; kappa_sm, eta_sm, n_min, conflict_al, conflict_ac,
                   sm_hw_al = 20.0, sm_hw_ac = 8.0, halo = 0.0)

Rung-1 on-board resolution. Per transit, the secondary is detected with
probability Φ((P − τ)/σ_P), τ = κ_SM σ_P + η_SM × (primary light under the
secondary), and gets a window only outside the conflict box
|ρ_AL| > `conflict_al` or |ρ_AC| > `conflict_ac` (20 mas soft edges). It becomes
a separate source if resolved in ≥ `n_min` transits.

`field = :fixed` (rung 1) uses a ±`sm_hw_al` × ±`sm_hw_ac`-sample patch
(≈ ±2.3″ × ±2.65″), smaller than the Paper II separations at large ΔG. `field = :full` (rung 1.5, E1) widens the patch per transit so that it
always holds the secondary plus `margin_al` × `margin_ac` samples beyond it.
Detection is local, so this is the full SM field for one pair. `halo` applies
to the SM image only.

`vpu` is the absolute on-board magnitude threshold ([`VPUThreshold`](@ref)): the
secondary must also be detected in its own right (its G_VPU estimate below the
VPU limit). The prominence test above is relative (κ_SM, η_SM) and, for a
secondary with vanishing S/N, still gives Φ(−κ_SM) ≈ 0.5 at the fitted κ_SM;
`resolve_prob` multiplies the two, [`sm_local_resolve_prob`](@ref) is the
relative test alone.
"""
Base.@kwdef struct SMResolution <: AbstractOnboard
    kappa_sm::Float64 = 5.0
    eta_sm::Float64 = 0.05
    n_min::Float64 = 5.0
    conflict_al::Float64 = 350.0
    conflict_ac::Float64 = 1000.0
    sm_hw_al::Float64 = 20.0
    sm_hw_ac::Float64 = 8.0
    halo::Float64 = 0.0
    field::Symbol = :fixed
    margin_al::Float64 = 8.0
    margin_ac::Float64 = 4.0
    exact::Bool = false
    vpu::VPUThreshold = VPUThreshold()
end

sm_geometry(on::SMResolution) =
    WindowGeometry(0, trunc(Int, 2 * on.sm_hw_al), trunc(Int, 2 * on.sm_hw_ac), 2 * PIX_AL, 2 * PIX_AC)

function sm_geometry(on::SMResolution, r_al, r_ac)
    on.field === :fixed && return sm_geometry(on)
    hal = max(on.sm_hw_al, ceil(abs(r_al) / (2PIX_AL)) + on.margin_al)
    hac = max(on.sm_hw_ac, ceil(abs(r_ac) / (2PIX_AC)) + on.margin_ac)
    return WindowGeometry(0, trunc(Int, 2hal), trunc(Int, 2hac), 2 * PIX_AL, 2 * PIX_AC)
end

"""
    onboard_detect_prob(onboard, G)

Per-transit probability that an isolated source of magnitude `G` is detected on board in its own right (the VPU
threshold of the on-board model; 1 for [`IdealOnboard`](@ref)). This is the factor to thin a faint source's own
transits with (a primary fainter than about G 20 is not windowed in every transit), and the absolute factor of a
companion's detection: `resolve_prob` = `sm_local_resolve_prob` × `onboard_detect_prob(onboard, G + dG)`.
"""
onboard_detect_prob(::IdealOnboard, G) = 1.0
onboard_detect_prob(on::SMResolution, G) = vpu_detect_prob(on.vpu, G)

"""
Per-transit probability that the secondary is resolved on board: the relative sky-mapper test
([`sm_local_resolve_prob`](@ref), separate local maximum above κ_SM σ + η_SM × primary light, outside the conflict
box) times the secondary's own detection threshold ([`onboard_detect_prob`](@ref) at G + dG).
"""
resolve_prob(::IdealOnboard, optics, det, G, dG, r_al, r_ac, ph_al, ph_ac) = zeros(length(r_al))
resolve_prob(on::SMResolution, optics, det::AbstractDetector, G, dG, r_al, r_ac, ph_al, ph_ac; kw...) =
    sm_local_resolve_prob(on, optics, det, G, dG, r_al, r_ac, ph_al, ph_ac; kw...) .* onboard_detect_prob(on, G + dG)

"""
    sm_local_resolve_prob(on::SMResolution, optics, det, G, dG, r_al, r_ac, ph_al, ph_ac; kw...)

The relative sky-mapper test alone (the secondary is a separate SM local maximum whose prominence clears
κ_SM σ_P + η_SM I_saddle, and its window is outside the conflict box), WITHOUT the secondary's absolute detection
threshold. For a source with several brighter neighbours, its per-transit detection is
`onboard_detect_prob(on, G_own)` times the product of these local factors over the neighbours (the threshold once,
not once per neighbour).
"""
function sm_local_resolve_prob(on::SMResolution, optics::SeparablePSF, det::AbstractDetector, G, dG,
                      r_al, r_ac, ph_al, ph_ac)
    geo0 = sm_geometry(on)
    tab = psf_table(SeparablePSF(optics.sigma_al, optics.sigma_ac, on.halo); al_pix = geo0.pix_al, ac_pix = geo0.pix_ac)
    f = 10^(-0.4 * dG)
    N, sat = exposure(det, G, :SM)
    img = new_window(geo0)
    out = similar(r_al, Float64)
    s = 20.0
    for t in eachindex(r_al)
        geo = sm_geometry(on, r_al[t], r_ac[t])
        size(img) == (geo.n_al, geo.n_ac) || (img = new_window(geo))
        window_image!(img, tab, geo, f, r_al[t], r_ac[t], ph_al[t], ph_ac[t])
        nsat = saturate!(img, N, sat)
        P, Isec, Isad, _ = secondary_prominence(img; cap = nsat > 0 ? sat / N : Inf)
        sigP = sqrt(sample_var(det, Isec, N, :SM) + sample_var(det, Isad, N, :SM)) / N
        τ = on.kappa_sm * sigP + on.eta_sm * Isad
        d = P > 0 ? ndtr((P - τ) / sigP) : 0.0
        out_al = 1 / (1 + exp(-(abs(r_al[t]) - on.conflict_al) / s))
        out_ac = 1 / (1 + exp(-(abs(r_ac[t]) - on.conflict_ac) / s))
        out[t] = d * (1 - (1 - out_al) * (1 - out_ac))
    end
    return out
end

"""
P(resolved in ≥ n_min transits).

Rung 1 (`exact = false`) uses the normal approximation Φ((m − n_min + ½)/√(v + ¼)).
It has a floor of Φ(−(n_min − ½)/½) when no transit can resolve the pair:
16 % at n_min = 1. An on-board fit can exploit that floor as a false-positive
rate (the E1 ORB6 refit ran n_min to its bound that way). Rung 1.5
(`exact = true`) uses the exact Poisson-binomial tail, interpolated linearly
between integer thresholds so that it stays continuous in n_min.
"""
p_resolved(::IdealOnboard, p_sm) = 0.0
function p_resolved(on::SMResolution, p_sm)
    on.exact && return poisson_binomial_tail(p_sm, on.n_min)
    m = sum(p_sm)
    v = sum(p -> p * (1 - p), p_sm)
    return ndtr((m - (on.n_min - 0.5)) / sqrt(v + 0.25))
end

"""P(K ≥ x) for K = Σ Bernoulli(p_t), linear in x between integers."""
function poisson_binomial_tail(p, x::Real)
    n = length(p)
    pk = zeros(n + 1); pk[1] = 1.0           # pk[k+1] = P(K = k)
    for (t, q) in enumerate(p)
        for k in t:-1:1
            pk[k+1] = pk[k+1] * (1 - q) + pk[k] * q
        end
        pk[1] *= 1 - q
    end
    tail(k) = k <= 0 ? 1.0 : k > n ? 0.0 : sum(@view pk[k+1:end])
    k0 = floor(Int, x); w = x - k0
    return (1 - w) * tail(k0) + w * tail(k0 + 1)
end
