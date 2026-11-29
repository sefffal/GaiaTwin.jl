# Per-window IPD multi-peak flag, the analogue of `ipd_frac_multi_peak`.
#   rung 0: NoMultipeak.
#   rung 1: ProminenceMultipeak — the secondary forms its own local maximum in
#           the sampled window, with prominence P over the saddle; detection
#           probability Φ((P − τ)/σ_P), τ = max(κ σ_P, η × peak).
# Known gap: at ΔG > 4 near the core no local maximum forms,
# but DR3 flags ~25 %; a residual-based channel belongs in rung 2.

"""Rung 0: no multi-peak flags."""
struct NoMultipeak <: AbstractMultipeak end

"""
    ProminenceMultipeak(; kappa = 5.0, eta = 0.02)

Rung 1. v1 calibration: κ = 0.61, η = 0.0025 (`data/calib/v1/ipd_fit.json`).
"""
Base.@kwdef struct ProminenceMultipeak <: AbstractMultipeak
    kappa::Float64 = 5.0
    eta::Float64 = 0.02
end

"""Per-window probability that the IPD flags the window as multi-peak."""
multipeak_prob(::NoMultipeak, optics, det, windows, G, dG, r_al, r_ac, ph_al, ph_ac) = zeros(length(r_al))

function multipeak_prob(mp::ProminenceMultipeak, optics::SeparablePSF, det::AbstractDetector, windows::AbstractWindows,
                        G, dG, r_al, r_ac, ph_al, ph_ac)
    geo = af_geometry(windows, G)
    tab = psf_table(optics)
    f = 10^(-0.4 * dG)
    N, sat = exposure(det, G, :AF)
    img = new_window(geo)
    out = zeros(length(r_al))
    for t in eachindex(r_al)
        window_image!(img, tab, geo, f, r_al[t], r_ac[t], ph_al[t], ph_ac[t])
        nsat = saturate!(img, N, sat)
        P, Isec, Isad, Ipk = secondary_prominence(img; cap = nsat > 0 ? sat / N : Inf)
        sigP = sqrt(sample_var(det, Isec, N) + sample_var(det, Isad, N)) / N
        τ = max(mp.kappa * sigP, mp.eta * Ipk)
        out[t] = P > 0 ? ndtr((P - τ) / sigP) : 0.0
    end
    return out
end
