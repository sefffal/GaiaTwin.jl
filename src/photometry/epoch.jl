# Epoch photometry.
#
# G per CCD and per transit is the flux of the IPD single-PSF fit
# (`sim.ccd_g_flux`, in units of the primary's flux, with the window's photon and
# read noise already in it). A companion contributes to it only as far as the fit
# absorbs it, so an unresolved pair is brighter than the primary by up to
# 2.5 log(1 + f), and less so as ρ_AL grows: the scan-angle-dependent G of
# Holl+2023b §5.2. An epoch calibration floor σ_floor (relative, per CCD) stands
# for the photometric calibration errors the window model lacks. It is calibrated
# on isolated stars (`phot_floor`), the same way as the RVS epoch floor σ0.
#
# BP/RP per transit are the XP aperture sums (`xp_fraction` of each component,
# window on the primary or on the on-board detection), so they also vary with scan
# angle when the companion sits near a window edge.

"""
    epoch_photometry(sim, phot; floor = 0.0, xp = XPWindows(), seed = 0)

Per-transit epoch photometry of a pair from a `WatershedIPD` simulation and
`pair_photometry` magnitudes. Returns (; g, bp, rp, g_ccd, rel_scatter):
- `g` (T): transit-mean G magnitude; `g_ccd` (n_ccd × T): per-CCD G magnitudes;
- `bp`, `rp` (T): per-transit XP aperture magnitudes (noise-free);
- `rel_scatter`: the source-level relative per-CCD G flux scatter, the model
  counterpart of DR3 `phot_g_mean_flux_error · √phot_g_n_obs / phot_g_mean_flux`.
`floor` adds a relative per-CCD calibration scatter.
"""
function epoch_photometry(sim, phot; floor::Real = 0.0, xp::XPWindows = XPWindows(), seed::Integer = 0)
    hasproperty(sim, :ccd_g_flux) || throw(ArgumentError("epoch_photometry needs a WatershedIPD simulation (ccd_g_flux)"))
    rng = keyed_rng(seed, :epoch_phot)
    F = sim.ccd_g_flux .* (1 .+ floor .* randn(rng, size(sim.ccd_g_flux)))
    Gp = phot.primary.G
    g_ccd = Gp .- 2.5 .* log10.(max.(F, 1e-6))
    g = Gp .- 2.5 .* log10.(max.(vec(sum(F; dims = 1)) ./ size(F, 1), 1e-6))
    v = vec(F); μ = sum(v) / length(v)
    rel_scatter = sqrt(sum(abs2, v .- μ) / (length(v) - 1)) / μ
    p, s = phot.primary, phot.secondary
    wa = hasproperty(sim, :win_al) ? sim.win_al : zeros(length(sim.r_al))
    wc = hasproperty(sim, :win_ac) ? sim.win_ac : zeros(length(sim.r_al))
    f1 = xp_fraction.(Ref(xp), -wa, -wc)
    fr = xp_fraction.(Ref(xp), sim.r_al .- wa, sim.r_ac .- wc)
    flux(m, zp) = 10^(-0.4 * (m - zp))
    bp = ZP_BP .- 2.5 .* log10.(flux(p.BP, ZP_BP) .* f1 .+ flux(s.BP, ZP_BP) .* fr)
    rp = ZP_RP .- 2.5 .* log10.(flux(p.RP, ZP_RP) .* f1 .+ flux(s.RP, ZP_RP) .* fr)
    return (; g, bp, rp, g_ccd, rel_scatter)
end

"""
    phot_floor(rel_obs, rel_model)

Relative per-CCD calibration floor from isolated stars: the quadrature difference
of the observed (DR3) and modelled (photon + read noise) relative scatter, ≥ 0.
"""
phot_floor(rel_obs, rel_model) = sqrt(max(rel_obs^2 - rel_model^2, 0.0))
