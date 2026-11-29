# Photometry, X2: integrated BP/RP from
# the XP windows and the flux-excess factor C / C*.
#
# BP and RP are aperture sums over a 60-sample × 12-pixel window (≈ 3.5″ × 2.1″)
# centred on the primary; G is the flux of the IPD single-PSF fit, which captures
# little of an offset companion. Light from a companion inside the XP window but
# not in the G fit therefore raises C. Rung 1.5: the window is a box with soft
# edges, half-widths 1.75″ AL and 1.05″ AC; the
# dispersed spectrum's extent and the XP LSF are not modelled.

"""
    XPWindows(; hw_al = 1750.0, hw_ac = 1050.0, edge = 60.0)

Half-widths (mas) and edge softness of the XP windows.
"""
Base.@kwdef struct XPWindows
    hw_al::Float64 = 1750.0
    hw_ac::Float64 = 1050.0
    edge::Float64 = 60.0
end

"""Fraction of a companion's XP flux inside the primary's window."""
xp_fraction(w::XPWindows, r_al, r_ac) =
    1 / (1 + exp((abs(r_al) - w.hw_al) / w.edge)) * 1 / (1 + exp((abs(r_ac) - w.hw_ac) / w.edge))

const ZP_BP, ZP_RP = 25.3385, 24.7479       # Vega, e⁻ s⁻¹ (Riello+2021 Table 3)

"""Riello+2021 Table 2: the C baseline f(BP − RP) that defines C* = C − f."""
function cstar_baseline(x)
    x < 0.5 && return 1.154360 + 0.033772x + 0.032277x^2
    x < 4.0 && return 1.162004 + 0.011464x + 0.049255x^2 - 0.005879x^3
    return 1.057572 + 0.140537x
end

"""σ_C*(G) for isolated stars (Riello+2021 §9.4)."""
sigma_cstar(G) = 0.0059898 + 8.817481e-12 * G^7.618399

"""
    release_photometry(sim, phot; xp = XPWindows())

Release-level mean photometry of a pair from a simulation whose IPD returned
per-transit fitted G fluxes (`sim.g_flux`, in units of the primary's flux) and
the pair's component magnitudes (`pair_photometry`). Returns
(; G, BP, RP, bp_rp, C, Cstar, Cstar_primary): `Cstar_primary` is the same
quantity for the primary alone, so `Cstar − Cstar_primary` removes the zero-point
mismatch between MIST colours and the Riello baseline.
"""
function release_photometry(sim, phot; xp::XPWindows = XPWindows())
    p, s = phot.primary, phot.secondary
    flux(m, zp) = 10^(-0.4 * (m - zp))
    G1, BP1, RP1 = flux(p.G, ZP_G), flux(p.BP, ZP_BP), flux(p.RP, ZP_RP)
    BP2, RP2 = flux(s.BP, ZP_BP), flux(s.RP, ZP_RP)
    # windows centred on the primary, or on the on-board detection (sim.win_al/ac)
    wa = hasproperty(sim, :win_al) ? sim.win_al : zeros(length(sim.r_al))
    wc = hasproperty(sim, :win_ac) ? sim.win_ac : zeros(length(sim.r_al))
    f1 = xp_fraction.(Ref(xp), -wa, -wc)
    fr = xp_fraction.(Ref(xp), sim.r_al .- wa, sim.r_ac .- wc)
    n = length(fr)
    IBP = BP1 * sum(f1) / n + BP2 * sum(fr) / n
    IRP = RP1 * sum(f1) / n + RP2 * sum(fr) / n
    IG = G1 * sum(sim.g_flux) / length(sim.g_flux)
    mag(I, zp) = zp - 2.5log10(I)
    G, BP, RP = mag(IG, ZP_G), mag(IBP, ZP_BP), mag(IRP, ZP_RP)
    C = (IBP + IRP) / IG
    C1 = (BP1 + RP1) / G1
    return (; G, BP, RP, bp_rp = BP - RP, C, Cstar = C - cstar_baseline(BP - RP),
            Cstar_primary = C1 - cstar_baseline(p.BP - p.RP))
end
