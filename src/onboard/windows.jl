# Window layout (on-board layer), rung 1.
#
# Rung-1 windows by true G: 2-D for G ≤ 13, AC-binned 1-D for 13 < G ≤ 16 and,
# with half the AL length, for G > 16. The window is centred on the primary.
#
# Known limitation: v1 calibrated a 14 × 12 window,
# while the flight AF2–AF9 windows are 18 AL samples for G < 16 (18 × 12 in
# 2-D) and 12 for G > 16, chosen by the on-board magnitude. Rung 1.5 replaces
# this with the true table keyed on G_VPU.

"""
    AFWindows(; hw_al = 6.0, hw_ac = 6.0)

AL and AC half-widths in pixels. A 2-D window is (2hw_al) × (2hw_ac) samples;
1-D windows keep 2hw_al (13 < G ≤ 16) or hw_al (G > 16) AL samples, binned over
2hw_ac AC pixels.
"""
Base.@kwdef struct AFWindows <: AbstractWindows
    hw_al::Float64 = 6.0
    hw_ac::Float64 = 6.0
end

"""Window class: 0 = 2-D (G ≤ 13), 1 = 1-D (13 < G ≤ 16), 2 = short 1-D."""
window_kind(G) = G <= 13.0 ? 0 : (G <= 16.0 ? 1 : 2)

"""Sampling of one window: kind, AL and AC sample counts, sample sizes (mas)."""
struct WindowGeometry
    kind::Int
    n_al::Int
    n_ac::Int
    pix_al::Float64
    pix_ac::Float64
end

function af_geometry(w::AFWindows, G)
    kind = window_kind(G)
    n_al = kind < 2 ? trunc(Int, 2 * w.hw_al) : trunc(Int, w.hw_al)
    return WindowGeometry(kind, n_al, trunc(Int, 2 * w.hw_ac), PIX_AL, PIX_AC)
end

"""
    FlightAFWindows()

Rung 1.5: the AF2–AF9 window table (Rowell+2021 Table 1;
DR3 doc Table 1.2). WC0 (G ≤ 13): 18 × 12 pixels, 2-D. WC1 (13 < G ≤ 16):
18 AL samples. WC2 (G > 16): 12 AL samples. 1-D windows are binned over 12
AC pixels. The class is chosen by the true G here; G_VPU noise comes with the
rung-1.5 on-board layer.
"""
struct FlightAFWindows <: AbstractWindows end

function af_geometry(::FlightAFWindows, G)
    kind = window_kind(G)
    return WindowGeometry(kind, kind < 2 ? 18 : 12, 12, PIX_AL, PIX_AC)
end

"""
    window_image!(img, tab, geo, f, r_al, r_ac, ph_al, ph_ac)

Noiseless window samples, in units of the primary's total flux, for one
transit. `img` is n_al × n_ac (2-D) or n_al × 1 (AC-binned). Sample centres sit
at grid offsets from the primary, shifted by the sampling phase.
"""
function window_image!(img::AbstractMatrix, tab::PSFTable, geo::WindowGeometry, f, r_al, r_ac, ph_al, ph_ac)
    pal, pac = geo.pix_al, geo.pix_ac
    if geo.kind == 0
        for j in 1:geo.n_ac
            Y = ((j - 1) - (geo.n_ac - 1) / 2) * pac + ph_ac * pac
            a1, a2 = tab.ac(Y), tab.ac(Y - r_ac)
            for i in 1:geo.n_al
                X = ((i - 1) - (geo.n_al - 1) / 2) * pal + ph_al * pal
                img[i, j] = tab.al(X) * a1 + f * tab.al(X - r_al) * a2
            end
        end
    else
        lo = (-geo.n_ac / 2 + ph_ac) * pac
        hi = (geo.n_ac / 2 + ph_ac) * pac
        e1 = ac_enclosed(tab, lo, hi)
        e2 = ac_enclosed(tab, lo - r_ac, hi - r_ac)
        for i in 1:geo.n_al
            X = ((i - 1) - (geo.n_al - 1) / 2) * pal + ph_al * pal
            img[i, 1] = e1 * tab.al(X) + f * e2 * tab.al(X - r_al)
        end
    end
    return img
end

new_window(geo::WindowGeometry) = zeros(geo.n_al, geo.kind == 0 ? geo.n_ac : 1)
