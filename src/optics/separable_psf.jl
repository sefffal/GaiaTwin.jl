# Optics layer.
#   rung 0: PointSourceOptics — no image; the IPD sees the photocentre.
#   rung 1: SeparablePSF — polychromatic diffraction of the 1.45 × 0.50 m
#           rectangular pupil, separable in AL × AC, convolved with a Gaussian
#           blur (TDI, attitude, CTI and chromatic residuals) and the pixel box.
#           Optional Lorentzian halo (on-board detection only).
# Rung 2: per-FoV WFE Fraunhofer PSF, CCD/time/ν_eff-dependent LSF,
# far PSF with spikes and halo, and a separate (mismatched) DPAC template.

"""No image model: rung 0 (epochalypse)."""
struct PointSourceOptics <: AbstractOptics end

"""
    SeparablePSF(; sigma_al, sigma_ac, halo = 0.0)

Rung-1 optics. `sigma_al`, `sigma_ac` (mas) are the Gaussian blur widths,
calibrated on DR3 `ipd_frac_multi_peak` (47 and 290 mas in v1). `halo` is the
fraction of flux moved into a Lorentzian wing.
"""
Base.@kwdef struct SeparablePSF <: AbstractOptics
    sigma_al::Float64 = 25.0
    sigma_ac::Float64 = 80.0
    halo::Float64 = 0.0
end

"""
Pixel-integrated PSF tables for one sampling. Each function returns the
fraction of the source flux in a sample whose centre is offset by `dx` (AL)
or `dy` (AC) mas from the source.
"""
struct PSFTable
    al::UniformInterp{Float64}
    dal::UniformInterp{Float64}
    ac::UniformInterp{Float64}
    ac_cum::UniformInterp{Float64}   # enclosed AC fraction; clamps at the ends
    al_pix::Float64
    ac_pix::Float64
end

"""Fraction of the AC flux between offsets lo < hi (mas)."""
ac_enclosed(t::PSFTable, lo, hi) = t.ac_cum(hi) - t.ac_cum(lo)

function _psf_1d(D, pix, blur; half = 6000.0, step = 0.5, halo = 0.0, x0 = 300.0)
    x = np_arange(-half, half + step, step)
    prof = zeros(length(x))
    for (w, l) in zip(RUNG1_WLAM, RUNG1_LAM)
        k = D / (l * 1e-6) / MAS_PER_RAD
        @. prof += w * sinc(k * x)^2 * k
    end
    if halo > 0
        @. prof = (1 - halo) * prof + halo / (π * x0 * (1 + (x / x0)^2))
    end
    kk = blur > 0 ? np_arange(-4blur, 4blur + step, step) : [0.0]
    g = exp.(-0.5 .* (kk ./ max(blur, 1e-9)) .^ 2)
    g ./= sum(g)
    prof = np_convolve_same(prof, g)
    nb = round(Int, pix / step)
    box = fill(1.0 / nb, nb)
    prof = np_convolve_same(prof, box) .* pix
    return x, prof
end

const _PSF_CACHE = Dict{NTuple{5,Float64},PSFTable}()
const _PSF_LOCK = ReentrantLock()

"""
    psf_table(optics::SeparablePSF; al_pix = PIX_AL, ac_pix = PIX_AC)

Tables for AF sampling (default) or sky-mapper sampling (2 × 2 binned).
Cached per (blur, pixel, halo).
"""
function psf_table(o::SeparablePSF; al_pix = PIX_AL, ac_pix = PIX_AC)
    key = (round(o.sigma_al; digits = 3), round(o.sigma_ac; digits = 3), Float64(al_pix), Float64(ac_pix),
           round(o.halo; digits = 5))
    lock(_PSF_LOCK) do
        get!(_PSF_CACHE, key) do
            xa, pa = _psf_1d(D_AL, al_pix, o.sigma_al; halo = o.halo, x0 = HALO_X0_AL)
            xc, pc = _psf_1d(D_AC, ac_pix, o.sigma_ac; half = 12000.0, step = 1.0, halo = o.halo, x0 = HALO_X0_AC)
            ha, hc = xa[2] - xa[1], xc[2] - xc[1]
            cc = cumsum(pc) .* hc ./ ac_pix
            PSFTable(UniformInterp(xa[1], ha, pa), UniformInterp(xa[1], ha, np_gradient(pa, ha)),
                     UniformInterp(xc[1], hc, pc),
                     UniformInterp(xc[1], hc, cc; left = cc[1], right = cc[end]),
                     Float64(al_pix), Float64(ac_pix))
        end
    end
end
