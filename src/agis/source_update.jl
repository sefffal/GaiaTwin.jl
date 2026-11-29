# AGIS source update: the five-parameter fit of the per-transit
# centroids and the residual statistic behind UEVA/RUWE.
#   rung 0/1: PlainWLS — equal-weight 5p least squares, no downweighting.
#   variant:  MinRatioDownweight — gaiawin.py's q = min(1, k/z) (the
#             `blend_dw` experiment). NOT the AGIS rule: AGIS uses the
#             Lindegren+2012 Eq. 66 weights per CCD and excludes w < 0.2
#             (|z| > 4.83) outright from χ²_al and the DOF. That is rung 1.5.

"""Equal-weight 5-parameter least squares (rung 0 and rung 1)."""
struct PlainWLS <: AbstractAGIS end

"""
    MinRatioDownweight(; k = 2.0)

Σ q(z) r² with q(z) = min(1, k/z), z = |r|/σ_tot. Kept for rung-1 parity with
`gaiawin.downweighted_sumsq`; see the file header for why it is not AGIS.
"""
Base.@kwdef struct MinRatioDownweight <: AbstractAGIS
    k::Float64 = 2.0
end

"""Per-transit residuals after the 5-parameter LS fit (equal weights)."""
function residuals5(tr::Transits, y::AbstractVector)
    A = design5(tr)
    return y .- A * (A \ y)
end

"""Residual sum of squares entering the UEVA excess."""
residual_stat(::PlainWLS, tr::Transits, y; sigma_tot = nothing) = (r = residuals5(tr, y); sum(abs2, r))

function residual_stat(ag::MinRatioDownweight, tr::Transits, y; sigma_tot)
    r = residuals5(tr, y)
    s = 0.0
    for x in r
        z = abs(x) / sigma_tot
        s += min(1.0, ag.k / max(z, 1e-12)) * x^2
    end
    return s
end
