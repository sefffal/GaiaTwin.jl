# IPD, rung 1: single-PSF weighted least squares on the NOISELESS blended
# window (flux + AL position; AC held at the primary's). Gauss–Newton from the
# window centre, so it converges to the optimum nearest the primary: the blend
# photocentre while the pair is unresolved, the primary's peak once the
# secondary separates. Light outside the window is ignored.
#
# With a saturating detector (rung 1.5), saturated samples get zero weight.
#
# Rung 2: ML fit with modified Poisson variance on noisy windows,
# watershed masking of secondary peaks (AF2–AF9), a template ≠ truth PSF.

"""
    SinglePSFBlend(; n_iter = 10, starts = (0.0,))

`starts` are initial positions as fractions of ρ_AL; with several, the lowest
χ² wins. A multi-start (global) optimum makes near-equal pairs flip between
peaks from transit to transit and over-predicts the DR3 UEVA by ~10³, so v1
keeps the single start at the primary.
"""
Base.@kwdef struct SinglePSFBlend <: AbstractIPD
    n_iter::Int = 10
    starts::Vector{Float64} = [0.0]
end

function centroid_offset(ipd::SinglePSFBlend, optics::SeparablePSF, det::AbstractDetector, windows::AbstractWindows,
                         G, dG, r_al, r_ac, ph_al, ph_ac)
    geo = af_geometry(windows, G)
    tab = psf_table(optics)
    f = 10^(-0.4 * dG)
    N, sat = exposure(det, G, :AF)
    cap = sat / N
    img = new_window(geo)
    nA, nC = size(img)
    X = zeros(nA)
    acw = zeros(nC)
    w = similar(img)
    out = zeros(length(r_al))
    for t in eachindex(r_al)
        window_image!(img, tab, geo, f, r_al[t], r_ac[t], ph_al[t], ph_ac[t])
        for i in 1:nA
            X[i] = ((i - 1) - (nA - 1) / 2) * PIX_AL + ph_al[t] * PIX_AL
        end
        if geo.kind == 0
            for j in 1:nC
                acw[j] = tab.ac(((j - 1) - (geo.n_ac - 1) / 2) * PIX_AC + ph_ac[t] * PIX_AC)
            end
        else
            acw[1] = ac_enclosed(tab, (-geo.n_ac / 2 + ph_ac[t]) * PIX_AC, (geo.n_ac / 2 + ph_ac[t]) * PIX_AC)
        end
        # photon weights; saturated samples are excluded from the fit
        for k in eachindex(img)
            w[k] = img[k] >= cap ? 0.0 : N / sample_var(det, img[k], N)
        end
        best_x, best_c = 0.0, Inf
        for start in ipd.starts
            x0 = start * r_al[t]
            A = sum(img) / _model_sum(tab, X, acw, x0)
            for _ in 1:ipd.n_iter
                a11 = a12 = a22 = b1 = b2 = 0.0
                for j in 1:nC, i in 1:nA
                    m = tab.al(X[i] - x0) * acw[j]
                    dm = -tab.dal(X[i] - x0) * acw[j]
                    res = img[i, j] - A * m
                    J2 = A * dm
                    ww = w[i, j]
                    a11 += ww * m * m; a12 += ww * m * J2; a22 += ww * J2 * J2
                    b1 += ww * m * res; b2 += ww * J2 * res
                end
                dt = a11 * a22 - a12^2
                A += (a22 * b1 - a12 * b2) / dt
                x0 += clamp((a11 * b2 - a12 * b1) / dt, -PIX_AL / 2, PIX_AL / 2)
            end
            chi = 0.0
            for j in 1:nC, i in 1:nA
                chi += w[i, j] * (img[i, j] - A * tab.al(X[i] - x0) * acw[j])^2
            end
            if chi < best_c * (1 - 1e-9)
                best_x, best_c = x0, chi
            end
        end
        out[t] = best_x
    end
    return out
end

function _model_sum(tab, X, acw, x0)
    s = 0.0
    for a in acw, x in X
        s += tab.al(x - x0) * a
    end
    return s
end
