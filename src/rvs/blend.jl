# RVS blend layer: rotational broadening, composite epoch spectra in the DR4
# format, a TodCor-like two-template (SB2) fit with DR4's detectability rules,
# and the σ_blend table, i.e. the RMS of (single-template CCF RV − light-weighted
# RV) of a composite, which is what a tier-1 Gaussian RV likelihood must carry.

"""
    broaden(lib, s, vbroad; eps = 0.6)

Rotationally broadened copy of a fine-grid spectrum (Gray's kernel, linear limb
darkening `eps`). The library grid is uniform in ln λ, hence in velocity, so the
kernel is a plain convolution. `vbroad ≤ 1` km/s returns `s` unchanged.
"""
function broaden(lib::RVSLibrary, s::Vector{Float64}, vbroad::Real; eps::Real = 0.6)
    vbroad <= 1 && return s
    dv = lib.dlnλ * C_KMS
    n = ceil(Int, vbroad / dv)
    k = [begin
             x = j * dv / vbroad
             abs(x) >= 1 ? 0.0 : 2(1 - eps) * sqrt(1 - x^2) + π * eps / 2 * (1 - x^2)
         end for j in -n:n]
    k ./= sum(k)
    return np_convolve_same(s, k)
end

"""
    composite_pixels(lib, inst, comps, v, w) -> Vector

Noise-free combined RVS spectrum (electrons per pixel on the `pixel_grid`) of
components `comps` (fine-grid rest spectra) at velocities `v` (km/s) with
electron totals `w`.
"""
function composite_pixels(lib::RVSLibrary, inst::RVSInstrument, comps, v, w)
    lnλ = pixel_grid(inst)
    obs = zeros(length(lnλ))
    for i in eachindex(comps)
        w[i] > 0 || continue
        obs .+= (w[i] / length(lnλ)) .* sample_shifted(lib, comps[i], v[i], lnλ)
    end
    return obs
end

const DR4_RVS_GRID = collect(range(846.0, 870.0; length = 961))     # nm, 0.025 nm bins
const RVS_PIX_NM = 0.0245                                           # native dispersion, nm per pixel

"""
    dr4_epoch_spectrum(lib, comps, v, w; rng, ron = 3.18, normalise = true)

One epoch spectrum in the DR4 `epoch_rvs_spectrum` format: each of the three RVS
CCDs samples the composite on its native pixels (0.0245 nm) with its own
sub-pixel phase and noise, each CCD spectrum is linearly interpolated onto the
961-bin 846–870 nm grid and the three are averaged (so neighbouring bins are
correlated), then normalised by the median of the brightest 30 % of bins.
Double-lined spectra are published unnormalised: pass `normalise = false`.
`w` are electron totals over the whole spectrum for one CCD.
Returns (; λ_nm, flux, sigma).
"""
function dr4_epoch_spectrum(lib::RVSLibrary, comps, v, w; rng, ron::Real = 3.18, normalise::Bool = true)
    nb = length(DR4_RVS_GRID)
    acc = zeros(nb); var = zeros(nb)
    npx = round(Int, (870.0 - 846.0) / RVS_PIX_NM) + 4
    for _ in 1:3
        ϕ = rand(rng)
        λpix = [846.0 + (k - 2 + ϕ) * RVS_PIX_NM for k in 1:npx]
        lnλ = log.(10 .* λpix)                               # Å
        f = zeros(npx)
        for i in eachindex(comps)
            w[i] > 0 && (f .+= (w[i] / npx) .* sample_shifted(lib, comps[i], v[i], lnλ))
        end
        σ = sqrt.(max.(f, 0) .+ ron^2)
        f .+= σ .* randn(rng, npx)
        for (b, λ) in enumerate(DR4_RVS_GRID)               # linear interpolation onto the common grid
            u = (λ - λpix[1]) / RVS_PIX_NM
            i = clamp(floor(Int, u), 0, npx - 2); t = u - i
            acc[b] += (1 - t) * f[i+1] + t * f[i+2]
            var[b] += ((1 - t) * σ[i+1])^2 + (t * σ[i+2])^2
        end
    end
    flux = acc ./ 3; sigma = sqrt.(var) ./ 3
    if normalise
        c = sort(flux)[round(Int, 0.7nb):end]
        c0 = c[(length(c)+1)÷2]
        flux ./= c0; sigma ./= c0
    end
    return (; λ_nm = DR4_RVS_GRID, flux, sigma)
end

"""
    sb2_fit(obs, t1, t2, lib, inst; vmax = 150.0)

TodCor-like fit of a pixel spectrum `obs` with two templates (fine-grid rest
spectra `t1`, `t2`): for each (v1, v2) on a pixel-step grid in ±`vmax` the
amplitudes and a constant are solved linearly; the best pair is refined by a
parabola in each velocity. Returns (; v1, v2, alpha = a2/a1, dchi2, cov), where
`dchi2` is the improvement over the best single-template fit (t1 alone) and
`cov` the 2 × 2 velocity covariance from the χ² curvature (σ² = 1 per pixel
scaled by the residual variance).
"""
function sb2_fit(obs::AbstractVector, t1, t2, lib::RVSLibrary, inst::RVSInstrument; vmax::Real = 150.0)
    lnλ = pixel_grid(inst)
    vs = collect(-vmax:inst.dv_pix:vmax)
    T1 = [sample_shifted(lib, t1, v, lnλ) for v in vs]
    T2 = [sample_shifted(lib, t2, v, lnλ) for v in vs]
    function chi2(a, b)
        X = hcat(a, b, ones(length(obs)))
        c = X \ obs
        r = obs .- X * c
        return sum(abs2, r), c
    end
    function chi1(a)
        X = hcat(a, ones(length(obs)))
        return sum(abs2, obs .- X * (X \ obs))
    end
    single = minimum(chi1(T1[i]) for i in eachindex(vs))
    χ = fill(Inf, length(vs), length(vs))
    for i in eachindex(vs), j in eachindex(vs)
        χ[i, j] = first(chi2(T1[i], T2[j]))
    end
    I = argmin(χ); i, j = Tuple(I)
    _, c = chi2(T1[i], T2[j])
    par(a, b, d) = (a - 2b + d) > 0 ? 0.5 * (a - d) / (a - 2b + d) : 0.0
    di = 1 < i < length(vs) ? par(χ[i-1, j], χ[i, j], χ[i+1, j]) : 0.0
    dj = 1 < j < length(vs) ? par(χ[i, j-1], χ[i, j], χ[i, j+1]) : 0.0
    s2 = χ[i, j] / max(length(obs) - 5, 1)                  # residual variance per pixel
    h = inst.dv_pix
    H11 = 1 < i < length(vs) ? (χ[i-1, j] - 2χ[i, j] + χ[i+1, j]) / h^2 : Inf
    H22 = 1 < j < length(vs) ? (χ[i, j-1] - 2χ[i, j] + χ[i, j+1]) / h^2 : Inf
    H12 = (1 < i < length(vs) && 1 < j < length(vs)) ?
          (χ[i+1, j+1] - χ[i+1, j-1] - χ[i-1, j+1] + χ[i-1, j-1]) / (4h^2) : 0.0
    Hm = [H11 H12; H12 H22] ./ (2s2)
    cov = all(isfinite, Hm) && det(Hm) > 0 ? inv(Hm) : fill(Inf, 2, 2)
    return (; v1 = vs[i] + di * h, v2 = vs[j] + dj * h, alpha = c[2] / c[1], dchi2 = (single - χ[i, j]) / s2, cov)
end

"""
    sb2_detected(fit, grvs; grvs_max = 12.0, ratio_max = 5.0, dv_min = 15.0, dchi2_min = 25.0)

DR4 double-lined detectability (design doc §A; TodCor-like): G_RVS ≤ 12, flux
ratio ≤ 5 (α ≥ 1/5), |v1 − v2| ≥ 15 km/s, and a significant two-template
improvement (Δχ² ≥ `dchi2_min`, an assumption).
"""
sb2_detected(fit, grvs; grvs_max = 12.0, ratio_max = 5.0, dv_min = 15.0, dchi2_min = 25.0) =
    grvs <= grvs_max && 1 / ratio_max <= fit.alpha <= ratio_max && abs(fit.v1 - fit.v2) >= dv_min &&
    fit.dchi2 >= dchi2_min

"""
    blend_rv_offset(lib, inst, s1, s2, dv, w2; vbroad = (0.0, 0.0))

Noise-free single-template (component 1) CCF RV of a composite with component 2
at +`dv` km/s carrying a fraction `w2` of the light, minus the light-weighted RV
w2·dv: the systematic error of the linear blend model.
"""
function blend_rv_offset(lib::RVSLibrary, inst::RVSInstrument, s1, s2, dv, w2; vbroad = (0.0, 0.0))
    b1 = broaden(lib, s1, vbroad[1]); b2 = broaden(lib, s2, vbroad[2])
    obs = composite_pixels(lib, inst, (b1, b2), (0.0, dv), (1 - w2, w2))
    tm = sample_shifted(lib, b1, 0.0, pixel_grid(inst))
    return ccf_rv(obs, tm, inst) - w2 * dv
end

"""
    vbroad_fit(obs, tmpl, lib, inst; grid = 0:2:80)

vbroad estimate (km/s) of a pixel spectrum, DPAC-style: the template (fine-grid
rest spectrum) is broadened over `grid`, shifted to its CCF velocity, scaled
linearly (amplitude + constant), and the χ² minimum is refined by a parabola.
"""
function vbroad_fit(obs::AbstractVector, tmpl::Vector{Float64}, lib::RVSLibrary, inst::RVSInstrument;
                    grid = 0.0:2.0:80.0)
    lnλ = pixel_grid(inst)
    χ = map(grid) do vb
        b = broaden(lib, tmpl, vb)
        v = ccf_rv(obs, sample_shifted(lib, b, 0.0, lnλ), inst)
        X = hcat(sample_shifted(lib, b, v, lnλ), ones(length(obs)))
        sum(abs2, obs .- X * (X \ obs))
    end
    k = argmin(χ)
    (k == 1 || k == length(grid)) && return Float64(grid[k])
    a, b, d = χ[k-1], χ[k], χ[k+1]
    return grid[k] + 0.5 * (a - d) / (a - 2b + d) * step(grid)
end
