# IPD, rung 2: per-CCD noisy windows, watershed masking of
# secondary peaks, and a weighted (modified-Poisson) single-PSF fit.
#
# For every FoV transit and each of its AF CCDs (own sub-pixel phase):
#  1. Noisy window: expected e⁻ (`window_image!` × N) + background, Gaussian
#     approximation to Poisson + read noise, clipped at saturation.
#  2. Segmentation: the local maxima of the noisy window (8-connectivity). A
#     non-global maximum is a *secondary peak* if its prominence over the saddle
#     on the straight path to the global maximum exceeds max(κ σ_P, η × peak).
#     Each sample is assigned to a peak by steepest ascent (the watershed basin).
#  3. Masking (AF2–AF9, Lindegren+2021 §2): samples in a secondary
#     peak's basin get zero weight. The window is flagged multi-peak.
#  4. Fit: Gauss–Newton weighted least squares of one PSF (flux + AL position)
#     to the unmasked, unsaturated samples, weights 1/(model e⁻ + bg + ron²),
#     re-evaluated each iteration; start at the window centre (the primary).
# The returned centroid is AL, relative to the primary, per CCD; the noise of the
# window is in it, so the AGIS layer must not add σ_AL again.
#
# Known simplifications: the template equals the truth PSF (no DPAC template
# mismatch yet), the background is known, AC is held at the primary's position.

"""
    WatershedIPD(; kappa = 3.0, eta = 0.0, n_iter = 8, mask = true, n_ccd = 9)

Rung-2 IPD. `kappa`, `eta`: significance of a secondary peak (noise and
relative-prominence thresholds). `mask = false` keeps the secondary's basin in
the fit (to isolate the effect of masking). `n_ccd`: AF CCDs per FoV transit.

`weights`: the sample variance in the fit's weights. `:model` (E3) uses the
fitted single-PSF model; `:data` (E3b) uses the observed sample. With model
weights an *unmasked* secondary's samples are weighted as if they held only the
primary's faint wing, so the centroid is pulled hard towards it: ~16 mas at
0.16″, ΔG 1.5, against ~3 mas once the secondary is masked at 0.2″. As ρ_AL
crosses the masking threshold from transit to transit, the centroid then jumps.
That is the E3 UEVA overshoot at 0.2–0.4″ (R2 6/16). Data weights make
the masked/unmasked transition continuous (6 → 2–3 mas) and give R2 12/16.
"""
Base.@kwdef struct WatershedIPD <: AbstractIPD
    kappa::Float64 = 3.0
    eta::Float64 = 0.0
    n_iter::Int = 8
    mask::Bool = true
    n_ccd::Int = 9
    weights::Symbol = :model
    lsf_asym::Float64 = 0.0
    lsf_scale::Float64 = PIX_AL
    hop_sigma::Float64 = 0.0
    shear_scale::Float64 = 0.0
    ac_photocentre::Bool = false
    centring::Union{Nothing,OnboardCentring} = nothing
    ccd_width_spread::Float64 = 0.0
    window_priority::Bool = true
    # Window conflict of a fainter target with a brighter neighbour, in units of the window half-widths (2-D path).
    # The transit is lost when the neighbour is within `conflict_al` × hw_al AND `conflict_ac` × hw_ac. With
    # `truncate`, a window that overlaps the neighbour's without being lost is truncated: the samples inside the
    # neighbour's window are not available, and the rest is fitted. (2, 2, false) = every overlapping window lost.
    conflict_al::Float64 = 2.0
    conflict_ac::Float64 = 2.0
    truncate::Bool = false
    # Which significant peak the fit keeps (the others are masked). `:central`: the brightest significant peak within
    # 2.5 AL / 1.5 AC samples of the window centre, i.e. the object the window was placed on (or, if there is none,
    # the nearest significant peak). `:brightest`: the global maximum sample (the rule until 2026-11-18).
    # With `:brightest` a near-equal pair makes the fit jump to the companion in a fraction of CCDs that depends on
    # the pixel phase (half of them for exact twins, a few per cent at ΔG 0.25, none above 0.3). DR3 shows no such
    # step: for 1,278 WDS pairs with Δm ≤ 0.25 at 0.2–0.4″ the solution type, rejected fraction and excess noise
    # are the same as for 0.5–1.0 mag pairs (rung2/flip_test, 2026-11-18). Hence `:central`.
    keep::Symbol = :central
end

# Twins experiment (F3): drift-scan shear (Rowell+2026, 2026A&A...708A.174R, §3.1).
# During a CCD crossing (4.42 s) the image moves relative to the TDI charge packet
# by the AL-rate offset τ̇ − τ̇₀ (FoV focal-length term ±0.029 px/s, plus a
# scan-law term up to 0.019 px/s ≈ 1.1 mas/s that varies through the 6-h spin and
# with CCD row) and by the AC rate μ̇ − μ̇₀ (±0.975 px/s through the spin). Each
# source's light is smeared along a tilted line. The truth image averages the
# PSF along that line; the template (DR3) has the same AC smear but no AL tilt.
# `shear_scale` multiplies the AL component (0 = off, 1 = Rowell amplitudes).
const SHEAR_NPT = 9
function _shear_params(rng)
    φ = 2π * rand(rng)
    fov = rand(rng) < 0.5 ? -1.0 : 1.0
    row = 2rand(rng) - 1
    a = fov * 0.029 + 0.019 * cos(φ) * row        # px/s, AL rate offset
    b = 0.975 * sin(φ)                            # px/s, AC rate
    return a * T_CCD * PIX_AL, b * T_CCD * PIX_AC # mas: full AL and AC extent of the smear line
end

# Twins experiment (F3): a CTI-like trailing tail on the TRUE AL LSF, different
# per CCD, while the IPD fits the symmetric template. Truth kernel for CCD k:
#   (1 − a_k) δ(x) + a_k exp(−x/λ)/λ for x > 0, a_k = lsf_asym × (0.2 … 1.0 over the 9 CCDs),
# λ = lsf_scale. The single-star bias of each CCD is calibrated out (DPAC's
# geometric calibration absorbs it), so only the blend-shape-dependent part of
# the mismatch remains.
const _ASYM_CACHE = Dict{Tuple{UInt,Float64,Float64},PSFTable}()

function _asym_table(tab::PSFTable, a, λ)
    a == 0 && return tab
    key = (objectid(tab), a, λ)
    lock(_PSF_LOCK) do
        get!(_ASYM_CACHE, key) do
            h = tab.al.h
            nk = ceil(Int, 8λ / h)
            k = [i == 0 ? (1 - a) / h : a * exp(-i * h / λ) / λ for i in 0:nk]
            k ./= sum(k) * h
            y = tab.al.y
            z = zeros(length(y))
            for i in eachindex(y), j in 0:min(nk, i - 1)
                z[i] += y[i-j] * k[j+1] * h          # trailing: light displaced to +x
            end
            al = UniformInterp(tab.al.x0, h, z)
            PSFTable(al, UniformInterp(tab.al.x0, h, np_gradient(z, h)), tab.ac, tab.ac_cum, tab.al_pix, tab.ac_pix)
        end
    end
end

# Twins experiment (F3): per-CCD PSF width. The AL profile of CCD k is stretched
# by s_k = 1 + ccd_width_spread × u_k, u_k evenly over [−1, 1] across the AF CCDs
# (Rowell+2021: AL FWHM 1.65–2.65 px across the focal plane, i.e. ±~23 %). Truth
# AND template use the same per-CCD profile (DPAC calibrates per CCD), so single
# stars are unaffected; a blend's single-PSF centroid depends on the width.
const _STRETCH_CACHE = Dict{Tuple{UInt,Float64},PSFTable}()
function _stretch_table(tab::PSFTable, sk)
    sk == 1 && return tab
    lock(_PSF_LOCK) do
        get!(_STRETCH_CACHE, (objectid(tab), sk)) do
            h = tab.al.h; x0 = tab.al.x0; n = length(tab.al.y)
            xs = [x0 + (i - 1) * h for i in 1:n]
            y = [tab.al(x / sk) / sk for x in xs]
            PSFTable(UniformInterp(x0, h, y), UniformInterp(x0, h, np_gradient(y, h)), tab.ac, tab.ac_cum,
                     tab.al_pix, tab.ac_pix)
        end
    end
end
ccd_width(ipd::WatershedIPD, k) = 1 + ipd.ccd_width_spread * (2 * (k - 1) / max(ipd.n_ccd - 1, 1) - 1)

ccd_asym(ipd::WatershedIPD, k) = ipd.lsf_asym * (0.2 + 0.8 * (k - 1) / max(ipd.n_ccd - 1, 1))

"""
    ccd_observations(ipd::WatershedIPD, optics, det, windows, G, dG, r_al, r_ac; seed, return_flux = false)
        -> (c::Matrix (n_ccd × T), flag::BitMatrix[, g_flux::Matrix])

Per-CCD AL centroids relative to the primary (mas) and multi-peak flags; with
`return_flux`, also the fitted G flux in units of the primary's flux (the IPD
flux that the G-band epoch photometry and C use). With `images = []`, every
noisy window the IPD saw is also pushed onto `images` as
(; t, k, samples (e⁻, background included), al, ac (sample-centre offsets from the
primary, mas), background) — the simulator side of DR4 `epoch_image`.

Window priority (`ipd.window_priority`, default on): when the *other* star is the
brighter one (ΔG < 0) and its own window overlaps the target's (|ρ_AL| < 2 hw_al,
|ρ_AC| < 2 hw_ac), the target's window loses the conflict, is truncated, and the
transit is not used (Lindegren+2021 §5.3; DR3 primaries show 0 % odd windows). Its centroids and fluxes are returned as NaN.
"""
function ccd_observations(ipd::WatershedIPD, optics::SeparablePSF, det::AbstractDetector,
                          windows::AbstractWindows, G, dG, r_al, r_ac; seed::Integer = 0, return_flux::Bool = false,
                          centres = nothing, images::Union{Nothing,AbstractVector} = nothing)
    geo = af_geometry(windows, G)
    tab = psf_table(optics)
    f = 10^(-0.4 * dG)
    N, sat = exposure(det, G, :AF)
    T, K = length(r_al), ipd.n_ccd
    rng = keyed_rng(seed, :af_window_noise)
    img = new_window(geo)
    obs = similar(img)
    nA, nC = size(img)
    X = zeros(nA); acw = zeros(nC)
    mask = falses(nA, nC)
    c = zeros(K, T); flag = falses(K, T); gf = zeros(K, T)
    tmpl = [_stretch_table(tab, ccd_width(ipd, k)) for k in 1:K]          # per-CCD width: truth = template
    truth = [_asym_table(tmpl[k], ccd_asym(ipd, k), ipd.lsf_scale) for k in 1:K]
    cal = ipd.lsf_asym > 0 ? [_single_bias(tmpl[k], truth[k], geo, det, N, sat, ipd) for k in 1:K] : zeros(K)
    # Twins experiment: window hopping. With on-board magnitude errors σ (per
    # component, independent per transit), the window is centred on the
    # secondary with probability Φ(−ΔG/(√2σ)); the fit then starts there.
    p_hop = ipd.hop_sigma > 0 ? ndtr(-dG / (sqrt(2) * ipd.hop_sigma)) : 0.0
    hop = falses(T)
    for t in 1:T
        hop[t] = p_hop > 0 && rand(rng) < p_hop
    end
    shear = ipd.shear_scale > 0 ? [_shear_params(rng) for _ in 1:T] : fill((0.0, 0.0), T)
    tmp = similar(img)
    hw_al, hw_ac = geo.n_al / 2 * PIX_AL, geo.n_ac / 2 * PIX_AC
    lost = [ipd.window_priority && dG < 0 && abs(r_al[t]) < 2hw_al && abs(r_ac[t]) < 2hw_ac for t in 1:T]
    for t in 1:T, k in 1:K
        ph_al, ph_ac = rand(rng) - 0.5, rand(rng) - 0.5
        if lost[t]                           # truncated by a brighter neighbour's window: not used
            c[k, t] = NaN; gf[k, t] = NaN
            continue
        end
        x_start = 0.0
        if hop[t]                            # grid centred on the secondary
            ph_al += r_al[t] / PIX_AL; ph_ac += r_ac[t] / PIX_AC; x_start = r_al[t]
        elseif centres !== nothing           # window placed at the on-board detection
            xc, yc = centres[1][t], centres[2][t]
            ph_al += xc / PIX_AL; ph_ac += yc / PIX_AC; x_start = xc
        end
        dX, dY = ipd.shear_scale * shear[t][1], shear[t][2]
        if ipd.shear_scale > 0
            fill!(img, 0.0)
            for q in 1:SHEAR_NPT
                u = (q - 1) / (SHEAR_NPT - 1) - 0.5
                window_image!(tmp, truth[k], geo, f, r_al[t], r_ac[t], ph_al - u * dX / PIX_AL, ph_ac - u * dY / PIX_AC)
                img .+= tmp ./ SHEAR_NPT
            end
        else
            window_image!(img, truth[k], geo, f, r_al[t], r_ac[t], ph_al, ph_ac)
        end
        # noisy samples in e⁻, background subtracted (known background)
        for i in eachindex(img)
            e = img[i] * N
            v = sample_var(det, img[i], N)
            obs[i] = min(e + sqrt(v) * randn(rng), sat)
        end
        satcap = isfinite(sat) ? sat * (1 - 1e-12) : Inf
        nsec = _watershed_mask!(mask, obs, det, N, ipd)
        flag[k, t] = nsec > 0
        ipd.mask || fill!(mask, false)
        for i in 1:nA
            X[i] = ((i - 1) - (nA - 1) / 2) * PIX_AL + ph_al * PIX_AL
        end
        if geo.kind == 0
            # AC position of the template: the primary (AL-only fit, default) or the
            # blend's AC photocentre (an idealised 2-D fit with AC free)
            yc = ipd.ac_photocentre ? f / (1 + f) * r_ac[t] : 0.0
            for j in 1:nC
                Y = ((j - 1) - (geo.n_ac - 1) / 2) * PIX_AC + ph_ac * PIX_AC - yc
                # template: the same AC smear as the truth (DR3 modelled it), no AL tilt
                acw[j] = ipd.shear_scale > 0 ?
                    sum(tab.ac(Y + ((q - 1) / (SHEAR_NPT - 1) - 0.5) * dY) for q in 1:SHEAR_NPT) / SHEAR_NPT : tab.ac(Y)
            end
        else
            acw[1] = ac_enclosed(tab, (-geo.n_ac / 2 + ph_ac) * PIX_AC, (geo.n_ac / 2 + ph_ac) * PIX_AC)
        end
        if images !== nothing
            Yc = geo.kind == 0 ? [((j - 1) - (geo.n_ac - 1) / 2) * PIX_AC + ph_ac * PIX_AC for j in 1:nC] : [ph_ac * PIX_AC]
            push!(images, (; t, k, samples = obs .+ det.bg, al = copy(X), ac = Yc, background = det.bg))
        end
        c[k, t], A = _fit_al(tmpl[k], X, acw, obs, mask, satcap, det, ipd.n_iter, ipd.weights, x_start)
        c[k, t] -= cal[k]
        gf[k, t] = A / N                    # fitted G flux in units of the primary's flux
    end
    return return_flux ? (c, flag, gf) : (c, flag)
end

# Calibrated single-star bias of CCD k: noiseless isolated star, averaged over phases.
function _single_bias(tab, truth, geo, det, N, sat, ipd)
    img = new_window(geo); nA, nC = size(img)
    X = zeros(nA); acw = zeros(nC); mask = falses(nA, nC)
    b = 0.0; nph = 8
    for p in 1:nph
        ph = (p - 0.5) / nph - 0.5
        window_image!(img, truth, geo, 0.0, 0.0, 0.0, ph, 0.0)
        img .*= N
        for i in 1:nA
            X[i] = ((i - 1) - (nA - 1) / 2) * PIX_AL + ph * PIX_AL
        end
        if geo.kind == 0
            for j in 1:nC
                acw[j] = tab.ac(((j - 1) - (geo.n_ac - 1) / 2) * PIX_AC)
            end
        else
            acw[1] = ac_enclosed(tab, -geo.n_ac / 2 * PIX_AC, geo.n_ac / 2 * PIX_AC)
        end
        x, _ = _fit_al(tab, X, acw, min.(img, sat), mask, isfinite(sat) ? sat * (1 - 1e-12) : Inf, det, ipd.n_iter, ipd.weights)
        b += x
    end
    return b / nph
end

# Weighted single-PSF fit (flux A in e⁻, AL position x0) to the unmasked samples.
function _fit_al(tab, X, acw, obs, mask, satcap, det, n_iter, weights = :model, x_start = 0.0)
    nA, nC = size(obs)
    x0 = x_start
    msum = 0.0; osum = 0.0
    for j in 1:nC, i in 1:nA
        (mask[i, j] || obs[i, j] >= satcap) && continue
        msum += tab.al(X[i] - x0) * acw[j]; osum += obs[i, j]
    end
    A = msum > 0 ? max(osum / msum, 1.0) : 1.0
    for _ in 1:n_iter
        a11 = a12 = a22 = b1 = b2 = 0.0
        for j in 1:nC, i in 1:nA
            (mask[i, j] || obs[i, j] >= satcap) && continue
            m = tab.al(X[i] - x0) * acw[j]
            dm = -tab.dal(X[i] - x0) * acw[j]
            w = 1 / max((weights === :data ? max(obs[i, j], 0.0) : A * m) + det.bg + _ron(det)^2, 1.0)
            res = obs[i, j] - A * m
            J2 = A * dm
            a11 += w * m * m; a12 += w * m * J2; a22 += w * J2 * J2
            b1 += w * m * res; b2 += w * J2 * res
        end
        dt = a11 * a22 - a12^2
        dt > 0 || break
        A += (a22 * b1 - a12 * b2) / dt
        x0 += clamp((a11 * b2 - a12 * b1) / dt, -PIX_AL / 2, PIX_AL / 2)
    end
    return x0, A
end

_ron(d::GateCapDetector) = d.ron
_ron(d::GateTableDetector) = d.ron_af

# Marks the basins of significant secondary peaks; returns their number.
function _watershed_mask!(mask, img, det, N, ipd)
    A, C = size(img)
    fill!(mask, false)
    g = _central_max(img)
    peak = img[g]
    # local maxima (strict on the earlier neighbours to break plateaus)
    secs = CartesianIndex{2}[]
    for a in 1:A, c in 1:C
        v = img[a, c]
        CartesianIndex(a, c) == g && continue
        ismax = true
        for da in -1:1, dc in -1:1
            (da == 0 && dc == 0) && continue
            aa, cc = a + da, c + dc
            (1 <= aa <= A && 1 <= cc <= C) || continue
            w = img[aa, cc]
            if w > v || (w == v && (da, dc) < (0, 0))
                ismax = false; break
            end
        end
        ismax || continue
        # prominence over the straight-path saddle to the global maximum
        ga, gc = Tuple(g)
        sad = Inf
        nl = 40
        a0, c0 = _nearest_on_plateau(img, a, c, ga, gc)   # plateau edge facing the peak: symmetric under ρ → −ρ
        for k in 0:nl-1
            u = k / (nl - 1)
            ia = round(Int, a0 + u * (ga - a0)); ic = round(Int, c0 + u * (gc - c0))
            sad = min(sad, img[ia, ic])
        end
        P = v - sad
        σP = sqrt(sample_var(det, max(v, 0) / N, N) + sample_var(det, max(sad, 0) / N, N))
        (P > ipd.kappa * σP && P > ipd.eta * peak) && push!(secs, CartesianIndex(a, c))
    end
    isempty(secs) && return 0
    # the peak that is kept: the global maximum, or (keep = :central) the significant peak nearest the window centre
    kept = g
    if ipd.keep === :central
        ca, cc = (A + 1) / 2, (C + 1) / 2
        # central region: 2.5 AL and 1.5 AC samples (about 150 x 270 mas), wide enough to hold both stars of a
        # pair that the sky mapper does not split (window then on the photocentre), narrow enough to exclude a
        # companion the window was not placed on
        near(p) = abs(p[1] - ca) <= 2.5 && abs(p[2] - cc) <= 1.5
        d2(p) = ((p[1] - ca) * PIX_AL)^2 + ((p[2] - cc) * PIX_AC)^2
        if !near(g)                                                        # the global maximum is not the central object
            cen = [q for q in secs if near(q)]
            if !isempty(cen)                                               # the brightest significant peak at the centre
                kept = cen[argmax([img[q] for q in cen])]
            else                                                           # none there: the nearest significant peak
                for q in secs
                    d2(q) < d2(kept) && (kept = q)
                end
            end
        end
    end
    # steepest-ascent basins: the kept peak's basin is labelled -1, every other peak's basin is masked
    label = zeros(Int, A, C)
    for (k, q) in enumerate(secs)
        q == kept || _flood!(label, img, q, k)
    end
    kept == g || _flood!(label, img, g, length(secs) + 1)
    _flood!(label, img, kept, -1)
    for a in 1:A, c in 1:C
        mask[a, c] = _basin(img, label, a, c) > 0
    end
    return length(secs)
end

# The global maximum. Saturated cores are plateaus of exactly equal samples, and
# `argmax` would take the first in array order, which breaks the ρ → −ρ symmetry of
# the response: among equal maxima, take the one nearest the window centre.
function _central_max(img)
    peak = maximum(img)
    A, C = size(img)
    ca, cc = (A + 1) / 2, (C + 1) / 2
    best, bd = CartesianIndex(1, 1), Inf
    for j in 1:C, i in 1:A
        img[i, j] == peak || continue
        d = (i - ca)^2 + (j - cc)^2
        d < bd && ((best, bd) = (CartesianIndex(i, j), d))
    end
    return best
end

# The sample of the plateau of exactly equal samples containing (a, c) nearest (ga, gc).
function _nearest_on_plateau(img, a, c, ga, gc)
    A, C = size(img)
    v = img[a, c]
    any(1 <= a + da <= A && 1 <= c + dc <= C && (da, dc) != (0, 0) && img[a+da, c+dc] == v for da in -1:1, dc in -1:1) ||
        return a, c                          # the usual case: an isolated maximum
    seen = Set([(a, c)]); stack = [(a, c)]; best = (a, c); bd = (a - ga)^2 + (c - gc)^2
    while !isempty(stack)
        x, y = pop!(stack)
        for da in -1:1, dc in -1:1
            u, w = x + da, y + dc
            (1 <= u <= A && 1 <= w <= C && (u, w) ∉ seen && img[u, w] == v) || continue
            push!(seen, (u, w)); push!(stack, (u, w))
            d = (u - ga)^2 + (w - gc)^2
            d < bd && ((best, bd) = ((u, w), d))
        end
    end
    return best
end

# Labels a maximum and the plateau of exactly equal samples connected to it, so that
# steepest ascent ending anywhere on a saturated core reaches the label.
function _flood!(label, img, s::CartesianIndex, k)
    A, C = size(img)
    v = img[s]
    stack = [Tuple(s)]
    label[s] = k
    while !isempty(stack)
        a, c = pop!(stack)
        for da in -1:1, dc in -1:1
            aa, cc = a + da, c + dc
            (1 <= aa <= A && 1 <= cc <= C) || continue
            if label[aa, cc] == 0 && img[aa, cc] == v
                label[aa, cc] = k
                push!(stack, (aa, cc))
            end
        end
    end
    return label
end

function _basin(img, label, a, c)
    A, C = size(img)
    for _ in 1:(A + C) * 2
        label[a, c] != 0 && return label[a, c]
        best, ba, bc = img[a, c], a, c
        for da in -1:1, dc in -1:1
            aa, cc = a + da, c + dc
            (1 <= aa <= A && 1 <= cc <= C) || continue
            if img[aa, cc] > best
                best, ba, bc = img[aa, cc], aa, cc
            end
        end
        (ba == a && bc == c) && return 0          # a non-significant maximum
        a, c = ba, bc
    end
    return 0
end

"""
    centroid_scatter(ipd::WatershedIPD, optics, det, windows, G, dG, r_al, r_ac; nseeds = 16, seed = 0)
        -> (; c_mean, c_var, c_var_iso, p_mp)

Response-table cell of the noisy-window IPD at one static scene (r_al, r_ac relative
to the primary, mas): `nseeds` independent transits, each with its own sub-pixel
phases and window noise, give per-transit centroids (mean over the CCDs, relative
to the primary). Returns their mean, their variance (the seed variance at this
scene), the same variance for a single star at this G (`c_var_iso`: photon and read
noise only) and the multi-peak fraction. σ_c,twin² = max(c_var − c_var_iso, 0)/r_al²
is GaiaTwin's own per-transit response error, evaluated by a fit at its model state.
"""
function centroid_scatter(ipd::WatershedIPD, optics::SeparablePSF, det::AbstractDetector, windows::AbstractWindows,
                          G, dG, r_al, r_ac; nseeds::Integer = 16, seed::Integer = 0, c_var_iso = nothing)
    v(x) = (μ = sum(x) / length(x); sum(abs2, x .- μ) / (length(x) - 1))
    c, fl = ccd_observations(ipd, optics, det, windows, G, dG, fill(Float64(r_al), nseeds), fill(Float64(r_ac), nseeds); seed)
    ct = vec(sum(c; dims = 1)) ./ size(c, 1)
    if c_var_iso === nothing                 # pass it in when tabulating many cells at one G
        ci, _ = ccd_observations(ipd, optics, det, windows, G, 30.0, zeros(nseeds), zeros(nseeds); seed = seed + 7919)
        c_var_iso = v(vec(sum(ci; dims = 1)) ./ size(ci, 1))
    end
    good = filter(isfinite, ct)
    return (; c_mean = isempty(good) ? NaN : sum(good) / length(good), c_var = length(good) > 1 ? v(good) : NaN,
            c_var_iso, p_mp = sum(fl) / length(fl))
end
