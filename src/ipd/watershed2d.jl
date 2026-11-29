# IPD on rung-2 optics: the truth image is built from the 2-D
# wavefront PSF of each component at this transit's conditions; the fit uses a
# separate DPAC-side template that knows only what DPAC's calibration knows.
#
# `others`: further components of the scene, each (; f, r_al, r_ac, teff, logg) with flux ratio `f` to the
# primary and per-transit offsets from the primary (mas); they are in the image but not in the template, the
# masking priority or the on-board step.
# `ccd_sources[t]`: sources from the universe (`window_scene`), each (; dG, r_al, r_ac, teff, logg,
# fov, smear, window) with contrast to the primary, per-CCD offsets (mas), its own telescope, its own AC smear and
# whether it has its own on-board window. A brighter one with a window takes priority: full overlap removes the
# target's window on that CCD (NaN; `acq_flags` bit 7), partial overlap truncates a 1-D window (bit 4; not AF1).
# `gate_lines` (K × T): exposure lines imposed by another star's gate on that CCD (NaN for none; bit 2).
# Truth, per transit and CCD: field of view, CCD wavefront, this transit's wavefront
# drift (`OpticsVariation`), this transit's AC smear, each component's own SED and
# its own brighter-fatter width (`bf`).
# Template: the mean wavefront of its calibration unit (field of view × CCD), the
# composite colour of the source, no flux dependence. For a single star at the mean
# conditions truth = template, so single stars are unbiased by construction; the
# per-transit differences are what a blend turns into a centroid error.

"""
    DPACTemplate(; per_fov = true, per_ccd = true, ac_smear = true, fit_ac = true, teff = NaN)

What the fit's template knows. `per_fov`/`per_ccd`: calibrated per field of view and
per CCD (else the FoV-1 / central-CCD profile is used for all). `ac_smear`: the
template carries this transit's AC motion smear (DR3 did). `fit_ac`: in 2-D windows
the AC position is a free parameter (DR3 WC0); otherwise it is held at the primary.
`colour`: how the template colour is set. `:nu_eff` (5p sources): the single-star spectrum whose
ν_eff equals the blend's BP+RP-weighted ν_eff, as DPAC measures it. `:default` (6p sources):
the default colour ν_eff = 1.43 µm⁻¹. `:g_mean`: the G-flux-weighted mean temperature (the first
rung-2 choice, kept for comparison). `teff` overrides all of them when finite. `time = false` freezes the template at the reset state;
`lag` ∈ [0, 1] is the fraction of the time-dependent term the template misses (the calibration follows the
widening with a delay: Rowell+2021 §3.4.5).
"""
Base.@kwdef struct DPACTemplate
    per_fov::Bool = true
    per_ccd::Bool = true
    ac_smear::Bool = true
    fit_ac::Bool = true
    teff::Float64 = NaN
    colour::Symbol = :nu_eff
    time::Bool = true          # the template follows the time-dependent width (DPAC's running PLSF solution)
    lag::Float64 = 0.0         # fraction of the time-dependent wavefront term the template misses (0 = follows it exactly)
end

"""Template temperature for a pair (see [`DPACTemplate`](@ref))."""
function template_teff(tp::DPACTemplate, teff, logg, f; a0 = 0.0)
    isnan(tp.teff) || return tp.teff
    tp.colour === :g_mean && return (teff[1] + f * teff[2]) / (1 + f)
    tp.colour === :default && return teff_of_nu(1.43; logg = logg[1])
    (teff[1] == teff[2] && a0 == 0) && return Float64(teff[1])
    return teff_of_nu(blend_nu_eff(teff, logg, f; a0); logg = logg[1])     # the unreddened star with the blend's measured colour
end

"""
    OpticsVariation(; wfe = WFE(), levels = 3)

Wavefront drift that the calibration does not follow (time within a calibration
interval, AC field position): each transit draws one of `levels` equally likely
multiples of `wfe` (rms = `wfe`), added to the truth wavefront only.
"""
Base.@kwdef struct OpticsVariation
    wfe::WFE = WFE()
    levels::Int = 3
end
function _variation_levels(n)
    n <= 1 && return [0.0]
    z = [2 * (i - 1) / (n - 1) - 1 for i in 1:n]
    return z ./ sqrt(sum(abs2, z) / n)
end

const _SMEAR_LEVELS = (0.125, 0.375, 0.625, 0.875)

function ccd_observations(ipd::WatershedIPD, o::WFEOptics, det::AbstractDetector, windows::AbstractWindows,
                          G, dG, r_al, r_ac; seed::Integer = 0, return_flux::Bool = false,
                          template::DPACTemplate = o.template === nothing ? DPACTemplate() : o.template,
                          teff = (5800.0, 5800.0), logg = (4.5, 4.5), a0 = 0.0,
                          variation::Union{Nothing,OpticsVariation} = nothing, fov = nothing,
                          bf = (0.0, 0.0), return_ac::Bool = false, effects::Union{Nothing,CCDEffects} = o.effects,
                          centres = nothing, images = nothing, jd = nothing, others = (),
                          ccd_sources = nothing, gate_lines = nothing, acq_flags = nothing,
                          f_onboard = nothing, f_colour = nothing)
    images === nothing || throw(ArgumentError("image export is not yet available on WFEOptics"))
    geo = af_geometry(windows, G)
    f = 10^(-0.4 * dG)
    # The secondary's share of the light the on-board magnitude and the calibration see, per transit (`f_onboard`:
    # f when the VPU saw the pair as one object, 0 when it saw two; `simulate` takes it from the on-board centring),
    # and of the source's catalogue colour, which sets the template (`f_colour`: f times the secondary's mean BP/RP
    # window fraction; `simulate` computes it). Not given: the whole secondary in both (the rule before 2026-11-28,
    # which let a secondary far outside every window change the gate, the calibration and the template).
    fob = f_onboard === nothing ? fill(f, length(r_al)) : f_onboard
    length(fob) == length(r_al) || throw(DimensionMismatch("f_onboard has $(length(fob)) values for $(length(r_al)) transits"))
    fcol = f_colour === nothing ? f : f_colour
    N0, sat0 = exposure(det, G, :AF)
    T, K = length(r_al), ipd.n_ccd
    rng = keyed_rng(seed, :af_window_noise)
    img = new_window(geo); obs = similar(img); E = similar(img)
    nA, nC = size(img)
    mask = falses(nA, nC)
    c = zeros(K, T); cac = zeros(K, T); flag = falses(K, T); gf = zeros(K, T)
    ac_box = geo.kind == 0 ? PIX_AC : geo.n_ac * PIX_AC
    acw2 = geo.kind == 0 ? 1.0 : min(1.0, 1 / (2 * sqrt(π) * max(hypot(o.sigma_ac, 60.0) / PIX_AC, 0.3)))
    teff_t = template_teff(template, teff, logg, fcol; a0)
    lv = variation === nothing ? [0.0] : _variation_levels(variation.levels)
    hw_al, hw_ac = geo.n_al / 2 * PIX_AL, geo.n_ac / 2 * PIX_AC
    X = zeros(nA); Y = zeros(nC)
    ones_c = ones(nC)
    colscale = [effects === nothing || effects.fwc_colscatter == 0 ? ones_c :
                exp.(effects.fwc_colscatter .* randn(keyed_rng(seed + k, :fwc_columns), nC)) for k in 1:K]
    cal = Dict{Tuple{Int,Int,Float64,Float64},Float64}()
    for t in 1:T
        srcs_t = ccd_sources === nothing ? () : ccd_sources[t]
        fv = fov === nothing ? rand(rng, 1:2) : fov[t]
        extra = variation === nothing ? WFE() : lv[rand(rng, 1:length(lv))] * variation.wfe
        tw = jd === nothing ? WFE() : time_wfe(o, jd[t])          # contamination state at this transit
        extra = extra + tw
        textra = template.time ? (1 - template.lag) * tw : WFE()
        row = o.n_rows > 1 ? rand(rng, 1:o.n_rows) : 1          # the CCD row this transit crosses
        G_ob = G - 2.5 * log10(1 + fob[t])                          # the on-board object's magnitude
        own_lines = _af_lines(det, G_ob)                            # its own gate (another star's shorter one wins)
        smear = o.ac_rate > 0 ? o.ac_rate * gate_fraction(det, G_ob) * _SMEAR_LEVELS[rand(rng, 1:4)] : 0.0
        lost = ipd.window_priority && dG < 0 && abs(r_al[t]) < ipd.conflict_al * hw_al && abs(r_ac[t]) < ipd.conflict_ac * hw_ac
        trunc = ipd.window_priority && ipd.truncate && dG < 0 && !lost && abs(r_al[t]) < 2hw_al && abs(r_ac[t]) < 2hw_ac
        N, sat, lines = N0, sat0, 0.0
        if effects !== nothing
            σv = G_ob <= effects.gvpu_sat_G ? effects.gvpu_sigma_sat : effects.gvpu_sigma
            N, sat, lines = exposure_at(det, G, G_ob + σv * randn(rng))
        end
        for k in 1:K
            ph_al, ph_ac = rand(rng) - 0.5, rand(rng) - 0.5
            ci = effects === nothing ? 0.0 : rand(rng)
            if lost
                c[k, t] = NaN; gf[k, t] = NaN; cac[k, t] = NaN
                continue
            end
            xc, yc = centres === nothing ? (0.0, 0.0) : (centres[1][t], centres[2][t])
            # another star's gate on this CCD shortens the exposure; a brighter source's window takes priority
            Nk, linesk = N, lines
            if gate_lines !== nothing && isfinite(gate_lines[k, t]) && gate_lines[k, t] < own_lines
                Nk = N * gate_lines[k, t] / own_lines; linesk = gate_lines[k, t]
                acq_flags === nothing || (acq_flags[k, t] |= 0x04)
            end
            lost_k = false; trunc_k = false
            for s3 in srcs_t
                (s3.window && s3.dG < -2.5 * log10(1 + f)) || continue
                dal, dac = s3.r_al[k] - xc, s3.r_ac[k] - yc
                if abs(dal) < ipd.conflict_al * hw_al && abs(dac) < ipd.conflict_ac * hw_ac
                    lost_k = true
                elseif geo.kind != 0 && k >= 2 && abs(dal) < 2hw_al && abs(dac) < 2hw_ac
                    trunc_k = true
                end
            end
            if lost_k
                c[k, t] = NaN; gf[k, t] = NaN; cac[k, t] = NaN
                acq_flags === nothing || (acq_flags[k, t] |= 0x80)
                continue
            end
            T1 = psf2d(o; half_al = o.table_half[1], half_ac = o.table_half[2], fov = fv, ccd = k, row, teff = teff[1], logg = logg[1], a0, extra, ac_box, ac_smear = smear, bf = bf[1])
            T2 = psf2d(o; half_al = o.table_half[1], half_ac = o.table_half[2], fov = fv, ccd = k, row, teff = teff[2], logg = logg[2], a0, extra, ac_box, ac_smear = smear, bf = bf[2])
            tm = psf2d(o; half_al = o.table_half[1], half_ac = o.table_half[2], fov = template.per_fov ? fv : 1, ccd = template.per_ccd ? k : (K + 1) ÷ 2, row = template.per_ccd ? row : 1, teff = teff_t, logg = logg[1],
                       extra = textra, ac_box, ac_smear = template.ac_smear ? smear : 0.5 * o.ac_rate)
            # window placed at the on-board detection (`centres`, mas from the primary) or on the primary
            _grid!(X, Y, geo, ph_al + xc / PIX_AL, ph_ac + yc / PIX_AC)
            for j in 1:nC, i in 1:nA
                E[i, j] = Nk * (T1(X[i], Y[j]) + f * T2(X[i] - r_al[t], Y[j] - r_ac[t]))
            end
            for c3 in others                     # further components (triples): each imaged with its own spectrum
                # beyond the image table from every sample of the window it adds no light: skip the table lookup
                (abs(c3.r_al[t] - xc) > o.table_half[1] + hw_al + 2PIX_AL ||
                 abs(c3.r_ac[t] - (geo.kind == 0 ? yc : 0.0)) > o.table_half[2] + hw_ac + 2PIX_AC) && continue
                T3 = psf2d(o; half_al = o.table_half[1], half_ac = o.table_half[2], fov = fv, ccd = k, row, teff = c3.teff, logg = c3.logg,
                           a0, extra, ac_box, ac_smear = smear)
                for j in 1:nC, i in 1:nA
                    E[i, j] += Nk * c3.f * T3(X[i] - c3.r_al[t], Y[j] - c3.r_ac[t])
                end
            end
            for s3 in srcs_t                     # universe sources: own telescope, own smear, offsets per CCD
                (abs(s3.r_al[k] - xc) > o.table_half[1] + hw_al + 2PIX_AL ||
                 abs(s3.r_ac[k] - (geo.kind == 0 ? yc : 0.0)) > o.table_half[2] + hw_ac + 2PIX_AC) && continue
                T3 = psf2d(o; half_al = o.table_half[1], half_ac = o.table_half[2], fov = s3.fov, ccd = k, row, teff = s3.teff,
                           logg = s3.logg, extra, ac_box, ac_smear = s3.smear)
                f3 = 10^(-0.4 * s3.dG)
                for j in 1:nC, i in 1:nA
                    E[i, j] += Nk * f3 * T3(X[i] - s3.r_al[k], Y[j] - s3.r_ac[k])
                end
            end
            effects === nothing || apply_ccd!(E, effects, acw2, sat, ci, colscale[k])
            fill!(mask, false)
            for j in 1:nC, i in 1:nA
                cap = sat * colscale[k][j]
                obs[i, j] = min(E[i, j] + sqrt(sample_var(det, E[i, j] / Nk, Nk)) * randn(rng), cap)
            end
            nsec = _watershed_mask!(mask, obs, det, Nk, ipd)
            flag[k, t] = nsec > 0
            ipd.mask || fill!(mask, false)
            for j in 1:nC, i in 1:nA
                if obs[i, j] >= sat * colscale[k][j] * (1 - 1e-12)
                    mask[i, j] = true
                    # blooming spills the excess into the neighbours along the column: they are not saturated
                    # but no longer follow the PSF, so they are masked too (`mask_bloom`)
                    if effects !== nothing && effects.bloom && effects.mask_bloom
                        i > 1 && (mask[i-1, j] = true)
                        i < nA && (mask[i+1, j] = true)
                    end
                end
            end
            if trunc                             # samples inside the brighter neighbour's window belong to it
                for j in 1:nC, i in 1:nA
                    abs(X[i] - r_al[t]) < hw_al && (mask[i, j] = true)
                end
            end
            if trunc_k                           # samples inside a brighter universe source's window are eliminated
                for s3 in srcs_t
                    (s3.window && s3.dG < -2.5 * log10(1 + f)) || continue
                    (abs(s3.r_al[k] - xc) < 2hw_al && abs(s3.r_ac[k] - yc) < 2hw_ac) || continue
                    for j in 1:nC, i in 1:nA
                        abs(X[i] - s3.r_al[k]) < hw_al && (mask[i, j] = true)
                    end
                end
                acq_flags === nothing || (acq_flags[k, t] |= 0x10)
            end
            fit_ac = template.fit_ac && geo.kind == 0
            # start: the window centre, or, when the watershed masked a peak, the brightest sample it kept
            # (the kept peak can be the neighbour; starting at a masked position diverges)
            xs = xc; ys = fit_ac ? yc : 0.0
            if nsec > 0 && ipd.mask
                best = -Inf
                for j in 1:nC, i in 1:nA
                    (!mask[i, j] && obs[i, j] > best) && ((best, xs, ys) = (obs[i, j], X[i], fit_ac ? Y[j] : 0.0))
                end
            end
            c[k, t], cac[k, t], A = _fit_2d(tm, X, Y, obs, mask, Inf, det, ipd.n_iter, ipd.weights, fit_ac, xs, ys)
            if effects !== nothing
                # calibration unit (field of view, CCD, gate): the single-star bias at the source's flux (the
                # on-board object's) and catalogue colour is known to the calibration and removed
                c[k, t] -= get!(cal, (fv, k + 100 * row, linesk, fob[t])) do
                    ts = psf2d(o; half_al = o.table_half[1], half_ac = o.table_half[2], fov = fv, ccd = k, row, teff = teff_t, logg = logg[1], extra = tw, ac_box, ac_smear = smear)
                    _single_bias_2d(ts, tm, geo, det, Nk * (1 + fob[t]), sat, effects, acw2, ipd, fit_ac)
                end
            end
            gf[k, t] = A / Nk
        end
    end
    return_ac && return (c, flag, gf, cac)
    return return_flux ? (c, flag, gf) : (c, flag)
end

function _grid!(X, Y, geo, ph_al, ph_ac)
    nA, nC = length(X), length(Y)
    for i in 1:nA
        X[i] = ((i - 1) - (nA - 1) / 2) * PIX_AL + ph_al * PIX_AL
    end
    for j in 1:nC
        Y[j] = geo.kind == 0 ? ((j - 1) - (nC - 1) / 2) * PIX_AC + ph_ac * PIX_AC : ph_ac * PIX_AC
    end
end

# Noise-free single-star AL bias of one calibration unit with the CCD effects on (mean charge-injection phase).
function _single_bias_2d(truth::PSF2D, tm::PSF2D, geo, det, Ntot, sat, fx::CCDEffects, acw2, ipd, fit_ac)
    img = new_window(geo); nA, nC = size(img)
    X = zeros(nA); Y = zeros(nC); mask = falses(nA, nC)
    b = 0.0; nph = 4
    for p in 1:nph
        _grid!(X, Y, geo, (p - 0.5) / nph - 0.5, 0.0)
        for j in 1:nC, i in 1:nA
            img[i, j] = Ntot * truth(X[i], Y[j])
        end
        apply_ccd!(img, fx, acw2, sat, 0.5, ones(nC))
        for i in eachindex(img)
            mask[i] = img[i] >= sat * (1 - 1e-12)
        end
        x, _, _ = _fit_2d(tm, X, Y, img, mask, Inf, det, ipd.n_iter, ipd.weights, fit_ac)
        b += x
    end
    return b / nph
end

# Weighted fit of one 2-D template: flux A (e⁻), AL position x0 and (optionally) AC position y0.
function _fit_2d(tm::PSF2D, X, Y, obs, mask, satcap, det, n_iter, weights, fit_ac::Bool, x_start = 0.0, y_start = 0.0)
    nA, nC = size(obs)
    x0 = x_start; y0 = y_start
    msum = 0.0; osum = 0.0
    for j in 1:nC, i in 1:nA
        (mask[i, j] || obs[i, j] >= satcap) && continue
        msum += tm(X[i] - x0, Y[j] - y0); osum += obs[i, j]
    end
    A = msum > 0 ? max(osum / msum, 1.0) : 1.0
    H = zeros(3, 3); g = zeros(3)
    for _ in 1:n_iter
        fill!(H, 0.0); fill!(g, 0.0)
        for j in 1:nC, i in 1:nA
            (mask[i, j] || obs[i, j] >= satcap) && continue
            dx, dy = X[i] - x0, Y[j] - y0
            m = tm(dx, dy)
            J1 = m; J2 = -A * dal(tm, dx, dy); J3 = fit_ac ? -A * dac(tm, dx, dy) : 0.0
            w = 1 / max((weights === :data ? max(obs[i, j], 0.0) : A * m) + det.bg + _ron(det)^2, 1.0)
            r = obs[i, j] - A * m
            H[1, 1] += w * J1 * J1; H[1, 2] += w * J1 * J2; H[1, 3] += w * J1 * J3
            H[2, 2] += w * J2 * J2; H[2, 3] += w * J2 * J3; H[3, 3] += w * J3 * J3
            g[1] += w * J1 * r; g[2] += w * J2 * r; g[3] += w * J3 * r
        end
        H[2, 1] = H[1, 2]; H[3, 1] = H[1, 3]; H[3, 2] = H[2, 3]
        if fit_ac
            LinearAlgebra.det(H) > 0 || break
            d = H \ g
            A += d[1]; x0 += clamp(d[2], -PIX_AL / 2, PIX_AL / 2); y0 += clamp(d[3], -PIX_AC / 2, PIX_AC / 2)
        else
            dt = H[1, 1] * H[2, 2] - H[1, 2]^2
            dt > 0 || break
            A += (H[2, 2] * g[1] - H[1, 2] * g[2]) / dt
            x0 += clamp((H[1, 1] * g[2] - H[1, 2] * g[1]) / dt, -PIX_AL / 2, PIX_AL / 2)
        end
    end
    return x0, y0, A
end

# Layers not yet on the 2-D PSF use the separable stand-in carried by the optics.
function sm_local_resolve_prob(on::SMResolution, o::WFEOptics, det::AbstractDetector, G, dG, r_al, r_ac, ph_al, ph_ac;
                      fov = nothing, teff = (5800.0, 5800.0), logg = (4.5, 4.5))
    o.sm_mode === :separable && return sm_local_resolve_prob(on, o.sm, det, G, dG, r_al, r_ac, ph_al, ph_ac)
    # the sky mapper of this transit's field of view, with its own (larger) wavefront error
    osm = WFEOptics(wfe = o.sm_wfe_scale * o.wfe, wfe_fov2 = o.sm_wfe_scale * o.wfe_fov2, sigma_al = o.sigma_al, sigma_ac = o.sigma_ac,
                    ac_wing_frac = o.ac_wing_frac, ac_wing_sigma = o.ac_wing_sigma, halo = o.halo)
    geo0 = sm_geometry(on)
    tabs = [(psf2d(osm; fov = fv, teff = teff[1], logg = logg[1], al_pix = geo0.pix_al, ac_box = geo0.pix_ac,
                   half_al = 6000.0, half_ac = 6000.0, hx = 8.0, hy = 24.0),
             psf2d(osm; fov = fv, teff = teff[2], logg = logg[2], al_pix = geo0.pix_al, ac_box = geo0.pix_ac,
                   half_al = 6000.0, half_ac = 6000.0, hx = 8.0, hy = 24.0)) for fv in 1:2]
    f = 10^(-0.4 * dG)
    N, sat = exposure(det, G, :SM)
    img = new_window(geo0)
    out = similar(r_al, Float64)
    s = 20.0
    for t in eachindex(r_al)
        fv = fov === nothing ? 1 + (t % 2) : fov[t]
        T1, T2 = tabs[fv]
        geo = sm_geometry(on, r_al[t], r_ac[t])
        size(img) == (geo.n_al, geo.n_ac) || (img = new_window(geo))
        for j in 1:geo.n_ac
            Y = ((j - 1) - (geo.n_ac - 1) / 2) * geo.pix_ac + ph_ac[t] * geo.pix_ac
            for i in 1:geo.n_al
                X = ((i - 1) - (geo.n_al - 1) / 2) * geo.pix_al + ph_al[t] * geo.pix_al
                img[i, j] = T1(X, Y) + f * T2(X - r_al[t], Y - r_ac[t])
            end
        end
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
psf_table(o::WFEOptics; kw...) = psf_table(o.sm; kw...)

"""Exposure of the gate used at magnitude `G` as a fraction of the ungated CCD crossing (AC smear scales with it)."""
gate_fraction(d::GateTableDetector, G) = af_lines(d, G) / d.gate_lines[1]
gate_fraction(::AbstractDetector, G) = 1.0
