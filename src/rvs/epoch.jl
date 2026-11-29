# RVS spectrum rung: per-transit composite spectrum,
# epoch RV by cross-correlation, and the DR3 RV time-series statistics.
#
# Per FoV transit (the three RVS CCD spectra are combined):
#   F(λ) = Σ_i w_i S_i(λ; v_i),
#   v_i = v_orb,i − 0.146 km s⁻¹ mas⁻¹ × (x_i − c_t),
# where S_i is component i's normalised synthetic spectrum (RVSLibrary), w_i its
# G_RVS flux times the fraction of its light inside the RVS window AC (±5 px,
# 1-D windows), x_i its AL position and c_t the AGIS reference position: the
# single-source 5p track fitted to the IPD centroids, i.e. the field angle the
# wavelength calibration assumes. The second term is the window-centre/wavelength-scale coupling
# (Holl+2023b §3.3.1): a component offset along scan from the source
# position is dispersed onto shifted wavelengths. The epoch RV is the peak of the
# cross-correlation with a single-star template at the primary's parameters (DR3
# uses one template per source, `rv_template_teff/logg/fe_h`).
#
# Noise: photon + read noise from G_RVS (zero point 21.317, Sartoretti+2023 §7),
# plus an epoch floor σ0 calibrated on isolated stars (see `rvs_source`), which
# stands for the calibration, wavelength-scale and template errors that the
# synthetic spectra do not carry. Rung-2 simplifications: a secondary beyond
# `resolved_rho` is assumed to have its own window and to be deblended away
# (DR3 deblending, Katz+2023 §3.5); no AC truncation; no RVS LSF variations.

const RV_PER_MAS = -0.146                   # km s⁻¹ per mas of AL offset (Holl+2023b §3.3.1)
const ZP_GRVS = 21.317

"""
    RVSInstrument(; lnλ_lo, lnλ_hi, dv_pix, t_exp, ron, n_lag, deblend)

Pixel grid of the combined RVS spectrum (846–870 nm, 8.53 km s⁻¹ per pixel),
exposure (3 CCDs × 4.42 s), read noise per pixel, CCF lag range in pixels, and
the deblending rule for resolved secondaries.
"""
Base.@kwdef struct RVSInstrument
    lnλ_lo::Float64 = log(8460.0)
    lnλ_hi::Float64 = log(8700.0)
    dv_pix::Float64 = 8.53
    t_exp::Float64 = 3 * 4.4167
    ron::Float64 = 3.18
    n_lag::Int = 40
    ac_halfwidth::Float64 = 5 * 176.8       # mas, 10-pixel RVS window
    resolved_rho::Float64 = 1000.0          # mas: secondaries beyond this have their own window
end

pixel_grid(inst::RVSInstrument) = collect(inst.lnλ_lo:(inst.dv_pix / C_KMS):inst.lnλ_hi)

"""G_RVS from G and G − G_RP (Sartoretti+2023 Eqs. 2–3), clamped to their validity range."""
function grvs_from_g_rp(G, RP)
    x = clamp(G - RP, -0.15, 1.7)
    d = x <= 1.2 ? -0.0397 - 0.2852x - 0.0330x^2 - 0.0867x^3 :
                   -4.0618 + 10.0187x - 9.0532x^2 + 2.6089x^3
    return RP + d
end

"""Cross-correlation RV (km/s) of `obs` against `tmpl` (same pixel grid), parabolic peak."""
function ccf_rv(obs::AbstractVector, tmpl::AbstractVector, inst::RVSInstrument)
    n = length(obs); L = inst.n_lag
    mo = sum(obs) / n; mt = sum(tmpl) / n
    best, kbest = -Inf, 0
    c = zeros(2L + 1)
    for (j, k) in enumerate(-L:L)
        s = 0.0
        for i in max(1, 1 + k):min(n, n + k)
            s += (obs[i] - mo) * (tmpl[i-k] - mt)
        end
        c[j] = s
        s > best && ((best, kbest) = (s, j))
    end
    (kbest == 1 || kbest == 2L + 1) && return (kbest - L - 1) * inst.dv_pix
    a, b, d = c[kbest-1], c[kbest], c[kbest+1]
    δ = 0.5 * (a - d) / (a - 2b + d)
    return ((kbest - L - 1) + δ) * inst.dv_pix
end

"""
    rvs_epochs(lib, inst, comps, v, w, rng; template) -> (rv, σ_photon)

Epoch RVs for T transits. `comps` = per-component rest spectra (fine grid),
`v` = T × n_comp velocities (km/s), `w` = T × n_comp electron totals of each
component in the window. Returns the CCF RVs (relative to the template rest
frame) and a photon-noise error estimate per epoch from a noise-only
perturbation of the same spectrum.
"""
function rvs_epochs(lib::RVSLibrary, inst::RVSInstrument, comps, v::AbstractMatrix, w::AbstractMatrix, rng;
                    template)
    lnλ = pixel_grid(inst)
    npx = length(lnλ)
    tm = sample_shifted(lib, template, 0.0, lnλ)
    T = size(v, 1)
    rv = zeros(T); σp = zeros(T)
    obs = zeros(npx)
    for t in 1:T
        fill!(obs, 0.0)
        for i in eachindex(comps)
            w[t, i] > 0 || continue
            obs .+= (w[t, i] / npx) .* sample_shifted(lib, comps[i], v[t, i], lnλ)
        end
        noiseless = copy(obs)
        for k in 1:npx
            obs[k] += sqrt(max(noiseless[k], 0.0) + inst.ron^2) * randn(rng)
        end
        rv[t] = ccf_rv(obs, tm, inst)
        # photon-noise σ: the analytic CCF precision, Σ (dF/dv)² / var  (Bouchy+2001 form)
        q = 0.0
        for k in 2:npx-1
            dF = (noiseless[k+1] - noiseless[k-1]) / (2inst.dv_pix)
            q += dF^2 / (max(noiseless[k], 0.0) + inst.ron^2)
        end
        σp[t] = 1 / sqrt(max(q, 1e-30))
    end
    return rv, σp
end

"""
DR3-style RV time-series statistics from epoch RVs and errors:
`rv_amplitude_robust` (max − min after removing > 5 robust-σ outliers,
Katz+2023 §6) and `rv_chisq_pvalue` (constancy χ², ν = n − 1).
"""
function rv_statistics(rv::AbstractVector, σ::AbstractVector)
    n = length(rv)
    n >= 2 || return (; amplitude = NaN, chisq_pvalue = NaN, n)
    med = sort(rv)[(n+1)÷2]
    mad = 1.4826 * sort(abs.(rv .- med))[(n+1)÷2]
    keep = abs.(rv .- med) .<= 5 * max(mad, 1e-6)
    amp = maximum(rv[keep]) - minimum(rv[keep])
    wt = 1 ./ σ .^ 2
    m = sum(wt .* rv) / sum(wt)
    χ2 = sum(wt .* (rv .- m) .^ 2)
    return (; amplitude = amp, chisq_pvalue = chisq_sf(χ2, n - 1), n)
end

"""Upper-tail χ² probability, via the regularised incomplete gamma function."""
chisq_sf(x, k) = gamma_inc(k / 2, x / 2)[2]

"""
    rvs_source(lib, inst, optics, tr, sim, phot, pars; v_orb, n_epochs, sigma0, seed)

Epoch RVs of a pair for `n_epochs` transits drawn from `tr` (DR3 `rv_nb_transits`).
`phot` = `pair_photometry`, `pars` = (; teff1, logg1, teff2, logg2), `v_orb` =
T × 2 orbital radial velocities (km/s), `sim` = `simulate` output (positions
and the IPD centroid). Returns (; rv, σ, stats, kept, published).

Options:
- `fates`: the output of [`rvs_fates`](@ref). Each drawn transit then gets a fate:
  *deblended* (the secondary's light is modelled out, w₂ = 0), *removed* (the
  transit is dropped) or *blended* (the secondary stays in the spectrum). Without
  it the older hard rule applies: the secondary is dropped beyond
  `inst.resolved_rho`. `kept` are the surviving transit indices and `published`
  is whether at least `n_min` survive.
- `eta_ref = :agis` puts the wavelength zero point on the smooth 5p track fitted
  to the IPD centroids. `:nss` uses the photocentre track including its orbit,
  the reference DPAC uses for the ~1.46 M stars with `astrometric_motion_corrected`
  (DR4 `ccd_status` bit 38).
- `vbroad = (vb₁, vb₂)`: rotational broadening of the components (km/s).
"""
function rvs_source(lib::RVSLibrary, inst::RVSInstrument, optics::SeparablePSF, tr::Transits, sim, phot, pars;
                    v_orb::AbstractMatrix, beta_m, n_epochs::Integer, sigma0::Real, seed::Integer = 0,
                    sigma0_is_total::Bool = false, fates = nothing, eta_ref::Symbol = :agis,
                    vbroad = (0.0, 0.0), n_min::Integer = 2)
    rng = keyed_rng(seed, :rvs)
    T = length(tr)
    idx = sort(randperm(rng, T)[1:min(n_epochs, T)])
    # per-transit fates: 0 = blended (or no neighbour), 1 = deblended, 2 = removed
    fate = zeros(Int, T)
    if fates !== nothing
        for t in idx
            u = rand(rng)
            fate[t] = u < fates.p_deblended[t] ? 1 : u < fates.p_deblended[t] + fates.p_removed[t] ? 2 : 0
        end
        idx = filter(t -> fate[t] != 2, idx)
    end
    kept = copy(idx)
    published = length(kept) >= n_min
    if isempty(idx)
        return (; rv = Float64[], σ = Float64[], stats = rv_statistics(Float64[], Float64[]), kept, published)
    end
    tab = psf_table(optics)
    g1 = grvs_from_g_rp(phot.primary.G, phot.primary.RP)
    g2 = grvs_from_g_rp(phot.secondary.G, phot.secondary.RP)
    N1 = inst.t_exp * 10^(-0.4 * (g1 - ZP_GRVS))
    N2 = inst.t_exp * 10^(-0.4 * (g2 - ZP_GRVS))
    h = inst.ac_halfwidth
    clampT(T) = clamp(T, lib.teffs[1], lib.teffs[end])     # MIST companions can be cooler/hotter than the grid
    s1 = broaden(lib, library_spectrum(lib, clampT(pars.teff1), pars.logg1), vbroad[1])
    s2 = broaden(lib, library_spectrum(lib, clampT(pars.teff2), pars.logg2), vbroad[2])
    # The wavelength scale uses the source's field angle predicted by the astrometric
    # solution (a smooth 5p track), not the noisy per-transit IPD centroid; in the
    # NSS-corrected mode, the photocentre track including its orbit.
    eta_ref in (:agis, :nss) || throw(ArgumentError("eta_ref must be :agis or :nss"))
    cref = eta_ref === :nss ? sim.photocentre : sim.centroid .- residuals5(tr, sim.centroid)
    v = zeros(length(idx), 2); w = zeros(length(idx), 2)
    for (k, t) in enumerate(idx)
        ral, rac = sim.r_al[t], sim.r_ac[t]
        x1, x2 = -beta_m * ral, (1 - beta_m) * ral
        c = cref[t]
        v[k, 1] = v_orb[t, 1] + RV_PER_MAS * (x1 - c)
        v[k, 2] = v_orb[t, 2] + RV_PER_MAS * (x2 - c)
        # AC window centre: the primary, or the on-board detection (sim.win_ac)
        yc = hasproperty(sim, :win_ac) ? sim.win_ac[t] : 0.0
        w[k, 1] = N1 * ac_enclosed(tab, -h + yc, h + yc)
        drop2 = fates === nothing ? hypot(ral, rac) > inst.resolved_rho : fate[t] == 1
        w[k, 2] = drop2 ? 0.0 : N2 * ac_enclosed(tab, -h - rac + yc, h - rac + yc)
    end
    rv, σp = rvs_epochs(lib, inst, [s1, s2], v, w, rng; template = s1)
    # sigma0_is_total: `sigma0` is the empirical total per-epoch scatter of single
    # stars at this G_RVS; the synthetic photon noise is already in `rv`, so only
    # the remainder is added (no double counting for hot, line-poor stars).
    σmed = sort(σp)[(length(σp)+1)÷2]
    s0 = sigma0_is_total ? sqrt(max(sigma0^2 - σmed^2, 0.0)) : sigma0
    rv .+= s0 .* randn(rng, length(rv))
    σ = sqrt.(σp .^ 2 .+ s0^2)
    return (; rv, σ, stats = rv_statistics(rv, σ), kept, published)
end

"""Radial velocities (km/s) of both components from ORB6 Campbell elements, a″ and ϖ (mas)."""
function orbit_rv(t_yr, P_yr, a_arcsec, e, inc_deg, om_deg, T_yr, parallax_mas, q)
    a_au = a_arcsec / (parallax_mas / 1e3)
    K = 2π * a_au * 4.740470 / P_yr * sind(inc_deg) / sqrt(1 - e^2)      # km/s, relative orbit
    M = 2π * mod((t_yr - T_yr) / P_yr, 1.0)
    E = kepler_E(M, e)
    ν = 2atan(sqrt(1 + e) * sin(E / 2), sqrt(1 - e) * cos(E / 2))
    vrel = K * (cos(ν + deg2rad(om_deg)) + e * cosd(om_deg))
    return -q / (1 + q) * vrel, 1 / (1 + q) * vrel
end

# On rung-2 optics the RVS layer keeps the separable stand-in: it uses only the AC enclosed fraction in
# the RVS window, and the RVS spectrograph has its own optics that the AF wavefront does not describe.
rvs_source(lib::RVSLibrary, inst::RVSInstrument, o::WFEOptics, args...; kw...) = rvs_source(lib, inst, o.sm, args...; kw...)

const RVS_AC_LAMBDA = (0.849, 0.858, 0.867)      # µm: the RVS band (846–870 nm), equal photon weights

"""
    rvs_ac_cum(o::WFEOptics; fov = 1, extra = WFE()) -> UniformInterp

AC light profile of a point source in an RVS window on rung-2 optics: the 2-D wavefront PSF of field of view `fov`
(central AF strip and row, plus `extra`, e.g. this transit's time term) at the RVS wavelengths (`RVS_AC_LAMBDA`),
with the optics' AC core and wing blur and the scattered halo, summed along scan (the RVS disperses along scan, so the
AC profile is the monochromatic one at each wavelength). Returns the cumulative AC fraction as a function of AC
offset (mas): the light of a component at AC offset `c` inside a window from `lo` to `hi` (mas, window frame) is
`cum(hi - c) - cum(lo - c)`. This replaces the separable stand-in (`psf_table(o).ac_cum`) of the RVS layer; the
RVS instrument's own optics (grating, prisms) are not modelled, the telescope wavefront is.
"""
function rvs_ac_cum(o::WFEOptics; fov::Integer = 1, extra::WFE = WFE())
    lam = collect(RVS_AC_LAMBDA); w = fill(1.0 / length(lam), length(lam))
    hy = 12.0
    p = psf2d(o; fov, ccd = (N_AF + 1) ÷ 2, row = (o.n_rows + 1) ÷ 2, weights = (lam, w), extra, ac_box = hy,
              half_al = 2400.0, half_ac = 7200.0, hx = 8.0, hy)
    prof = vec(sum(p.v; dims = 1)) .* (p.hx / PIX_AL) ./ hy          # light per mas of AC offset
    cum = cumsum(prof) .* hy
    return UniformInterp(p.y0 + hy / 2, p.hy, cum; left = 0.0, right = cum[end])   # cum[j]: light below y_j + hy/2
end
