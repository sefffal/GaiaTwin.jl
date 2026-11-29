# Optics, rung 2.
#
# Fraunhofer diffraction of the 1.45 × 0.50 m rectangular pupil with a low-order
# wavefront error (WFE) in Legendre modes on the rectangle, summed over the
# wavelengths of ONE component's SED, then smeared by the detector (Gaussian
# MTF/charge diffusion, AC motion top-hat, pixel box). The PSF is 2-D and in
# general not separable (cross modes), asymmetric (odd modes), chromatic (the
# WFE is in nm, so its phase scales as 1/λ), and differs between the two fields
# of view and from CCD to CCD (focal-plane defocus map).
#
# Every scene component is imaged with its own table and the images are summed
# (linear optics); no "blend colour" is ever applied to the truth image. The IPD
# fits a separate template (see ipd/template.jl).

"""
    WFE(; defocus_al, defocus_ac, coma_al, coma_ac, astig, cross_al, cross_ac)

Wavefront error in nm rms per mode. With x (AL) and y (AC) the pupil coordinates
scaled to [−1, 1] and Lₙ the orthonormal Legendre polynomials:
`defocus_al` L₂(x), `defocus_ac` L₂(y), `coma_al` L₃(x), `coma_ac` L₃(y),
`astig` L₁(x)L₁(y), `cross_al` L₂(x)L₁(y), `cross_ac` L₁(x)L₂(y).
The odd-in-x modes (`coma_al`, `astig`, `cross_ac`) make the AL profile
asymmetric; the three cross modes make the PSF non-separable.
"""
Base.@kwdef struct WFE
    defocus_al::Float64 = 0.0
    defocus_ac::Float64 = 0.0
    coma_al::Float64 = 0.0
    coma_ac::Float64 = 0.0
    astig::Float64 = 0.0
    cross_al::Float64 = 0.0
    cross_ac::Float64 = 0.0
end

Base.:+(a::WFE, b::WFE) = WFE(ntuple(i -> getfield(a, i) + getfield(b, i), 7)...)
Base.:*(s::Real, a::WFE) = WFE(ntuple(i -> s * getfield(a, i), 7)...)
"""The same wavefront seen through the other telescope: the AL-odd modes change sign."""
mirror_al(a::WFE) = WFE(a.defocus_al, a.defocus_ac, -a.coma_al, a.coma_ac, -a.astig, a.cross_al, -a.cross_ac)

_L1(x) = sqrt(3.0) * x
_L2(x) = sqrt(5.0) * (3x^2 - 1) / 2
_L3(x) = sqrt(7.0) * (5x^3 - 3x) / 2
wfe_nm(w::WFE, x, y) = w.defocus_al * _L2(x) + w.defocus_ac * _L2(y) + w.coma_al * _L3(x) + w.coma_ac * _L3(y) +
                       w.astig * _L1(x) * _L1(y) + w.cross_al * _L2(x) * _L1(y) + w.cross_ac * _L1(x) * _L2(y)

"""
    WFEOptics(; wfe, wfe_fov2 = mirror_al(wfe), ccd_defocus, sigma_al, sigma_ac, ac_rate)

Rung-2 optics.
- `wfe`, `wfe_fov2`: the wavefront of each field of view (default: FoV 2 has the
  AL-odd modes of FoV 1 with opposite sign, the published sidelobe behaviour).
- `ccd_defocus`, `row_defocus` (nm rms), `ccd_coma`, `row_coma` (fractions), `n_rows`: the linear field
  dependence of the AL defocus and coma over the nine AF strips and `n_rows` CCD-row classes (see `wfe_at`):
  the focal-plane map of image width and asymmetry. A transit crosses one row.
- `sigma_al`, `sigma_ac` (mas): Gaussian smearing left to the detector (charge
  diffusion, TDI and attitude jitter).
- `sm`: the separable optics used by the layers not yet ported to the 2-D PSF (sky-mapper
  detection, XP, RVS). `template`: the IPD's `DPACTemplate` (default if `nothing`).
- `sm_mode = :wfe` images the sky mapper with the 2-D PSF at `sm_wfe_scale` × the AF wavefront of the
  transit's field of view (each field of view has its own SM strip), 2 × 2-binned samples.
- `ac_wing_frac`, `ac_wing_sigma`: a second AC Gaussian holding that fraction of the light, for an AC
  profile with a sharp core and extended wings (DR3 needs both: see scripts/rung2/just_resolved.jl).
- `time_defocus` (nm): the image widens between decontaminations (FWHM +3-5 %, Rowell+2021 Fig. 9); an AL
  defocus grows linearly from 0 after each reset to this value (15 nm gives +3.5 %). See [`time_wfe`](@ref).
- `halo`: fraction of the light in a scattered halo, a Lorentzian of half-widths 300 mas (AL) and 870 mas (AC)
  (the far PSF; the diffraction cross of the rectangular pupil is already in the model).
- `table_half`: half-extent of the AF image tables. Beyond it a neighbour contributes no light; raise it (for
  example to (10000, 10000)) for neighbours at several arcseconds.
- `ac_rate` (mas): full width of the AC top-hat from the across-scan motion during
  one ungated CCD exposure at its largest (≈ 765 mas: 173 mas/s × 4.42 s). The per-transit
  value is `ac_rate·|sin φ|` times the gate's exposure fraction, so gated bright stars are sharp.
"""
Base.@kwdef struct WFEOptics <: AbstractOptics
    wfe::WFE = WFE()
    wfe_fov2::WFE = mirror_al(wfe)
    ccd_defocus::Float64 = 0.0
    ccd_coma::Float64 = 0.0
    row_defocus::Float64 = 0.0
    row_coma::Float64 = 0.0
    n_rows::Int = 1
    sigma_al::Float64 = 25.0
    sigma_ac::Float64 = 80.0
    ac_wing_frac::Float64 = 0.0     # fraction of the light in a second, broader AC Gaussian
    ac_wing_sigma::Float64 = 0.0    # its width (mas)
    ac_rate::Float64 = 0.0
    sm::SeparablePSF = SeparablePSF(sigma_al = 47.0, sigma_ac = 290.0)   # stand-in for layers not yet on the 2-D PSF (sky mapper, XP, RVS)
    template::Any = nothing                                                # DPACTemplate used by the IPD (nothing = default)
    sm_mode::Symbol = :separable   # sky-mapper image: :separable (the stand-in `sm`) or :wfe (2-D PSF, own wavefront)
    sm_wfe_scale::Float64 = 1.26   # SM wavefront error relative to AF (63 nm against 50 nm; de Bruijne+2015)
    time_defocus::Float64 = 0.0    # AL defocus (nm) reached at the end of a contamination interval (see time_wfe)
    halo::Float64 = 0.0            # fraction of the light in a broad scattered halo (Lorentzian, 300 x 870 mas)
    effects::Any = nothing         # CCDEffects applied by the IPD (nothing = a linear detector)
    table_half::NTuple{2,Float64} = (1800.0, 3600.0)   # half-extent of the AF image tables (AL, AC; mas)
end

"""
The wavefront at field of view `fov` (1 or 2), AF strip `ccd` (1…`n_ccd`) and CCD row class `row`
(1…`o.n_rows`), plus an extra term. With u, v ∈ [−1, 1] the strip and row coordinates in the focal plane,
the AL defocus is `ccd_defocus·u + row_defocus·v` (nm) and the AL coma is multiplied by
`1 + ccd_coma·u + row_coma·v`: a linear field dependence of the two modes that set the AL width and asymmetry.
"""
function wfe_at(o::WFEOptics, fov::Integer, ccd::Integer; n_ccd::Integer = N_AF, row::Integer = 1, extra::WFE = WFE())
    base = fov == 1 ? o.wfe : o.wfe_fov2
    u = n_ccd > 1 ? 2 * (ccd - 1) / (n_ccd - 1) - 1 : 0.0
    v = o.n_rows > 1 ? 2 * (row - 1) / (o.n_rows - 1) - 1 : 0.0
    c = 1 + o.ccd_coma * u + o.row_coma * v
    return WFE(base.defocus_al + o.ccd_defocus * u + o.row_defocus * v, base.defocus_ac, base.coma_al * c, base.coma_ac,
               base.astig, base.cross_al, base.cross_ac) + extra
end

"""
    PSF2D

Pixel-integrated 2-D PSF of one component: `p(dx, dy)` is the fraction of its flux
in a sample centred `dx` (AL), `dy` (AC) mas from the source. `dal`, `dac` are the
derivatives with respect to the sample offset.
"""
struct PSF2D
    x0::Float64
    hx::Float64
    y0::Float64
    hy::Float64
    v::Matrix{Float32}
end

@inline function _bilin(m::Matrix{Float32}, p::PSF2D, dx, dy)
    nx, ny = size(m)
    u = (dx - p.x0) / p.hx; w = (dy - p.y0) / p.hy
    (u < 0 || w < 0 || u > nx - 1 || w > ny - 1) && return 0.0
    i = min(floor(Int, u), nx - 2); j = min(floor(Int, w), ny - 2)
    s = u - i; t = w - j
    @inbounds return (1 - s) * ((1 - t) * m[i+1, j+1] + t * m[i+1, j+2]) + s * ((1 - t) * m[i+2, j+1] + t * m[i+2, j+2])
end
@inline (p::PSF2D)(dx, dy) = _bilin(p.v, p, dx, dy)
# Central differences of the interpolant over one grid step: identical to interpolating the nodal
# central differences (both operations are linear and commute), without storing two more tables.
@inline dal(p::PSF2D, dx, dy) = (_bilin(p.v, p, dx + p.hx, dy) - _bilin(p.v, p, dx - p.hx, dy)) / (2 * p.hx)
@inline dac(p::PSF2D, dx, dy) = (_bilin(p.v, p, dx, dy + p.hy) - _bilin(p.v, p, dx, dy - p.hy)) / (2 * p.hy)

"""
    sed_weights(teff; logg = 4.5, source = :auto) -> (lam_um, weights)

Photon weights of one component through the G band, on a wavelength grid (µm), normalised to 1.
- `:phoenix`: PHOENIX-ACES spectrum at (`teff`, `logg`) × the EDR3 G passband
  (Riello+2021), in 30 nm bins over 0.33–1.05 µm. Needs the coarse SED table written by
  `scripts/spectral/fetch_phoenix_sed.py` (`GAIATWIN_SPECLIB`) and the passband files
  (`GAIATWIN_PASSBANDS`).
- `:blackbody`: a blackbody through the rung-1 Gaussian throughput on 13 wavelengths.
- `:auto`: `:phoenix` when its files are present, else `:blackbody`.
"""
function sed_weights(teff::Real; logg::Real = 4.5, source::Symbol = :auto, a0::Real = 0.0)
    lib = source === :blackbody ? nothing : sed_library()
    if lib === nothing
        source === :phoenix && error("PHOENIX SED table or passbands not found")
        w = [RUNG1_WLAM[i] / (RUNG1_LAM[i]^4 * expm1(14387.77 / (RUNG1_LAM[i] * teff))) * 10^(-0.4 * a0 * extinction_curve(RUNG1_LAM[i])) for i in eachindex(RUNG1_LAM)]
        return RUNG1_LAM, w ./ sum(w)
    end
    return lib.lam, _band_weights(lib, lib.pass_g, teff, logg, a0)
end

"""
    nu_eff(teff; logg = 4.5)

Effective wavenumber (µm⁻¹): the photon-weighted mean 1/λ over the BP and RP bands (the
DPAC definition, Lindegren+2021 §2.3), or over the G-like weights without the SED library.
"""
function nu_eff(teff::Real; logg::Real = 4.5, a0::Real = 0.0)
    lib = sed_library()
    if lib === nothing
        lam, w = sed_weights(teff; source = :blackbody, a0)
        return sum(w ./ lam)
    end
    w = _band_weights(lib, lib.pass_bp .+ lib.pass_rp, teff, logg, a0)
    return sum(w ./ lib.lam)
end

"""Ratio of a component's BP+RP photon rate to its G photon rate (1 without the SED library)."""
function xp_over_g(teff::Real; logg::Real = 4.5, a0::Real = 0.0)
    lib = sed_library()
    lib === nothing && return 1.0
    return _band_rate(lib, lib.pass_bp .+ lib.pass_rp, teff, logg, a0) / _band_rate(lib, lib.pass_g, teff, logg, a0)
end

"""
    blend_nu_eff(teff, logg, f)

ν_eff of an unresolved pair as DPAC measures it: the BP+RP photon-weighted mean of the
components' ν_eff, for G flux ratio `f` (secondary / primary).
"""
function blend_nu_eff(teff, logg, f::Real; a0::Real = 0.0)
    x1 = xp_over_g(teff[1]; logg = logg[1], a0); x2 = f * xp_over_g(teff[2]; logg = logg[2], a0)
    return (x1 * nu_eff(teff[1]; logg = logg[1], a0) + x2 * nu_eff(teff[2]; logg = logg[2], a0)) / (x1 + x2)
end

"""The temperature of the single star (at `logg`) whose ν_eff is `nu` (clamped to 2800–10000 K)."""
function teff_of_nu(nu::Real; logg::Real = 4.5)
    lo, hi = 2800.0, 10000.0
    nu <= nu_eff(lo; logg) && return lo
    nu >= nu_eff(hi; logg) && return hi
    for _ in 1:40
        mid = (lo + hi) / 2
        nu_eff(mid; logg) < nu ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

"""
    extinction_curve(lam_um)

A(λ)/A_V of Cardelli, Clayton & Mathis (1989) with R_V = 3.1, for 0.3–1.1 µm.
"""
function extinction_curve(lam_um::Real; rv::Real = 3.1)
    x = 1 / lam_um
    if x < 1.1
        a = 0.574 * x^1.61; b = -0.527 * x^1.61
    else
        y = x - 1.82
        a = 1 + 0.17699y - 0.50447y^2 - 0.02427y^3 + 0.72085y^4 + 0.01979y^5 - 0.77530y^6 + 0.32999y^7
        b = 1.41338y + 2.28305y^2 + 1.07233y^3 - 5.38434y^4 - 0.62251y^5 + 5.30260y^6 - 2.09002y^7
    end
    return a + b / rv
end
a0_grid(a0) = round(max(a0, 0.0) / 0.1) * 0.1          # extinction steps of 0.1 mag for the table cache

struct SEDLibrary
    lam::Vector{Float64}            # µm, coarse bin centres
    fine::Vector{Float64}           # µm, SED bin centres
    bin::Vector{Int}                # coarse bin of every SED bin (0 = outside)
    teff::Vector{Float64}
    logg::Vector{Float64}
    flux::Matrix{Float64}           # n_spec × n_fine, F_λ
    pass_g::Vector{Float64}         # passbands on the SED bins
    pass_bp::Vector{Float64}
    pass_rp::Vector{Float64}
end

const _SEDLIB = Ref{Any}(missing)

function sed_library()
    _SEDLIB[] === missing || return _SEDLIB[]
    sed = joinpath(speclib_dir(), "phoenix_sed_5nm.tsv")
    pdir = passband_dir()
    if !(isfile(sed) && all(isfile(joinpath(pdir, "GAIA3.$b.dat")) for b in ("G", "Gbp", "Grp")))
        # Falling back changes the image width and asymmetry (a 2026-11-15 fir run did this silently and its
        # scores were not comparable). Say so, or stop when the caller requires the real spectra.
        get(ENV, "GAIATWIN_REQUIRE_SED", "0") == "1" &&
            error("GAIATWIN_REQUIRE_SED=1 but the PHOENIX SED table ($sed) or the passbands in $pdir were not found")
        @warn "GaiaTwin: PHOENIX SED table or EDR3 passbands not found; star colours fall back to the BLACKBODY placeholder. Set GAIATWIN_SPECLIB and GAIATWIN_PASSBANDS (GAIATWIN_REQUIRE_SED=1 makes this an error)." sed pdir
        return _SEDLIB[] = nothing
    end
    L = readlines(sed)
    fine = parse.(Float64, split(L[1], '\t')[3:end]) ./ 1e3         # header: teff, logg, λ (nm) …
    rows = [parse.(Float64, split(l, '\t')) for l in L[2:end]]
    flux = permutedims(reduce(hcat, [r[3:end] for r in rows]))
    pass(b) = begin
        t = [parse.(Float64, split(l)) for l in readlines(joinpath(pdir, "GAIA3.$b.dat")) if !isempty(strip(l))]
        x = [r[1] / 1e4 for r in t]; y = [r[2] for r in t]
        [(λ < x[1] || λ > x[end]) ? 0.0 : _interp_sorted([λ], x, y)[1] for λ in fine]
    end
    edges = collect(0.33:0.03:1.05)
    lam = (edges[1:end-1] .+ edges[2:end]) ./ 2
    bin = [(λ < edges[1] || λ >= edges[end]) ? 0 : searchsortedlast(edges, λ) for λ in fine]
    return _SEDLIB[] = SEDLibrary(lam, fine, bin, [r[1] for r in rows], [r[2] for r in rows], flux, pass("G"), pass("Gbp"), pass("Grp"))
end

# photon rate Σ F_λ·λ·T(λ) of the library spectrum (each spectrum normalised to unit Σ F_λ), same interpolation as below
function _band_rate(lib::SEDLibrary, pass, teff, logg, a0 = 0.0)
    gs = unique(lib.logg); g = gs[argmin(abs.(gs .- logg))]
    idx = sort(findall(==(g), lib.logg); by = i -> lib.teff[i])
    ts = lib.teff[idx]
    t = clamp(teff, ts[1], ts[end])
    k = clamp(searchsortedlast(ts, t), 1, length(ts) - 1)
    u = (t - ts[k]) / (ts[k+1] - ts[k])
    r = 0.0
    for q in eachindex(lib.fine)
        f = (1 - u) * lib.flux[idx[k], q] / sum(@view lib.flux[idx[k], :]) + u * lib.flux[idx[k+1], q] / sum(@view lib.flux[idx[k+1], :])
        a0 > 0 && (f *= 10^(-0.4 * a0 * extinction_curve(lib.fine[q])))
        r += f * lib.fine[q] * pass[q]
    end
    return r
end

# photon weights F_λ·λ·T(λ) of the library spectrum nearest in log g and interpolated in Teff, in the coarse bins
function _band_weights(lib::SEDLibrary, pass, teff, logg, a0 = 0.0)
    gs = unique(lib.logg); g = gs[argmin(abs.(gs .- logg))]
    idx = sort(findall(==(g), lib.logg); by = i -> lib.teff[i])
    ts = lib.teff[idx]
    t = clamp(teff, ts[1], ts[end])
    k = clamp(searchsortedlast(ts, t), 1, length(ts) - 1)
    u = (t - ts[k]) / (ts[k+1] - ts[k])
    w = zeros(length(lib.lam))
    for q in eachindex(lib.fine)
        b = lib.bin[q]; b == 0 && continue
        f = (1 - u) * lib.flux[idx[k], q] / sum(@view lib.flux[idx[k], :]) + u * lib.flux[idx[k+1], q] / sum(@view lib.flux[idx[k+1], :])
        a0 > 0 && (f *= 10^(-0.4 * a0 * extinction_curve(lib.fine[q])))
        w[b] += f * lib.fine[q] * pass[q]
    end
    return w ./ sum(w)
end

# 1-D "same" convolution of every line of `a` along dimension `dim` with a unit-sum kernel.
function _conv_dim(a::Matrix{Float64}, k::Vector{Float64}, dim::Int)
    length(k) == 1 && return a
    out = zeros(size(a)); h = (length(k) - 1) ÷ 2
    n = size(a, dim)
    if dim == 1
        @inbounds for j in axes(a, 2), q in eachindex(k), i in max(1, 1 + h - q + 1):min(n, n + h - q + 1)
            out[i, j] += k[q] * a[i-h+q-1, j]
        end
    else
        @inbounds for q in eachindex(k), j in max(1, 1 + h - q + 1):min(n, n + h - q + 1), i in axes(a, 1)
            out[i, j] += k[q] * a[i, j-h+q-1]
        end
    end
    return out
end
function _gauss_kernel(σ, h)
    σ > 0 || return [1.0]
    n = ceil(Int, 4σ / h); k = [exp(-0.5 * (i * h / σ)^2) for i in -n:n]
    return k ./ sum(k)
end
function _box_kernel(w, h)
    w > h || return [1.0]                          # narrower than one grid step: no smoothing
    # box of full width w sampled at step h, with fractional end weights; odd length
    n = floor(Int, (w / h - 1) / 2); r = (w / h - (2n + 1)) / 2
    k = vcat(r, ones(2n + 1), r)
    return k ./ sum(k)
end

const _PSF2D_CACHE = Dict{Any,PSF2D}()
const _PSF2D_LOCK = ReentrantLock()
const _PSF2D_ORDER = Any[]                      # keys in order of insertion (for eviction)
const PSF2D_EVICTIONS = Ref(0)                  # tables evicted so far; a run that keeps evicting is thrashing

"""Drop the oldest quarter of the table cache (it used to be emptied completely, which made a run whose tables did
not fit rebuild them forever without saying so). Warns the first time and then every 20th time."""
function _psf2d_evict!()
    n = max(1, length(_PSF2D_ORDER) ÷ 4)
    for k in 1:n; delete!(_PSF2D_CACHE, _PSF2D_ORDER[k]); end
    deleteat!(_PSF2D_ORDER, 1:n)
    PSF2D_EVICTIONS[] += n
    c = PSF2D_EVICTIONS[] ÷ n
    (c == 1 || c % 20 == 0) && @warn "GaiaTwin image-table cache is full: evicting the oldest tables. If this repeats, the run is rebuilding tables it needs (raise PSF2D_MAX or split the work)." limit = PSF2D_MAX[] evicted_so_far = PSF2D_EVICTIONS[]
    return nothing
end
# Memory bound. One table is 901 × 601 single-precision values ≈ 2.2 MB, and a pair needs
# 2 fields of view × 9 CCDs × (2 components + template) of them. Component temperatures are
# therefore put on a grid, so stars share tables, and the cache is emptied when it reaches
# PSF2D_MAX tables (≈ 5.5 GB). Without both, per-star temperatures grow the cache by ~0.7 GB per star.
const TEFF_STEP = 200.0
const PSF2D_MAX = Ref(2500)
teff_grid(teff) = clamp(round(teff / TEFF_STEP) * TEFF_STEP, 2800.0, 10000.0)
logg_grid(logg) = logg < 3.5 ? 2.5 : 4.5

"""
    psf2d(optics::WFEOptics; fov = 1, ccd = 5, teff = 5800, weights = nothing, extra = WFE(),
          al_pix = PIX_AL, ac_box = PIX_AC, ac_smear = 0.0, bf = 0.0)

The pixel-integrated PSF table of one component. `weights` overrides the SED
weights on `RUNG1_LAM`. `extra` is added to the wavefront (time terms, experiments).
`ac_box` is the AC extent of one sample: a pixel (2-D windows) or the binned window
height (1-D windows). `ac_smear` is the AC top-hat full width for this transit.
`bf` widens the Gaussian smearing in quadrature by `bf` mas (brighter-fatter, set by
the detector layer). `teff` and `logg` are put on a grid (`TEFF_STEP`, log g 2.5 or 4.5) so that
stars share tables; the cache is bounded by `PSF2D_MAX`.
"""
function psf2d(o::WFEOptics; fov::Integer = 1, ccd::Integer = 5, row::Integer = 1, teff::Real = 5800.0, logg::Real = 4.5, a0::Real = 0.0, weights = nothing,
               extra::WFE = WFE(), al_pix = PIX_AL, ac_box = PIX_AC, ac_smear::Real = 0.0, bf::Real = 0.0,
               half_al = 1800.0, half_ac = 3600.0, hx = 4.0, hy = 12.0)
    w = wfe_at(o, fov, ccd; row, extra)
    tq, gq, aq = teff_grid(teff), logg_grid(logg), a0_grid(a0)
    sedkey = weights === nothing ? (tq, gq, aq) : weights
    key = (w, o.sigma_al, o.sigma_ac, o.ac_wing_frac, o.ac_wing_sigma, o.halo, sedkey, Float64(al_pix), Float64(ac_box), round(ac_smear; digits = 2),
           round(bf; digits = 3), half_al, half_ac, hx, hy)
    t = lock(() -> get(_PSF2D_CACHE, key, nothing), _PSF2D_LOCK)
    t === nothing || return t
    # built outside the lock, so threads that need other tables are not held up (two threads may build the same
    # table once; the first one stored is kept)
    lam, wl = weights === nothing ? sed_weights(tq; logg = gq, a0 = aq) : (weights isa Tuple ? weights : (RUNG1_LAM, collect(Float64, weights)))
    tb = _build_psf2d(w, lam, wl, hypot(o.sigma_al, bf), hypot(o.sigma_ac, bf), al_pix, ac_box, ac_smear,
                      half_al, half_ac, hx, hy; wing = (o.ac_wing_frac, o.ac_wing_sigma), halo = o.halo)
    lock(_PSF2D_LOCK) do
        haskey(_PSF2D_CACHE, key) && return _PSF2D_CACHE[key]
        length(_PSF2D_CACHE) >= PSF2D_MAX[] && _psf2d_evict!()
        push!(_PSF2D_ORDER, key)
        _PSF2D_CACHE[key] = tb
    end
end

function _build_psf2d(w::WFE, lam, wl, σal, σac, al_pix, ac_box, ac_smear, half_al, half_ac, hx, hy; wing = (0.0, 0.0), halo = 0.0)
    xs = collect(-half_al:hx:half_al); ys = collect(-half_ac:hy:half_ac)
    # pupil samples: the alias period λ_min·N/D must exceed the table (λ_min = 0.345 µm), with a floor of 96 × 64
    NX = max(96, 16 * ceil(Int, 2half_al / (0.345e-6 / D_AL * MAS_PER_RAD) / 16))
    NY = max(64, 16 * ceil(Int, 2half_ac / (0.345e-6 / D_AC * MAS_PER_RAD) / 16))
    px = [((i - 0.5) / NX * 2 - 1) for i in 1:NX]; py = [((j - 0.5) / NY * 2 - 1) for j in 1:NY]
    I = zeros(length(xs), length(ys))
    φ = [wfe_nm(w, x, y) for x in px, y in py]        # nm
    for (wt, λ) in zip(wl, lam)
        wt > 0 || continue
        P = cis.(2π .* φ ./ (λ * 1e3))
        kx = 2π * (D_AL / 2) / (λ * 1e-6) / MAS_PER_RAD   # phase per mas per unit pupil coordinate
        ky = 2π * (D_AC / 2) / (λ * 1e-6) / MAS_PER_RAD
        Ax = [cis(-kx * u * x) for u in xs, x in px]
        Ay = [cis(-ky * v * y) for y in py, v in ys]
        E = Ax * P * Ay
        # normalisation: ∫|E|² dΩ = λ² ∫|P|² dA  ⇒ per mas², with the Riemann weights of the pupil sum
        nrm = (D_AL / NX * D_AC / NY)^2 / ((λ * 1e-6)^2 * D_AL * D_AC) / MAS_PER_RAD^2
        @. I += wt * nrm * abs2(E)
    end
    I = _conv_dim(I, _gauss_kernel(σal, hx), 1)
    if halo > 0                                      # scattered halo: separable Lorentzian, unit integral
        for (j, y) in enumerate(ys), (i, x) in enumerate(xs)
            I[i, j] = (1 - halo) * I[i, j] + halo / (π * HALO_X0_AL * (1 + (x / HALO_X0_AL)^2)) / (π * HALO_X0_AC * (1 + (y / HALO_X0_AC)^2))
        end
    end
    if wing[1] > 0 && wing[2] > 0                    # AC core + wing: a mixture of two Gaussians
        I = (1 - wing[1]) .* _conv_dim(I, _gauss_kernel(σac, hy), 2) .+ wing[1] .* _conv_dim(I, _gauss_kernel(wing[2], hy), 2)
    else
        I = _conv_dim(I, _gauss_kernel(σac, hy), 2)
    end
    I = _conv_dim(I, _box_kernel(ac_smear, hy), 2)
    I = _conv_dim(I, _box_kernel(al_pix, hx), 1)
    I = _conv_dim(I, _box_kernel(ac_box, hy), 2)
    I .*= al_pix * ac_box
    return PSF2D(xs[1], hx, ys[1], hy, Float32.(I))
end

"""AL line-spread function of a table: the PSF summed over AC, on the table's AL grid (per pixel)."""
function lsf_al(p::PSF2D; ac_box = PIX_AC)
    x = [p.x0 + (i - 1) * p.hx for i in axes(p.v, 1)]
    return x, vec(sum(p.v; dims = 2)) .* (p.hy / ac_box)
end

"""FWHM (mas), centroid (mas) and skewness of the AL line-spread function."""
function lsf_moments(p::PSF2D; ac_box = PIX_AC)
    x, l = lsf_al(p; ac_box)
    pk = maximum(l); i0 = argmax(l)
    il = i0; while il > 1 && l[il] > pk / 2; il -= 1; end
    ir = i0; while ir < length(l) && l[ir] > pk / 2; ir += 1; end
    xl = x[il] + (pk / 2 - l[il]) / (l[il+1] - l[il]) * p.hx
    xr = x[ir-1] + (pk / 2 - l[ir-1]) / (l[ir] - l[ir-1]) * p.hx
    core = abs.(x) .<= 400
    s = sum(l[core]); μ = sum(x[core] .* l[core]) / s
    σ2 = sum((x[core] .- μ) .^ 2 .* l[core]) / s
    sk = sum((x[core] .- μ) .^ 3 .* l[core]) / s / σ2^1.5
    return (; fwhm = xr - xl, centroid = μ, skew = sk, total = sum(l) * p.hx / PIX_AL, peak_x = x[i0])
end

"""`"phoenix"` or `"blackbody"`: where the component spectra come from in this session (see [`sed_weights`](@ref))."""
sed_source() = sed_library() === nothing ? "blackbody" : "phoenix"

# Decontaminations and refocus events that reset the image width (Rowell+2021 Table 6): 2014-09-23,
# 2014-10-24 (refocus FFoV), 2015-06-03, 2015-08-03 (refocus PFoV), 2016-08-22. Julian dates.
const WIDTH_RESET_JD = [2456923.5, 2456954.5, 2457176.5, 2457237.5, 2457622.5]
const WIDTH_NOMINAL_INTERVAL = 450.0     # days: growth time-scale after the last reset

"""
    time_wfe(o, jd; levels = 3) -> WFE

The time-dependent part of the wavefront at Julian date `jd`: an AL defocus that grows linearly from 0 at the
last reset to `o.time_defocus` at the next one (after the last listed reset, over 450 d), in `levels` steps so
that the PSF tables are shared between transits.
"""
function time_wfe(o::WFEOptics, jd::Real; levels::Integer = 3)
    o.time_defocus == 0 && return WFE()
    k = searchsortedlast(WIDTH_RESET_JD, jd)
    t0 = k == 0 ? WIDTH_RESET_JD[1] - WIDTH_NOMINAL_INTERVAL : WIDTH_RESET_JD[k]
    t1 = k < length(WIDTH_RESET_JD) ? WIDTH_RESET_JD[k+1] : t0 + WIDTH_NOMINAL_INTERVAL
    ph = clamp((jd - t0) / (t1 - t0), 0.0, 1.0)
    return WFE(defocus_al = o.time_defocus * round(ph * levels) / levels)
end

"""
    chromatic_coeff(o; fov, ccd, row = 1, logg = 4.5) -> dη/dν_eff (mas per µm⁻¹)

How far the fitted AL position of a single star moves per unit of effective wavenumber when it is fitted with
the default-colour template (ν_eff = 1.43): the coefficient AGIS uses for the pseudocolour of six-parameter
sources. Noise-free, from the AL line-spread functions (maximum-likelihood position), between 4500 and 6500 K.
"""
function chromatic_coeff(o::WFEOptics; fov::Integer, ccd::Integer, row::Integer = 1, logg::Real = 4.5)
    tm = psf2d(o; fov, ccd, row, teff = teff_of_nu(1.43; logg), logg)
    x, lm = lsf_al(tm); h = x[2] - x[1]
    function mlpos(te)
        _, l = lsf_al(psf2d(o; fov, ccd, row, teff = te, logg))
        score(δ) = begin                       # Σ l(x) · d ln lm(x − δ)/dx over the core
            sc = 0.0
            for i in 3:length(x)-2
                abs(x[i]) < 500 || continue
                u = i - δ / h; i0 = floor(Int, u); t = u - i0
                (i0 >= 2 && i0 <= length(x) - 2) || continue
                mv = (1 - t) * lm[i0] + t * lm[i0+1]
                dm = ((1 - t) * (lm[i0+1] - lm[i0-1]) + t * (lm[i0+2] - lm[i0])) / (2h)
                mv > 1e-9 && (sc += l[i] * dm / mv)
            end
            sc
        end
        lo, hi = -40.0, 40.0; slo = score(lo)
        for _ in 1:40
            mid = (lo + hi) / 2; sm = score(mid)
            (sm > 0) == (slo > 0) ? (lo = mid; slo = sm) : (hi = mid)
        end
        return (lo + hi) / 2
    end
    t1, t2 = 4500.0, 6500.0
    return (mlpos(t2) - mlpos(t1)) / (nu_eff(t2; logg) - nu_eff(t1; logg))
end
