# DR4 epoch-product reader: maps published DR4 tables onto GaiaTwin's
# per-transit structures.
#
# Inputs are any column table with property access (`tbl.colname` returning a
# vector): an `Arrow.Table` from `tools/dr4fetch/gaia_fetch.py`, a DataFrame, or
# a NamedTuple of vectors. Array-valued DR4 columns arrive as vectors of
# vectors (one per FoV transit). No new package dependency.
#
# Column names, units and flag bits follow the DR4 draft data model
# (gaia-dr4-prerelease-draft-data-model.pdf, 2026-06-26). Items the draft leaves
# open are marked OPEN; check them against the final documentation on release.

# ---------------------------------------------------------------------------
# Identifiers and time
# ---------------------------------------------------------------------------

const OBMT_TICK_NS = 204800          # transit_id carries OBMT in 204.8 µs ticks
const DR4_TCB_ORIGIN_JD = 2455197.5  # obs_time_tcb: ns since JD 2455197.5 (TCB)

"""
    decode_transit_id(tid) -> (; obmt_ns, fov, ccd_row, ac_pix)

Bit layout of `transit_id` (DR4 data model, epoch_image): OBMT of the AF1
reference acquisition in bits 17–58 (204.8 µs units), FoV in bits 15–16
(1 preceding, 2 following; 3/4 mark calibration virtual objects), CCD row in
bits 12–14, AF1 AC reference pixel in bits 0–11.
"""
function decode_transit_id(tid::Integer)
    t = Int64(tid)
    return (obmt_ns = OBMT_TICK_NS * ((t >> 17) & 0x000003FFFFFFFFFF),
            fov = Int(1 + ((t >> 15) & 0x03)),
            ccd_row = Int((t >> 12) & 0x07),
            ac_pix = Int(t & 0x0FFF))
end

"""
    transit_id_range(obmt_lo_ns, obmt_hi_ns) -> (lo, hi)

Inclusive `transit_id` interval holding every FoV, row and AC pixel with an AF1
reference time in the window. OBMT sits in the high bits, so a time window is
one contiguous id interval: the co-temporal queries of the design note (B1) are
a BETWEEN on an indexed key.
"""
transit_id_range(lo::Integer, hi::Integer) =
    ((Int64(lo) ÷ OBMT_TICK_NS) << 17, ((Int64(hi) ÷ OBMT_TICK_NS) << 17) | 0x1FFFF)

"""Same focal-plane spot in the other field of view (same row, AC pixel, time)."""
other_fov_transit_id(tid::Integer) = Int64(tid) ⊻ (Int64(1) << 15)

tcb_ns_to_jd(t) = DR4_TCB_ORIGIN_JD + Float64(t) / 86400e9

# ---------------------------------------------------------------------------
# Flag decoders (epoch_astrometry / epoch_image / epoch_photometry_ccd)
# ---------------------------------------------------------------------------

"""IPD result code, bits 0–3 of the first set of `ccd_proc_flags`."""
const IPD_RESULT = Dict(0 => :success, 1 => :illegal_amplitude, 2 => :illegal_coordinate,
    3 => :illegal_output, 4 => :max_iter, 5 => :failed, 6 => :pending, 7 => :no_lsf,
    8 => :not_enough_samples, 9 => :odd_lsf_success, 14 => :not_attempted, 15 => :crashed)

ipd_result(f::Integer) = get(IPD_RESULT, Int(f) & 0x0F, :reserved)

"""Named bits of the first set of `ccd_proc_flags` (one entry per SM/AF CCD)."""
const CCD_PROC_BITS = (nonnominal = 4, ipd_unavailable = 5, cosmetic = 6, cosmic = 7,
    saturation = 8, part_discarded = 9, no_window = 10, initial_centroid_failed = 11,
    odd_background = 12, bias_fallback = 13, nontarget_masked = 14, lsf_clamped = 15)

"""Named bits of the second set (epoch_image only, indices 10–19)."""
const CCD_PROC2_BITS = (odd_debiased = 0, overflow_recovered = 1, elsf_mask = 2,
    knn_background = 6, ci_distance_updated = 7, nongated_ci_line = 8)

"""Named bits of `transit_proc_flags`; bits 0–3 are the IPD strategy (`ipd_strategy`)."""
const TRANSIT_PROC_BITS = (default_colour = 7, epoch_colour = 8, single_param_colour = 9,
    colour_problem = 10, dead_column = 11, low_samples = 12, high_samples = 13,
    initial_centroid_problem = 14, attitude_problem = 15)

const IPD_STRATEGY = Dict(0 => :normal, 1 => :multi_earlier, 2 => :multi_later,
                          3 => :multi_masked, 4 => :dipd, 5 => :tukey)
ipd_strategy(f::Integer) = get(IPD_STRATEGY, Int(f) & 0x0F, :reserved)

"""Named bits of `transit_acq_flags`."""
const TRANSIT_ACQ_BITS = (af_trimmed = 12, af_2d = 6, af_1d = 5, af_1d_full = 4,
    no_bp = 3, no_rp = 2, bp_truncated = 1, rp_truncated = 0)

"""Named bits of `ccd_acq_flags` (one per SM/AF CCD)."""
const CCD_ACQ_BITS = (window_missing = 7, wide = 6, ccd_edge = 5, samples_eliminated = 4,
    aocs_update = 3, multigate = 2, ci_in_window = 1, ci_abnormal = 0)

"""`gates[k]` -> (; gate, release, multigate, wrong_cdb_gate, reconstructed). Gate 0 = ungated."""
decode_gate(g::Integer) = (gate = Int(g) & 0x0F, release = isbit(g, 4), multigate = isbit(g, 5),
                           wrong_cdb_gate = isbit(g, 6), reconstructed = isbit(g, 7))

isbit(x::Integer, b::Integer) = (Int64(x) >> b) & 1 == 1

# ---------------------------------------------------------------------------
# Epoch astrometry
# ---------------------------------------------------------------------------

"""
    DR4EpochAstrometry

One source's DR4 epoch astrometry, flattened to one entry per CCD observation
(SM = ccd 0, AF1…AF9 = 1…9), plus per-transit fields indexed by `itr`.
`w` is the AL local-plane centroid (mas) relative to (ra0, dec0), NaN for CCD
observations without a centroid (kept: a missing centroid is itself a fate); `psi` is the
scan position angle in radians with AL = (sin ψ, cos ψ) in (α*, δ).
"""
struct DR4EpochAstrometry
    source_id::Int64
    ra0::Float64; dec0::Float64
    # per CCD observation
    itr::Vector{Int}; ccd::Vector{Int8}; t_jd::Vector{Float64}; psi::Vector{Float64}
    w::Vector{Float64}; σ_w::Vector{Float64}; σ_ipd::Vector{Float64}
    used_al::Vector{Bool}; ccd_proc::Vector{Int16}; gate::Vector{Int8}
    # per FoV transit
    transit_id::Vector{Int64}; fov::Vector{Int8}; ccd_row::Vector{Int8}
    plx_factor_al::Vector{Float64}; multipeak::Vector{Bool}; blended::Vector{Bool}
    transit_proc::Vector{Int16}; transit_acq::Vector{Int16}; g_mag::Vector{Float64}
    ac_rate::Vector{Float64}; excess_noise::Float64
end

_col(tbl, name::Symbol) = name in propertynames(tbl) ? getproperty(tbl, name) : nothing
_get(v, i, default) = (v === nothing || ismissing(v[i])) ? default : v[i]
_arr(v, i) = (v === nothing || ismissing(v[i])) ? nothing : collect(skipmissing(v[i]))

"""
    dr4_epoch_astrometry(tbl, source_id; include_sm=false) -> DR4EpochAstrometry

Read one source from an epoch_astrometry table (DATAMODEL_GAIA layout: one row
per source × transit, CCD-level fields as 10-element arrays). SM entries are
dropped unless `include_sm` (AGIS uses AF only).
"""
function dr4_epoch_astrometry(tbl, source_id::Integer; include_sm::Bool = false)
    sid = tbl.source_id
    rows = findall(==(Int64(source_id)), sid)
    isempty(rows) && throw(ArgumentError("source $source_id not in table"))
    rows = rows[sortperm(collect(tbl.transit_id[rows]))]
    c = (; (n => _col(tbl, n) for n in (:obs_time_tcb, :scan_pos_angle, :centroid_pos_al,
        :centroid_pos_error_al, :ipd_error_al, :used_by_agis_al, :ccd_proc_flags, :gates,
        :parallax_factor_al, :multipeak, :blended, :transit_proc_flags, :transit_acq_flags,
        :g_mag, :ac_rate, :agis_source_excess_noise, :ra0, :dec0))...)
    itr = Int[]; ccd = Int8[]; t = Float64[]; psi = Float64[]; w = Float64[]
    σw = Float64[]; σi = Float64[]; used = Bool[]; cpf = Int16[]; gate = Int8[]
    for (k, r) in enumerate(rows)
        tt = _arr(c.obs_time_tcb, r); pa = _arr(c.scan_pos_angle, r); ww = _arr(c.centroid_pos_al, r)
        tt === nothing && continue
        n = length(tt)
        se = something(_arr(c.centroid_pos_error_al, r), fill(NaN, n))
        ie = something(_arr(c.ipd_error_al, r), fill(NaN, n))
        us = something(_arr(c.used_by_agis_al, r), fill(false, n))
        pf = something(_arr(c.ccd_proc_flags, r), zeros(Int16, n))
        gt = something(_arr(c.gates, r), zeros(Int8, n))
        for j in 1:n
            cc = j - 1                       # 0 = SM, 1..9 = AF1..AF9
            (!include_sm && cc == 0) && continue
            tt[j] <= 0 && continue           # no observation in this CCD (e.g. AF9 row 4)
            push!(itr, k); push!(ccd, cc); push!(t, tcb_ns_to_jd(tt[j])); push!(psi, deg2rad(pa[j]))
            push!(w, ww[j]); push!(σw, se[j]); push!(σi, ie[j]); push!(used, us[j] === true)
            push!(cpf, j <= length(pf) ? pf[j] : 0); push!(gate, j <= length(gt) ? gt[j] : 0)
        end
    end
    tids = Int64[tbl.transit_id[r] for r in rows]
    dec = decode_transit_id.(tids)
    pt(col, default) = [Float64(_get(col, r, default)) for r in rows]
    return DR4EpochAstrometry(Int64(source_id), Float64(_get(c.ra0, rows[1], NaN)),
        Float64(_get(c.dec0, rows[1], NaN)),
        itr, ccd, t, psi, w, σw, σi, used, cpf, gate,
        tids, Int8[d.fov for d in dec], Int8[d.ccd_row for d in dec],
        pt(c.parallax_factor_al, NaN), [_get(c.multipeak, r, false) === true for r in rows],
        [_get(c.blended, r, false) === true for r in rows],
        Int16[_get(c.transit_proc_flags, r, 0) for r in rows],
        Int16[_get(c.transit_acq_flags, r, 0) for r in rows],
        pt(c.g_mag, NaN), pt(c.ac_rate, NaN), Float64(_get(c.agis_source_excess_noise, rows[1], NaN)))
end

"""Source ids present in an epoch table."""
dr4_sources(tbl) = unique(collect(tbl.source_id))

"""
    fov_transits(ea; used_only=false) -> Transits

One entry per FoV transit: AF-mean time and scan angle, transit parallax
factor. Transits without scan geometry are skipped (in the prerelease these are
whole transits with NaN ψ and centroid, e.g. in AGIS gaps). With `used_only`,
transits with no AF CCD used by AGIS are dropped too.
"""
function fov_transits(ea::DR4EpochAstrometry; used_only::Bool = false)
    jd = Float64[]; psi = Float64[]; plx = Float64[]
    for k in eachindex(ea.transit_id)
        m = findall(i -> ea.itr[i] == k && ea.ccd[i] >= 1 && isfinite(ea.psi[i]) &&
                         (!used_only || ea.used_al[i]), eachindex(ea.itr))
        isempty(m) && continue
        push!(jd, sum(ea.t_jd[m]) / length(m))
        s = sum(sin.(ea.psi[m])); c = sum(cos.(ea.psi[m]))
        push!(psi, atan(s, c)); push!(plx, ea.plx_factor_al[k])
    end
    return Transits(jd, psi, plx)
end

# ---------------------------------------------------------------------------
# Transit-level quality indicators (design note, part B)
# ---------------------------------------------------------------------------

"""
Quality-indicator catalogue in machine form. Each entry: where it comes from,
whether it can depend on the scene (`scene_dependent = true` means a companion
can change its rate, so it must be modelled as a fate or kept for stage 3; it
must never be a silent cut), and its intended use (:weight = per-transit
likelihood weight / variance inflation, :fate = Bernoulli fate term in stage 2,
:feature = stage-3 feature only).
"""
const TRANSIT_INDICATORS = (
    cosmic            = (src = "ccd_proc_flags bit 7", scene_dependent = false, use = :weight),
    saturation        = (src = "ccd_proc_flags bit 8", scene_dependent = false, use = :weight),
    multigate         = (src = "gates bit 5 / ccd_acq_flags bit 2", scene_dependent = false, use = :weight),
    gate_release      = (src = "gates bit 4", scene_dependent = false, use = :weight),
    ci_in_window      = (src = "ccd_acq_flags bit 1, source_dist_to_last_ci", scene_dependent = false, use = :weight),
    aocs_update       = (src = "ccd_acq_flags bit 3", scene_dependent = false, use = :weight),
    attitude_problem  = (src = "transit_proc_flags bit 15", scene_dependent = false, use = :weight),
    interfield_conflict = (src = "ccd_acq_flags bit 4 + onboard_detection_af_xp other FoV", scene_dependent = false, use = :weight),
    dead_column       = (src = "transit_proc_flags bit 11", scene_dependent = false, use = :weight),
    default_colour    = (src = "transit_proc_flags bits 7, 10", scene_dependent = true, use = :feature),
    ipd_failure       = (src = "ccd_proc_flags bits 0-3 not success", scene_dependent = true, use = :fate),
    nontarget_masked  = (src = "ccd_proc_flags bit 14", scene_dependent = true, use = :fate),
    multipeak         = (src = "multipeak, transit_proc_flags strategy 1-3", scene_dependent = true, use = :fate),
    blended           = (src = "blended", scene_dependent = true, use = :fate),
    agis_rejected     = (src = "used_by_agis_al = false", scene_dependent = true, use = :fate),
    window_truncated  = (src = "epoch_image.shape_af, transit_acq_flags bits 0-1", scene_dependent = true, use = :fate),
    centroid_outside  = (src = "|centroid_pos_al - window centre| beyond window", scene_dependent = false, use = :weight),
)

"""
    transit_quality(ea) -> NamedTuple of per-transit vectors

Per-FoV-transit summary of the CCD- and transit-level flags: counts of AF CCDs
used, with cosmics, saturation, multi-gate or gate release, IPD failures,
non-target masking, and the transit booleans. These are the observable side
of `TRANSIT_INDICATORS`.
"""
function transit_quality(ea::DR4EpochAstrometry)
    n = length(ea.transit_id)
    cnt(f) = [count(i -> ea.itr[i] == k && ea.ccd[i] >= 1 && f(i), eachindex(ea.itr)) for k in 1:n]
    bit(i, b) = isbit(ea.ccd_proc[i], b)
    return (
        n_af = cnt(i -> true),
        n_used = cnt(i -> ea.used_al[i]),
        n_cosmic = cnt(i -> bit(i, CCD_PROC_BITS.cosmic)),
        n_saturation = cnt(i -> bit(i, CCD_PROC_BITS.saturation)),
        n_multigate = cnt(i -> decode_gate(ea.gate[i]).multigate),
        n_gate_release = cnt(i -> decode_gate(ea.gate[i]).release),
        n_ipd_fail = cnt(i -> ipd_result(ea.ccd_proc[i]) ∉ (:success, :max_iter, :odd_lsf_success)),
        n_nontarget_masked = cnt(i -> bit(i, CCD_PROC_BITS.nontarget_masked)),
        gate = [let m = findfirst(i -> ea.itr[i] == k && ea.ccd[i] >= 1, eachindex(ea.itr))
                    m === nothing ? -1 : decode_gate(ea.gate[m]).gate end for k in 1:n],
        multipeak = ea.multipeak, blended = ea.blended,
        ipd_strategy = ipd_strategy.(ea.transit_proc),
        default_colour = [isbit(f, TRANSIT_PROC_BITS.default_colour) for f in ea.transit_proc],
        attitude_problem = [isbit(f, TRANSIT_PROC_BITS.attitude_problem) for f in ea.transit_proc],
        fov = ea.fov, ccd_row = ea.ccd_row,
    )
end

# ---------------------------------------------------------------------------
# Epoch image (window samples onto the sky)
# ---------------------------------------------------------------------------

"""
    DR4Window

One CCD window of `epoch_image`. `samples[i, j]` is AL sample i, AC sample j
(e⁻, de-biased, background NOT subtracted). `w`, `z` are the local-plane AL/AC
coordinates (mas) of each sample relative to (ra0, dec0).
"""
struct DR4Window
    transit_id::Int64; ccd::Int8
    samples::Matrix{Float32}; w::Matrix{Float64}; z::Matrix{Float64}
    background::Float64; gate::Int8; ac_shape::Vector{Int8}; truncated::Bool
end

"""
Window sample counts (AL, AC) per CCD from `g_class` (data model, af19_samples
and sm_samples): SM 40×6 (G ≤ 13) or 20×3; AF1 18×6 / 12×1 / 6×1;
AF2–9 18×12 / 18×1 / 12×1.
"""
function window_shape(g_class::Integer, ccd::Integer)
    if ccd == 0
        return g_class < 2 ? (40, 6) : (20, 3)
    elseif ccd == 1
        return g_class < 2 ? (18, 6) : g_class == 2 ? (12, 1) : (6, 1)
    else
        return g_class < 2 ? (18, 12) : g_class == 2 ? (18, 1) : (12, 1)
    end
end

"""
    dr4_windows(tbl, row) -> Vector{DR4Window}

Unpack one epoch_image row (one source × transit). Sample positions use
w = w₀ + i·Δw + j·c_w, z = z₀ + j·Δz + i·v_z for AL index i and AC index j
(0-based), from `sample_pos_*`, `sample_size_*` and `shear_term_*`.
OPEN: the draft data model points to a missing section for the exact sample
geometry; confirm the index convention (and the SM 2×2 / 4×4 binning) against
the final DR4 documentation before fitting pixels. Samples are stored AC-fastest
for 2-D windows (data model), i.e. sample (i, j) is element i·n_ac + j + 1.
"""
function dr4_windows(tbl, row::Integer)
    g = Int(tbl.g_class[row])
    sm = collect(Float32, something(_arr(_col(tbl, :sm_samples), row), Float32[]))
    af = collect(Float32, something(_arr(_col(tbl, :af19_samples), row), Float32[]))
    w0 = _arr(tbl.sample_pos_al, row); z0 = _arr(tbl.sample_pos_ac, row)
    dw = _arr(tbl.sample_size_al, row); dz = _arr(tbl.sample_size_ac, row)
    cw = something(_arr(_col(tbl, :shear_term_al), row), zeros(10))
    vz = something(_arr(_col(tbl, :shear_term_ac), row), zeros(10))
    bg = something(_arr(_col(tbl, :background), row), fill(NaN, 10))
    gates = something(_arr(_col(tbl, :gates), row), zeros(Int8, 10))
    acq = something(_arr(_col(tbl, :ccd_acq_flags), row), zeros(Int8, 10))
    shape = Int8.(something(_arr(_col(tbl, :shape_af), row), Int8[]))
    tid = Int64(tbl.transit_id[row])
    out = DR4Window[]
    off = 0
    for ccd in 0:9
        nal, nac = window_shape(g, ccd)
        src = ccd == 0 ? sm : af
        o = ccd == 0 ? 0 : off
        isbit(acq[ccd + 1], CCD_ACQ_BITS.window_missing) && (ccd >= 1 && (off += nal * nac); continue)
        o + nal * nac > length(src) && break
        S = Matrix{Float32}(undef, nal, nac)
        for i in 0:nal-1, j in 0:nac-1
            S[i + 1, j + 1] = src[o + i * nac + j + 1]
        end
        W = [w0[ccd + 1] + i * dw[ccd + 1] + j * cw[ccd + 1] for i in 0:nal-1, j in 0:nac-1]
        Z = [z0[ccd + 1] + j * dz[ccd + 1] + i * vz[ccd + 1] for i in 0:nal-1, j in 0:nac-1]
        trunc = ccd >= 2 && !isempty(shape) && any(s -> s != 11, shape)
        push!(out, DR4Window(tid, ccd, S, W, Z, bg[ccd + 1], gates[ccd + 1],
                             ccd >= 2 ? shape : Int8[], trunc))
        ccd >= 1 && (off += nal * nac)
    end
    return out
end

"""AC offset and length (pixels) of each AL sample of a truncated 1-D window (`shape_af` element)."""
shape_af_decode(s::Integer) = s == -1 ? (offset = -1, length = 0) :
    (offset = (Int(s) >> 4) & 0x0F, length = (Int(s) & 0x0F) + 1)

# ---------------------------------------------------------------------------
# RVS epoch products
# ---------------------------------------------------------------------------

"""Wavelength grid of `rvs_epoch_spectrum` (nm): 846 + 0.025 i, i = 0…960."""
rvs_wavelength_grid() = 846.0 .+ 0.025 .* (0:960)

"""
`rvs_transit_description.ccd_invalid_reason` codes, with whether dropping the
CCD spectrum is ignorable for orbit inference (design note A2): `true` if the
reason cannot depend on the companion (instrumental), `false` if it can
(it is a fate that a companion makes more or less likely, so dropping it
biases), `missing` where it depends on the case.
"""
const RVS_CCD_INVALID = Dict(
    0 => (:not_set, true), 1 => (:bad_data_interval, true), 3 => (:no_attitude, true),
    10 => (:field_angle_error, missing),          # σ_η > 200 mas: an orbit/blend can drive η
    24 => (:negative_after_bias_nu, true), 25 => (:negative_after_background, true),
    26 => (:negative_after_deblend, false), 27 => (:saturated, true), 28 => (:straylight, true),
    29 => (:needed_deblending_not_deblended, false), 30 => (:only_strip, missing),
    31 => (:cosmetic_defect, true), 40 => (:not_normalisable, missing), 41 => (:magnitude_input, true),
    45 => (:double_detection_low_priority, false), 46 => (:ccd_edge_truncation, true),
    50 => (:cosmic_rays, true), 54 => (:no_rv_bright_chain, missing), 56 => (:calibration_faint_star, true),
    58 => (:emission_faint, missing), 61 => (:no_ccf_faint, missing), 62 => (:jump_or_spike, missing),
    71 => (:duplicated_transit, missing), 76 => (:double_lined, false), 77 => (:emission_lines, missing),
    78 => (:bright_contamination, false), 81 => (:wc0_blended_wc0, false),
    91 => (:bad_deblended_samples, false), 92 => (:bad_samples, true), 94 => (:spurious_structures, true))

"""Named bits of `rvs_epoch_parameters_single.rv_invalid_reason` (64-bit mask)."""
const RV_INVALID_BITS = (hot_star = 1, emission = 3, large_error = 6, contamination = 8,
    outlier = 9, scan_angle_signal = 10, no_rv = 11, large_std = 12, template_mismatch = 13,
    method_discrepancy = 14, duplicated = 15, single_valid = 16, no_atm_params = 17, sb2_other = 62)

"""
Ignorability of each `rv_invalid_reason` bit for orbit inference. Reasons that
depend on the RV signal itself (outlier rejection, the scan-angle-signal
invalidation, large scatter, SB2) must not be applied as cuts.
"""
const RV_INVALID_IGNORABLE = (hot_star = true, emission = missing, large_error = true,
    contamination = false, outlier = false, scan_angle_signal = false, no_rv = true,
    large_std = false, template_mismatch = true, method_discrepancy = missing,
    duplicated = missing, single_valid = false, no_atm_params = true, sb2_other = false)

"""Named bits of `rvs_transit_description.ccd_status` (64-bit, per CCD)."""
const RVS_CCD_STATUS_BITS = (deblended = 0, overlapped = 1, truncated = 2, reblended = 3,
    rect_truncated = 4, deblend_unstable = 5, wc0_blended_wc0 = 8, wc0_blended_wc1 = 9,
    boxcar_deblended = 10, contaminated_blends = 11, bright_contaminated = 12,
    bias_nu_poor = 13, missing_point_bg = 15, faint_point_bg = 16, negative_basic_cleaning = 18,
    negative_deblend = 19, saturated = 20, normalised = 21, norm_template = 22, flux_offset = 23,
    degraded_norm = 24, positive_gradient = 25, negative_gradient = 26, low_sn = 27,
    large_eta_error = 29, new_source = 30, new_by_merging = 31, new_by_splitting = 32,
    ambiguous_match = 33, double_detection_high = 34, multiple_peaks = 35, double_detection = 36,
    inconsistent_mags = 37, astrometric_motion_corrected = 38)

"""
    DR4RVSEpochs

Per-FoV-transit RVS epoch parameters of one source, single- and double-lined
transits merged on `transit_id`. Single-lined: `rv`, `σ_rv`. Double-lined:
`rv1`, `rv2`, `σ1`, `σ2`, `cov12` (RVS primary/secondary as published; the
labels can be swapped per transit, see `is_reordered`).
"""
struct DR4RVSEpochs
    source_id::Int64
    transit_id::Vector{Int64}; t_bjd::Vector{Float64}
    rv::Vector{Float64}; σ_rv::Vector{Float64}; valid::Vector{Bool}
    invalid_mask::Vector{Int64}; status::Vector{Int64}
    double::Vector{Bool}; rv1::Vector{Float64}; rv2::Vector{Float64}
    σ1::Vector{Float64}; σ2::Vector{Float64}; cov12::Vector{Float64}; is_reordered::Vector{Bool}
    vbroad::Vector{Float64}; σ_vbroad::Vector{Float64}; grvs_mag::Vector{Float64}
    rv_systematic_corr::Vector{Float64}
end

"""
    dr4_rvs_epochs(single, source_id; double=nothing) -> DR4RVSEpochs

`single`/`double`: rvs_epoch_parameters_single/_double tables. Times are
`obs_time_rv` (barycentric JD(TCB) − 2455197.5), returned as full BJD.
"""
function dr4_rvs_epochs(single, source_id::Integer; double = nothing)
    sid = Int64(source_id)
    rs = single === nothing ? Int[] : findall(==(sid), single.source_id)
    rd = double === nothing ? Int[] : findall(==(sid), double.source_id)
    tids = sort(unique(vcat(Int64[single.transit_id[r] for r in rs],
                            Int64[double.transit_id[r] for r in rd])))
    n = length(tids)
    ix = Dict(t => k for (k, t) in enumerate(tids))
    f(n) = fill(NaN, n)
    E = DR4RVSEpochs(sid, tids, f(n), f(n), f(n), falses(n), zeros(Int64, n), zeros(Int64, n),
                     falses(n), f(n), f(n), f(n), f(n), f(n), falses(n), f(n), f(n), f(n), f(n))
    g(tbl, c, r, d) = _get(_col(tbl, c), r, d)
    for r in rs
        k = ix[Int64(single.transit_id[r])]
        E.t_bjd[k] = DR4_TCB_ORIGIN_JD + g(single, :obs_time_rv, r, NaN)
        E.rv[k] = g(single, :radial_velocity, r, NaN); E.σ_rv[k] = g(single, :radial_velocity_error, r, NaN)
        E.valid[k] = g(single, :rv_validity_flag, r, false) === true
        E.invalid_mask[k] = g(single, :rv_invalid_reason, r, 0); E.status[k] = g(single, :radial_velocity_status, r, 0)
        E.vbroad[k] = g(single, :vbroad, r, NaN); E.σ_vbroad[k] = g(single, :vbroad_error, r, NaN)
        E.grvs_mag[k] = g(single, :grvs_mag, r, NaN); E.rv_systematic_corr[k] = g(single, :rv_systematic_corr, r, NaN)
    end
    for r in rd
        k = ix[Int64(double.transit_id[r])]
        E.double[k] = true
        E.t_bjd[k] = DR4_TCB_ORIGIN_JD + g(double, :obs_time_rv, r, NaN)
        E.rv1[k] = g(double, :radial_velocity_primary, r, NaN); E.σ1[k] = g(double, :radial_velocity_primary_error, r, NaN)
        E.rv2[k] = g(double, :radial_velocity_secondary, r, NaN); E.σ2[k] = g(double, :radial_velocity_secondary_error, r, NaN)
        E.cov12[k] = g(double, :covariance_v1_v2, r, NaN); E.is_reordered[k] = g(double, :is_reordered, r, false) === true
        E.grvs_mag[k] = g(double, :grvs_mag, r, NaN); E.rv_systematic_corr[k] = g(double, :rv_systematic_corr, r, NaN)
    end
    return E
end

"""Decoded `rv_invalid_reason` bits of one transit, as symbols."""
rv_invalid_reasons(mask::Integer) = [k for (k, b) in pairs(RV_INVALID_BITS) if isbit(mask, b)]

"""
    rvs_usable(E; policy=:ignorable) -> BitVector

Transits whose single-lined RV may enter a likelihood. `:ignorable` drops only
transits invalidated for reasons that cannot depend on the companion
(`RV_INVALID_IGNORABLE == true`) and keeps every other published RV; `:dpac`
reproduces DPAC's validity flag (biased for binaries: it drops outliers,
scan-angle-signal stars and SB2 transits).
"""
function rvs_usable(E::DR4RVSEpochs; policy::Symbol = :ignorable)
    policy === :dpac && return BitVector(E.valid .& isfinite.(E.rv))
    ok = falses(length(E.rv))
    for k in eachindex(E.rv)
        isfinite(E.rv[k]) || continue
        drop = any(r -> RV_INVALID_IGNORABLE[r] === true, rv_invalid_reasons(E.invalid_mask[k]))
        ok[k] = !drop
    end
    return ok
end

"""
    dr4_rvs_spectra(tbl, source_id) -> (; λ, flux, σ, transit_id, t_bjd, n_ccd, deblended, contaminated, norm)

Epoch RVS spectra (961 bins, barycentric frame, normalised) as columns of a
961 × n matrix. `n_ccd[i, k]` is the number of CCD spectra in bin i
(`combined_ccds` unless listed in `index`/`combined_ccd_in_index`).
Note: bins come from linear interpolation of CCD pixels (0.0245 nm) onto a
0.025 nm grid, so neighbouring bins are correlated; the published
`flux_error` is the diagonal only (design note A0).
"""
function dr4_rvs_spectra(tbl, source_id::Integer)
    rows = findall(==(Int64(source_id)), tbl.source_id)
    n = length(rows)
    F = fill(NaN, 961, n); Σ = fill(NaN, 961, n); N = zeros(Int8, 961, n)
    for (k, r) in enumerate(rows)
        fl = _arr(tbl.flux, r); fe = _arr(tbl.flux_error, r)
        fl === nothing && continue
        F[:, k] .= fl; Σ[:, k] .= fe
        N[:, k] .= Int8(_get(_col(tbl, :combined_ccds), r, 3))
        idx = _arr(_col(tbl, :index), r); nci = _arr(_col(tbl, :combined_ccd_in_index), r)
        if idx !== nothing && nci !== nothing
            for (i, m) in zip(idx, nci)
                N[i + 1, k] = m                # OPEN: 0-based index assumed
            end
        end
    end
    return (λ = collect(rvs_wavelength_grid()), flux = F, σ = Σ,
            transit_id = Int64[tbl.transit_id[r] for r in rows],
            t_bjd = [DR4_TCB_ORIGIN_JD + _get(_col(tbl, :obs_time_rv), r, NaN) for r in rows],
            n_ccd = N, deblended = Int[_get(_col(tbl, :deblended_ccds), r, 0) for r in rows],
            contaminated = Bool[_get(_col(tbl, :is_contaminated), r, false) === true for r in rows],
            norm = Int[_get(_col(tbl, :normalisation_method), r, -1) for r in rows])
end
