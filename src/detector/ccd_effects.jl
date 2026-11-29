# Detector, rung 2 (full detector emulator): the non-linear and
# history-dependent CCD effects that DPAC's linear PSF/LSF model does not carry
# (Rowell+2021 §6; Rowell+2026 §7.3). They act on the expected electrons of a window,
# after the optics and before the noise, so a blend is no longer the sum of its
# components' single-star images.
#
#  - Brighter-fatter: collected charge repels incoming charge. First-order form
#    (Coulton+2018): Q → Q + (a/2) ∇²(Q²), flux-conserving, per axis.
#  - Parallel CTI: traps capture charge from the leading samples and release it into
#    the trailing ones (a one-species, volume-driven CDM03-like model, Short+2013),
#    with the empty-trap density set by the time since the last charge injection.
#  - Full well per column and blooming: charge above the column's full well spills
#    along the column (the AL direction under TDI).
#    (Off by default: with blooming on, saturated twins (G < 6.4) come out 0.8 dex above DR3 in astrometric
#    excess, while plain clipping matches to 0.1 dex. 2026-11-15, scripts/rung2/twin_seeds.jl MODEL=bf_cti.)
#    This is the expected answer, not a defect to tune away: the Gaia CCDs (e2v CCD91-72) have an anti-blooming
#    drain along every column, so charge above full well is drained, not spilled into neighbouring samples. Plain
#    clipping at full well is therefore the physical model and `bloom` stays off; it is kept only as an experiment.
#    (From memory of the CCD design papers; confirm against Crowley+2016 / the DR documentation before citing.)
#  - On-board magnitude noise: the gate is chosen from G_VPU, not from the true G, so
#    the exposure and every charge-dependent effect change from transit to transit.

"""
    CCDEffects(; bf_al, bf_ac, cti_traps, cti_tau, cti_beta, fwc_colscatter, bloom,
               gvpu_sigma, gvpu_sigma_sat, gvpu_sat_G)

- `bf_al`, `bf_ac` (per e⁻): brighter-fatter coefficients along and across scan
  (a·Q_peak is the fractional charge moved; ~1e-7–1e-6 per e⁻ for thick CCDs).
- `cti_traps` (e⁻ per pixel column): empty traps met by a window just before the next
  charge injection; a window at CI phase u ∈ [0, 1] meets `u·cti_traps`.
  `cti_tau` (samples): release e-folding length. `cti_beta`: volume-filling exponent,
  fill = (Q/full well)^β.
- `fwc_colscatter`: log-normal σ of the full well from column to column. `bloom`: spill
  charge above the full well into the two neighbours along the column; `mask_bloom`: the fit masks those
  neighbours as well as the saturated samples.
- `gvpu_sigma` (mag): on-board magnitude error for unsaturated stars; `gvpu_sigma_sat`
  for stars brighter than `gvpu_sat_G` (the saturated look-up branch).
"""
Base.@kwdef struct CCDEffects
    bf_al::Float64 = 0.0
    bf_ac::Float64 = 0.0
    cti_traps::Float64 = 0.0
    cti_tau::Float64 = 3.0
    cti_beta::Float64 = 0.4
    fwc_colscatter::Float64 = 0.0
    bloom::Bool = false          # see below: the simple spill model over-predicts DR3 for G < 6.4
    mask_bloom::Bool = true      # the fit also masks the two AL neighbours of a saturated sample
    gvpu_sigma::Float64 = 0.0
    gvpu_sigma_sat::Float64 = 0.0
    gvpu_sat_G::Float64 = 12.0
end

"""Exposure of a source of true magnitude `G` when the gate is chosen for on-board magnitude `G_vpu`."""
function exposure_at(d::GateTableDetector, G, G_vpu)
    lines = af_lines(d, G_vpu)
    return 10^(0.4 * (ZP_G - G)) * lines * LINE_S, (G <= 13.0 ? d.fw_pixel : d.fw_node), lines
end
exposure_at(d::AbstractDetector, G, G_vpu) = (exposure(d, G, :AF)..., 0.0)

"""
    apply_ccd!(E, fx, acw2, fw, ci_phase, colscale)

Apply the effects to a window of expected electrons `E` (n_al × n_ac, or n_al × 1 for
an AC-binned window). `acw2` = Σ wⱼ² over the binned AC pixels (1 for 2-D windows):
the brighter-fatter term acts on unbinned pixels, so a binned sample feels a·acw2.
`fw`: full well of one sample. `colscale[j]`: this column's full-well factor.
"""
function apply_ccd!(E::AbstractMatrix, fx::CCDEffects, acw2::Real, fw::Real, ci_phase::Real, colscale)
    nA, nC = size(E)
    # brighter-fatter, conservative form: flux (a/2)(Q_i² − Q_{i+1}²) crosses each boundary
    if fx.bf_al != 0
        a = fx.bf_al * acw2 / 2
        for j in 1:nC
            prev = 0.0
            for i in 1:nA-1
                fl = a * (E[i, j]^2 - E[i+1, j]^2)
                E[i, j] += prev - fl; prev = fl
            end
            E[nA, j] += prev
        end
    end
    if fx.bf_ac != 0 && nC > 1
        a = fx.bf_ac / 2
        for i in 1:nA
            prev = 0.0
            for j in 1:nC-1
                fl = a * (E[i, j]^2 - E[i, j+1]^2)
                E[i, j] += prev - fl; prev = fl
            end
            E[i, nC] += prev
        end
    end
    # parallel CTI: increasing i = read later (trailing side)
    if fx.cti_traps > 0 && ci_phase > 0
        n = fx.cti_traps * ci_phase * (nC == 1 ? 1.0 : 1.0)
        rel = 1 - exp(-1 / fx.cti_tau)
        for j in 1:nC
            occ = 0.0                                   # captured electrons held in this column's traps
            for i in 1:nA
                r = occ * rel; occ -= r; E[i, j] += r
                target = n * clamp(max(E[i, j], 0.0) / fw, 0.0, 1.0)^fx.cti_beta
                c = clamp(target - occ, 0.0, max(E[i, j], 0.0))
                occ += c; E[i, j] -= c
            end
        end
    end
    # full well per column and blooming along the column
    if fx.bloom && isfinite(fw)
        for j in 1:nC
            cap = fw * colscale[j]
            for _ in 1:nA
                moved = false
                for i in 1:nA
                    ex = E[i, j] - cap
                    ex > 1e-9 || continue
                    E[i, j] = cap; moved = true
                    i > 1 && (E[i-1, j] += ex / 2)
                    i < nA && (E[i+1, j] += ex / 2)
                end
                moved || break
            end
        end
    end
    return E
end
