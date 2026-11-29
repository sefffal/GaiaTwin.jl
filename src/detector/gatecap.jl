# Detector layer.
#   rung 1:   GateCapDetector — a photon budget with gating folded into one
#             effective cap; background and read noise used only as variances.
#   rung 1.5: GateTableDetector — the flight gate table chosen by G, sky-mapper
#             gate 12, per-sample saturation, on-orbit read noise.
#
# Every detector answers `exposure(det, G, strip)` -> (N, sat): the source
# electrons collected in the window (images are in units of N) and the
# saturation level per sample in e⁻ (Inf = none), and `sample_var`.

const LINE_S = 0.9828e-3              # s, TDI line period

"""
    GateCapDetector(; gate_cap = 5e5, bg = 3.0, ron = 4.5)

Rung 1. `gate_cap`: effective electrons per window for bright (gated) stars.
`bg`: e⁻ per sample, sky + dark. `ron`: e⁻ per sample, read noise.

Known limitation: one `gate_cap` makes rung 1 identical for every
primary with G ≤ 13.05, so its insensitivity to the primary's brightness is
built in. No saturation.
"""
Base.@kwdef struct GateCapDetector <: AbstractDetector
    gate_cap::Float64 = 5.0e5
    bg::Float64 = 3.0
    ron::Float64 = 4.5
end

"""Electrons per AF CCD window for a source of magnitude G (rung 1)."""
electrons(d::GateCapDetector, G) = min(T_CCD * 10^(0.4 * (ZP_G - G)), d.gate_cap)

exposure(d::GateCapDetector, G, strip::Symbol = :AF) = (electrons(d, G), Inf)

"""Variance (e⁻²) of a sample holding `frac` of the window's source electrons `N`."""
sample_var(d::GateCapDetector, frac, N, strip::Symbol = :AF) = max(frac, 0.0) * N + d.bg + d.ron^2

"""
    GateTableDetector(; ...)

Rung 1.5.
- **AF gate by G.** Exposure lines per gate (DR3 doc Table 1.3): ungated 4494;
  g12 2900, g11 2048, g10 1024, g9 512, g8 256, g7 128, g4 16. A gate is
  chosen as the longest one whose core does not saturate. The thresholds
  `gate_G` are the saturation onsets derived from the detector model (not published DPAC
  values; Lindegren+2021 Fig. 4 agrees to ~0.3 mag). Below the last threshold
  (G ≲ 6.4) the core saturates even in gate 4.
- **SM** always runs with gate 12 (2900 lines).
- **Saturation per sample:** `fw_pixel` for unbinned AF pixels (2-D windows),
  `fw_node` for binned samples (1-D AF windows, 2 × 2 SM samples).
- **Read noise** on orbit: AF 4.48, SM 10.99 e⁻ (Crowley+2016).
- `sm_saturates = false`: the SM image is not clipped. The VPU detects
  saturated sources on a separate, unpublished branch. A plain
  clipped-plateau rule merges equal bright pairs out to ~1.6″, against
  Paper II's 0.81″ for G < 6, so SM saturation is left to the rung-1.5
  on-board/veto layer (E4).
Gate selection uses the true G here; on-board magnitude errors (≈ 1 mag for
saturated stars) come with the rung-1.5 on-board layer.
"""
Base.@kwdef struct GateTableDetector <: AbstractDetector
    gate_lines::Vector{Float64} = [4494, 2900, 2048, 1024, 512, 256, 128, 16]
    gate_G::Vector{Float64} = [12.5, 12.0, 11.6, 10.9, 10.1, 9.4, 8.6]   # G below which the next gate is used
    sm_lines::Float64 = 2900
    fw_pixel::Float64 = 1.9e5
    fw_node::Float64 = 2.4e5
    bg::Float64 = 3.0
    ron_af::Float64 = 4.48
    ron_sm::Float64 = 10.99
    sm_saturates::Bool = false
end

"""Exposure lines of the AF gate used for a source of magnitude G."""
function af_lines(d::GateTableDetector, G)
    i = 1
    while i <= length(d.gate_G) && G < d.gate_G[i]
        i += 1
    end
    return d.gate_lines[i]
end

function exposure(d::GateTableDetector, G, strip::Symbol = :AF)
    rate = 10^(0.4 * (ZP_G - G))
    if strip === :SM
        return rate * d.sm_lines * LINE_S, d.sm_saturates ? d.fw_node : Inf
    end
    return rate * af_lines(d, G) * LINE_S, G <= 13.0 ? d.fw_pixel : d.fw_node
end

sample_var(d::GateTableDetector, frac, N, strip::Symbol = :AF) =
    max(frac, 0.0) * N + d.bg + (strip === :SM ? d.ron_sm : d.ron_af)^2

"""Clip a window (in units of N) at the saturation level; returns the number of saturated samples."""
function saturate!(img::AbstractMatrix, N, sat)
    isfinite(sat) || return 0
    cap = sat / N
    n = 0
    @inbounds for k in eachindex(img)
        if img[k] > cap
            img[k] = cap
            n += 1
        end
    end
    return n
end
