# One abstract type per layer. Each fidelity rung is a concrete
# subtype; dispatch picks the implementation.

"""Optics: turns a component's light into an expected image."""
abstract type AbstractOptics end

"""Detector: photon budget, gating, saturation, noise, CTI."""
abstract type AbstractDetector end

"""Window layout assigned on board: class, size, sampling."""
abstract type AbstractWindows end

"""On-board resolution of a secondary into its own detection / source."""
abstract type AbstractOnboard end

"""Image Parameter Determination: per-window centroid."""
abstract type AbstractIPD end

"""Per-window multi-peak flag model (`ipd_frac_multi_peak`)."""
abstract type AbstractMultipeak end

"""AGIS source update: weights, excess noise, residual statistic."""
abstract type AbstractAGIS end

"""
    TwinModel(optics, detector, windows, onboard, ipd, multipeak, agis, release)

One configuration of the fidelity ladder. Its type parameters name the rung of
every layer, so a reference-SBC result is quoted against the model type.
"""
struct TwinModel{Op<:AbstractOptics,De<:AbstractDetector,Wi<:AbstractWindows,
                 On<:AbstractOnboard,Ip<:AbstractIPD,Mp<:AbstractMultipeak,Ag<:AbstractAGIS}
    optics::Op
    detector::De
    windows::Wi
    onboard::On
    ipd::Ip
    multipeak::Mp
    agis::Ag
    release::Release
end

TwinModel(; optics, detector, windows, onboard, ipd, multipeak, agis, release = DR3) =
    TwinModel(optics, detector, windows, onboard, ipd, multipeak, agis, release)

"""Return a copy of `m` with one layer replaced, e.g. `with(m; agis = PlainWLS())`."""
function with(m::TwinModel; kw...)
    f = (; optics = m.optics, detector = m.detector, windows = m.windows, onboard = m.onboard,
         ipd = m.ipd, multipeak = m.multipeak, agis = m.agis, release = m.release)
    return TwinModel(; merge(f, values(kw))...)
end

function Base.show(io::IO, m::TwinModel)
    print(io, "TwinModel(", m.release.name, ": ",
          join(nameof.(typeof.((m.optics, m.detector, m.windows, m.onboard, m.ipd, m.multipeak, m.agis))), ", "),
          ")")
end
