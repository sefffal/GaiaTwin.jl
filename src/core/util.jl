# Small numerical helpers. Several reproduce numpy semantics exactly, because
# rung 1 is a parity port of a numpy reference (test/parity).

"""Standard normal CDF, Φ(x)."""
ndtr(x::Real) = 0.5 * erfc(-x / sqrt(2))

"""`numpy.arange(start, stop, step)`: same length and values."""
function np_arange(start, stop, step)
    n = max(0, ceil(Int, (stop - start) / step))
    return [start + i * step for i in 0:n-1]
end

"""`numpy.convolve(a, v, mode="same")`: length max(len a, len v), centred."""
function np_convolve_same(a::AbstractVector, v::AbstractVector)
    na, nv = length(a), length(v)
    nfull = na + nv - 1
    nout = max(na, nv)
    off = (min(na, nv) - 1) ÷ 2
    out = zeros(promote_type(eltype(a), eltype(v)), nout)
    @inbounds for k in 1:nout
        j = k + off            # 1-based index into the full convolution
        s = zero(eltype(out))
        lo = max(1, j - nv + 1)
        hi = min(na, j)
        for i in lo:hi
            s += a[i] * v[j-i+1]
        end
        out[k] = s
    end
    return out
end

"""`numpy.gradient(y, x)` on a uniform grid."""
function np_gradient(y::AbstractVector, h::Real)
    n = length(y)
    g = similar(y, float(eltype(y)))
    g[1] = (y[2] - y[1]) / h
    g[n] = (y[n] - y[n-1]) / h
    @inbounds for i in 2:n-1
        g[i] = (y[i+1] - y[i-1]) / (2h)
    end
    return g
end

"""
    UniformInterp(x0, h, y; left, right)

Linear interpolation on a uniform grid x0 + (i-1)h, matching `numpy.interp`
with the given out-of-range values.
"""
struct UniformInterp{T}
    x0::Float64
    h::Float64
    y::Vector{T}
    left::T
    right::T
end
UniformInterp(x0, h, y::Vector{T}; left = zero(T), right = zero(T)) where {T} =
    UniformInterp{T}(Float64(x0), Float64(h), y, T(left), T(right))

@inline function (f::UniformInterp)(x::Real)
    n = length(f.y)
    u = (x - f.x0) / f.h
    u < 0 && return f.left
    u > n - 1 && return f.right
    i = min(floor(Int, u), n - 2)
    t = u - i
    @inbounds return (1 - t) * f.y[i+1] + t * f.y[i+2]
end

"""
    data_path(var, rel)

Location of an external data product read at run time: the environment variable `var` if it is set, else `rel`
under the data root `GAIATWIN_PROJECT` if that is set, else `""` (callers treat an empty path as absent).
"""
function data_path(var::AbstractString, rel::AbstractString)
    haskey(ENV, var) && return ENV[var]
    root = get(ENV, "GAIATWIN_PROJECT", "")
    return isempty(root) ? "" : joinpath(root, rel)
end

"""PHOENIX-ACES library directory (`GAIATWIN_SPECLIB`)."""
speclib_dir() = data_path("GAIATWIN_SPECLIB", "gaia/spectral-libs/phoenix-aces-cat")
"""Gaia EDR3 passband directory (`GAIATWIN_PASSBANDS`)."""
passband_dir() = data_path("GAIATWIN_PASSBANDS", "gaia/spectral-libs/gaia-passbands")
"""Commanded scanning law as .npy (`GAIATWIN_SCANLAW`; `scripts/attitude/convert_scanlaw.py`)."""
scanlaw_path() = data_path("GAIATWIN_SCANLAW", "dr4/scanlaw/commanded_scan_law_dr3.npy")
