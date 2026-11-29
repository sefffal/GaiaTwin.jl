# Attitude noise from micro-clanks, flowed through the attitude reconstruction.
#
# The true along-scan attitude has steps: micro-clanks (thermo-mechanical, ~120 per 72 min with jumps of
# 0.3–4.3 mas; Lindegren et al. 2016 App. E.4) and minor micrometeoroid hits. DPAC reconstructs it in two layers
# (Lindegren et al. 2018 §3.2, 2021 §3.2):
#   1. the corrective attitude q_c: AL rates from successive AF CCD transits of ungated G = 12–16 stars,
#      median-binned at 0.2 s; clanks fitted as trapezoidal rate profiles and subtracted; the remainder fitted
#      with a 5-s-knot spline; the integrated effect of each fitted clank over a gate's integration added back;
#   2. the primary attitude: a 30-s-knot spline fitted to the observations after q_c.
# What a centroid inherits is the residual r(t) = θ(t) − q_c(t) − P(t) averaged over that CCD's integration
# (4.42 s ungated, shorter in a gate). It is common to every source observed at that time, in both fields of
# view (an AL attitude error is a rotation about the spin axis), so co-temporal sources share it, it is
# correlated between the CCDs of one transit (4.86 s apart), and it has a heavy tail where a clank was missed.
#
# The process is keyed on mission time: time is cut into blocks, each block's events come from its own keyed
# random stream, and the reconstruction is fitted over the block with margins, so any query of a time returns
# the same residual whichever source asks.

"""
    MicroClanks(; rate = 120/72, j_det = 0.3, j_min = 0.05, j_max = 5.0, slope = 2.0, ramp = (0.05, 0.5),
                  det_width = 0.08, t_err = 0.03, j_err = 0.10, j_err0 = 0.03, sigma_bin = 0.02, sigma_obs = 0.01,
                  knot_c = 5.0, knot_p = 30.0, block = 600.0, margin = 60.0, modulation = (0.0, 0.0),
                  no_qc_G = (11.5, 13.0), seed = 0)

Clank process and reconstruction. Clanks arrive as a Poisson process with `rate` per minute above `j_det`
(mas), with power-law jumps dN/dJ ∝ J^−`slope` over [`j_min`, `j_max`] and random sign, each a linear ramp in angle
(a trapezoidal rate profile) lasting U(`ramp`) s. Reconstruction: a clank is detected with probability
Φ((|J| − j_det)/det_width); a detected one is subtracted with errors (time N(0, t_err) s, amplitude
N(0, j_err·|J| ⊕ j_err0)); the remainder is fitted by a cubic spline with knots every `knot_c` s to 0.2-s bins with
noise `sigma_bin` (mas), then the primary cubic spline with knots every `knot_p` s to the result with noise
`sigma_obs` per 1-s bin. `modulation` = (a₁, a₂) modulates the rate with the spin phase φ relative to the Sun,
1 + a₁ cos φ + a₂ cos 2φ (default off: the 6-h / 3-h periodicity of ε_a is measured in aggregate only).
Windows with `no_qc_G[1] ≤ G < no_qc_G[2]` get the primary attitude only, without q_c: EDR3 left WC0b
(11.5 ≤ G < 13) out of the corrective attitude (Lindegren et al. 2021 §3.2); `nothing` applies q_c to all.
Defaults are from the EDR3 description; calibrate against DR4's co-temporal residuals (scripts/clanks/).
"""
Base.@kwdef struct MicroClanks
    rate::Float64 = 120 / 72
    j_det::Float64 = 0.3
    j_min::Float64 = 0.05
    j_max::Float64 = 5.0
    slope::Float64 = 2.0
    ramp::Tuple{Float64,Float64} = (0.05, 0.5)
    det_width::Float64 = 0.08
    t_err::Float64 = 0.03
    j_err::Float64 = 0.10
    j_err0::Float64 = 0.03
    sigma_bin::Float64 = 0.02
    sigma_obs::Float64 = 0.01
    knot_c::Float64 = 5.0
    knot_p::Float64 = 30.0
    block::Float64 = 600.0
    margin::Float64 = 60.0
    modulation::Tuple{Float64,Float64} = (0.0, 0.0)
    no_qc_G::Union{Nothing,Tuple{Float64,Float64}} = (11.5, 13.0)
    seed::Int = 0
end

"""Rate (per second) of all clanks with |J| ≥ j_min, from the rate above j_det and the power law."""
function _total_rate(c::MicroClanks)
    a = c.slope
    tail(x) = a == 1 ? log(c.j_max / x) : (x^(1 - a) - c.j_max^(1 - a)) / (a - 1)
    return c.rate / 60 * tail(c.j_min) / tail(c.j_det)
end

function _draw_jump(rng, c::MicroClanks)
    a = c.slope; u = rand(rng)
    J = a == 1 ? c.j_min * (c.j_max / c.j_min)^u :
        (c.j_min^(1 - a) - u * (c.j_min^(1 - a) - c.j_max^(1 - a)))^(1 / (1 - a))
    return rand(rng, Bool) ? J : -J
end

"""Events (time s, jump mas, ramp s) of block `b` (mission seconds [b·block, (b+1)·block))."""
function clank_events(c::MicroClanks, b::Integer; sunphase = nothing)
    rng = keyed_rng(c.seed + 7919 * b, :microclanks)
    λ = _total_rate(c)
    a1, a2 = c.modulation
    λmax = λ * (1 + abs(a1) + abs(a2))
    t = b * c.block; tend = (b + 1) * c.block
    ev = NTuple{3,Float64}[]
    while true
        t += -log(rand(rng)) / λmax
        t >= tend && break
        J = _draw_jump(rng, c)
        τ = c.ramp[1] + rand(rng) * (c.ramp[2] - c.ramp[1])
        acc = rand(rng)
        if (a1 != 0 || a2 != 0) && sunphase !== nothing
            φ = sunphase(t)
            acc > (1 + a1 * cos(φ) + a2 * cos(2φ)) / (1 + abs(a1) + abs(a2)) && continue
        end
        push!(ev, (t, J, τ))
    end
    return ev
end

_ramp(x, τ) = x <= 0 ? 0.0 : x >= τ ? 1.0 : x / τ

"""Uniform cubic B-spline least-squares fit of `y` at `t` with knots every `h` from `t0`; returns a closure."""
function _bspline_fit(t::AbstractVector, y::AbstractVector, t0::Real, t1::Real, h::Real; ridge::Real = 1e-8)
    # coefficient a sits at t0 + (a − 2)h; a sample at s = (x − t0)/h touches a = ⌊s⌋+1 … ⌊s⌋+4
    nk = floor(Int, (t1 - t0) / h) + 5
    B(x) = (x = abs(x); x < 1 ? (4 - 6x^2 + 3x^3) / 6 : x < 2 ? (2 - x)^3 / 6 : 0.0)
    M = zeros(nk, nk); v = zeros(nk)
    for (ti, yi) in zip(t, y)
        s = (ti - t0) / h
        j0 = floor(Int, s)
        for a in j0+1:j0+4
            1 <= a <= nk || continue
            ba = B(s - a + 2)
            ba == 0 && continue
            v[a] += ba * yi
            for b in j0+1:j0+4
                1 <= b <= nk || continue
                M[a, b] += ba * B(s - b + 2)
            end
        end
    end
    for a in 1:nk; M[a, a] += ridge; end
    coef = Symmetric(M) \ v
    return x -> begin
        s = (x - t0) / h; j0 = floor(Int, s); acc = 0.0
        for a in j0+1:j0+4
            1 <= a <= nk && (acc += coef[a] * B(s - a + 2))
        end
        acc
    end
end

"""
    ClankBlock

One block's realisation on a fine grid: times `t` (s), the true attitude excursion `theta`, the reconstruction
residual `resid` (mas), the residual without the corrective attitude `resid_noqc` (θ − P, for windows that do not
get q_c), and the clank events with their detection.
"""
struct ClankBlock
    t::Vector{Float64}
    theta::Vector{Float64}
    resid::Vector{Float64}
    resid_noqc::Vector{Float64}
    events::Vector{NTuple{3,Float64}}
    detected::Vector{Bool}
end

const _CLANK_DT = 0.05                                 # s, grid step of a block realisation

function clank_block(c::MicroClanks, b::Integer; sunphase = nothing)
    t0 = b * c.block - c.margin; t1 = (b + 1) * c.block + c.margin
    bl = floor(Int, t0 / c.block); bh = floor(Int, (t1 - 1e-9) / c.block)
    ev = reduce(vcat, [clank_events(c, k; sunphase) for k in bl:bh])
    rng = keyed_rng(c.seed + 7919 * b, :clank_reconstruction)
    tg = collect(t0:_CLANK_DT:t1)
    # true excursion: the steps since the start of the fitted span (an overall offset is absorbed by the fit)
    θ = zeros(length(tg))
    for (te, J, τ) in ev, i in eachindex(tg)
        θ[i] += J * _ramp(tg[i] - te, τ)
    end
    # 1. fitted trapezoids of the detected clanks
    det = [rand(rng) < 0.5 * erfc(-(abs(J) - c.j_det) / (c.det_width * sqrt(2))) for (_, J, _) in ev]
    qc = zeros(length(tg))
    for (k, (te, J, τ)) in enumerate(ev)
        det[k] || continue
        te2 = te + c.t_err * randn(rng)
        J2 = J + hypot(c.j_err * abs(J), c.j_err0) * randn(rng)
        for i in eachindex(tg)
            qc[i] += J2 * _ramp(tg[i] - te2, τ)
        end
    end
    # 2. the remainder in 0.2-s bins with noise, fitted by the 5-s spline
    tb = collect(t0:0.2:t1)
    rb = [θ[clamp(round(Int, (x - t0) / _CLANK_DT) + 1, 1, length(tg))] - qc[clamp(round(Int, (x - t0) / _CLANK_DT) + 1, 1, length(tg))] for x in tb]
    rb .+= c.sigma_bin .* randn(rng, length(tb))
    s5 = _bspline_fit(tb, rb, t0, t1, c.knot_c)
    qc .+= s5.(tg)
    # 3. q_c is a high-frequency correction on top of the primary attitude, which carries the slow part: remove
    #    q_c's own 30-s-spline component, then fit the primary 30-s spline to the observations after q_c (1-s bins)
    idx(x) = clamp(round(Int, (x - t0) / _CLANK_DT) + 1, 1, length(tg))
    t1s = collect(t0:1.0:t1)
    sq = _bspline_fit(t1s, [qc[idx(x)] for x in t1s], t0, t1, c.knot_p)
    qhf = qc .- sq.(tg)
    r1 = [θ[idx(x)] - qhf[idx(x)] for x in t1s] .+ c.sigma_obs .* randn(rng, length(t1s))
    sp = _bspline_fit(t1s, r1, t0, t1, c.knot_p)
    P = sp.(tg)
    resid = θ .- qhf .- P
    keep = findall(x -> b * c.block <= x < (b + 1) * c.block, tg)
    evk = findall(e -> b * c.block <= e[1] < (b + 1) * c.block, ev)
    return ClankBlock(tg[keep], θ[keep], resid[keep], (θ .- P)[keep], ev[evk], det[evk])
end

"""
    AttitudeNoise(clanks; cache = 4096)

A micro-clank attitude-residual process with a cache of realised blocks. [`attitude_residual`](@ref) gives the
residual averaged over an integration window; [`ccd_attitude_residuals`](@ref) those of every AF CCD of a set of
transits.
"""
struct AttitudeNoise
    clanks::MicroClanks
    cache::Dict{Int,ClankBlock}
    maxcache::Int
    lock::ReentrantLock                 # threads share the cache; a block is deterministic, so the lock only guards the Dict
end
AttitudeNoise(c::MicroClanks = MicroClanks(); cache::Integer = 4096) =
    AttitudeNoise(c, Dict{Int,ClankBlock}(), cache, ReentrantLock())

function _block(an::AttitudeNoise, b::Int)
    bl = lock(() -> get(an.cache, b, nothing), an.lock)
    bl === nothing || return bl
    bl = clank_block(an.clanks, b)
    lock(an.lock) do
        length(an.cache) >= an.maxcache && empty!(an.cache)
        an.cache[b] = bl
    end
    return bl
end

"""
    attitude_residual(an, t, tint; corrective = true) -> mas

Mean AL attitude residual over [t − tint/2, t + tint/2] (mission seconds, s); `corrective = false` for windows
that do not get the corrective attitude.
"""
function attitude_residual(an::AttitudeNoise, t::Real, tint::Real; corrective::Bool = true)
    lo, hi = t - tint / 2, t + tint / 2
    s = 0.0; n = 0
    x = lo
    while x <= hi
        b = floor(Int, x / an.clanks.block)
        bl = _block(an, b)
        i = clamp(round(Int, (x - bl.t[1]) / _CLANK_DT) + 1, 1, length(bl.t))
        s += corrective ? bl.resid[i] : bl.resid_noqc[i]; n += 1
        x += _CLANK_DT
    end
    return s / n
end

"""Mission seconds of a scan-law time (days since JD 2455197.5)."""
mission_seconds(t::Real) = t * 86400.0

"""
    ccd_attitude_residuals(an, t0, G; detector = GateTableDetector(), columns = AF_COLUMNS) -> Matrix (K × T)

AL attitude residual (mas) inherited by the centroid of every AF CCD of transits whose AF7 crossings are at
scan-law times `t0` (days), for a source of magnitude G: the residual averaged over the CCD's integration, whose
length is the gate's (`T_CCD` × lines/4494), without the corrective attitude in the `no_qc_G` range. `G` may be
a scalar or one value per transit.
"""
function ccd_attitude_residuals(an::AttitudeNoise, t0::AbstractVector, G; detector::AbstractDetector = GateTableDetector(),
                                columns = AF_COLUMNS)
    R = zeros(length(columns), length(t0))
    for (j, t) in enumerate(t0)
        g = G isa Number ? G : G[j]
        tint = T_CCD * min(1.0, _af_lines(detector, g) / 4494)
        nq = an.clanks.no_qc_G
        corr = nq === nothing || !(nq[1] <= g < nq[2])
        for (k, c) in enumerate(columns)
            R[k, j] = attitude_residual(an, mission_seconds(t) + column_dt(c), tint; corrective = corr)
        end
    end
    return R
end

"""
    attitude_monitor(an, t1, t2; bin = 1.0, sigma = 0.02) -> (t, r)

What a co-temporal residual monitor built from reference stars measures:
the residual averaged in `bin`-second bins between mission seconds t1 and t2, plus measurement noise `sigma` (mas).
"""
function attitude_monitor(an::AttitudeNoise, t1::Real, t2::Real; bin::Real = 1.0, sigma::Real = 0.02,
                          rng::AbstractRNG = keyed_rng(an.clanks.seed, :attitude_monitor))
    tb = collect(t1:bin:t2)
    return tb, [attitude_residual(an, t, bin) + sigma * randn(rng) for t in tb]
end
