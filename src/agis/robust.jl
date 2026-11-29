# AGIS source update, rung 1.5: per-CCD observations with
# noise, the Lindegren+2012 Eq. 66 robust weights, hard exclusion of w < w_min
# from the fit, χ²_al and the DOF, and the self-consistent excess source noise ε_i.
#
# Per source and Monte-Carlo draw k (keyed RNG, so deterministic):
#   x_tc = c_t + n_cal,t + n_tc,   n_cal ~ N(0, σ_cal²) per transit, n_tc ~ N(0, σ_AL²) per CCD
#   (the G23H single-star noise model: per-CCD σ_AL, per-transit σ_cal).
# Iterate: weighted 5p fit with W = w(z)/σ_z², z = R/σ_z, σ_z² = σ_AL² + σ_att² + ε²;
# ε solved from Σ_good w R²/σ_z² = ν = n_good − 5 (ε = 0 if already below).
# Outputs, averaged over draws:
#   UEVA_model = Σ_good R² / (n_good − 5)   (i.e. astrometric_chi2_al/(N−5) · (σ_att² + σ_AL²)),
#   n_good, n_bad, and P(excluded) per transit, which is the AGIS transit-fate probability.
# Exclusions that are not modelled (cosmic rays, attitude glitches, …) enter as a
# per-CCD base rate p_base(G), calibrated on isolated stars (R4 control).

"""
    AGISRobust(; n_draws = 8, n_iter = 6, w_min = 0.2, binary = false,
                 base_G = [6, 8, 10], base_rate = [...])

Rung-1.5 AGIS source update. `binary = true` gives the DR4 convention: weights
are 0 or 1 (`used_by_agis_al`) at the same |z| threshold. `base_G` are the bin
edges of the isolated-star exclusion base rate `base_rate` (one more entry
than edges).
"""
Base.@kwdef struct AGISRobust <: AbstractAGIS
    n_draws::Int = 8
    n_iter::Int = 6
    w_min::Float64 = 0.2
    binary::Bool = false
    base_G::Vector{Float64} = [6.0, 8.0, 10.0]
    base_rate::Vector{Float64} = [0.0267, 0.0061, 0.0100, 0.0134]
end

"""Lindegren et al. (2012) Eq. 66 weight for a normalised residual z."""
function agis_weight(z)
    a = abs(z)
    a <= 2 && return 1.0
    a <= 3 && (t = a - 2; return 1 - 1.773735t^2 + 1.141615t^3)
    return exp(-a / 3)
end

const Z_EXCL = 4.828313737302301      # agis_weight(z) = 0.2: |z| = 3 ln 5

base_rate(ag::AGISRobust, G) = ag.base_rate[searchsortedlast(ag.base_G, G)+1]

"""
    agis_update(ag, tr, c; G, n_ccd, sigma_al, sigma_att, sigma_cal, seed)

Monte-Carlo AGIS source update of per-transit centroids `c` (mas). Returns
(; ueva, n_good, n_bad, n_obs, p_excluded (per transit), epsilon).
"""
function agis_update(ag::AGISRobust, tr::Transits, c::AbstractVector; G, n_ccd::Integer,
                     sigma_al, sigma_att, sigma_cal, seed::Integer = 0)
    return _agis_update(ag, tr, c, n_ccd, true; G, sigma_al, sigma_att, sigma_cal, seed)
end

"""
    agis_update(ag, tr, X::AbstractMatrix; G, sigma_al, sigma_att, sigma_cal, seed)

Per-CCD centroids `X` (n_ccd × T) that already contain the window noise (rung-2
IPD). Only the per-transit calibration noise is added; σ_AL still sets z.
"""
function agis_update(ag::AGISRobust, tr::Transits, X::AbstractMatrix; G, sigma_al, sigma_att, sigma_cal,
                     seed::Integer = 0, chroma = nothing)
    return _agis_update(ag, tr, X, size(X, 1), false; G, sigma_al, sigma_att, sigma_cal, seed, chroma)
end

const SIGMA5D_T = 2.76383                           # yr: time span used to scale the proper-motion errors (EDR3/DR3)
"""γ(G) of the 5p/6p publication criterion σ_5d,max < 1.2 mas γ(G) (Lindegren+2021 §4.4)."""
sigma5d_gamma(G) = 10.0^(0.2 * max(6.0 - G, 0.0, G - 18.0))

function _agis_update(ag::AGISRobust, tr::Transits, c, n_ccd::Integer, add_ccd_noise::Bool;
                      G, sigma_al, sigma_att, sigma_cal, seed::Integer = 0, chroma = nothing)
    T = length(tr)
    A5 = design5(tr)
    A = repeat(A5; inner = (n_ccd, 1))                  # CCD rows, transit-major
    n = T * n_ccd
    # Six-parameter solution (sources fitted with the default colour): the pseudocolour is a sixth unknown whose
    # column is the chromatic coefficient of each observation, dη/dν_eff (mas per µm⁻¹; Lindegren+2021 §3.1).
    npar = 5
    if chroma !== nothing
        A = hcat(A, vec(chroma)); npar = 6             # chroma is n_ccd × T: column-major = transit-major rows
    end
    pb = base_rate(ag, G)
    rng = keyed_rng(seed, :agis)
    p_ex = zeros(T)
    ueva = ngood = eps = 0.0; pc = 0.0
    s5 = 0.0; n5 = 0                                  # σ_5d,max and the number of draws that pass the 5p/6p criterion
    x = zeros(n); R = zeros(n); W = zeros(n); good = falses(n); wv = zeros(n)
    for _ in 1:ag.n_draws
        for t in 1:T
            ncal = sigma_cal * randn(rng)
            for k in 1:n_ccd
                x[(t-1)*n_ccd+k] = add_ccd_noise ? c[t] + ncal + sigma_al * randn(rng) : c[k, t] + ncal
            end
        end
        glitch = rand(rng, n) .< pb                      # unmodelled exclusions (base rate)
        for i in 1:n                                     # NaN = transit not used (window lost to a brighter neighbour)
            isnan(x[i]) && (glitch[i] = true; x[i] = 0.0)
        end
        s2 = sigma_al^2 + sigma_att^2
        ε = 0.0
        good .= .!glitch
        wv .= 1.0
        W .= ifelse.(good, 1 / sqrt(s2), 0.0)
        for _ in 1:ag.n_iter
            β = (A .* W) \ (W .* x)                     # weighted LS (sqrt-weights on rows)
            R .= x .- A * β
            # ε first (on the current good set, with the previous iteration's weights,
            # starting from w = 1), then the weights and exclusions it implies.
            # Excluding before ε has absorbed a large orbital residual would reject
            # every observation of a strong binary at once; and evaluating w(z) at
            # the trial ε makes Q(ε) non-monotone (w z² → 0 for large z), so the
            # solver would return ε = 0 for exactly those stars.
            ε = _solve_eps(R, good, wv, s2, count(good) - npar)
            v = s2 + ε^2
            ng = 0
            for i in 1:n
                z = R[i] / sqrt(v)
                w = ag.binary ? (abs(z) <= Z_EXCL ? 1.0 : 0.0) : agis_weight(z)
                ng += (w >= ag.w_min && !glitch[i])
            end
            ng > npar || break                           # keep the previous set
            for i in 1:n
                z = R[i] / sqrt(v)
                w = ag.binary ? (abs(z) <= Z_EXCL ? 1.0 : 0.0) : agis_weight(z)
                good[i] = w >= ag.w_min && !glitch[i]
                wv[i] = w
                W[i] = good[i] ? sqrt(w / v) : 0.0
            end
        end
        ng = count(good)
        ueva += sum((R[i]^2 for i in 1:n if good[i]); init = 0.0) / (ng - npar)
        # Publication criterion (Lindegren+2021 §4.4): σ_5d,max < 1.2 mas γ(G). σ_5d,max is the longest semi-axis of
        # the scaled 5-d error ellipsoid, K = S C S with S = diag(sin ξ, 1, 1, T/2, T/2) in the order (ϖ, α*, δ, μα*,
        # μδ), ξ = 45°, T = 2.76383 yr (Lindegren+2018 eq. B.1 with the EDR3 time span). C is the formal covariance
        # of this solution, excess noise ε included in the weights.
        let M = A .* W
            C = inv(Symmetric(M' * M + 1e-12I))[1:5, 1:5]
            S = Diagonal([sin(π / 4), 1.0, 1.0, SIGMA5D_T / 2, SIGMA5D_T / 2])
            σ5 = sqrt(maximum(eigvals(Symmetric(S * C * S))))
            s5 += σ5; n5 += σ5 < 1.2 * sigma5d_gamma(G)
        end
        npar == 6 && (pc += ((A .* W) \ (W .* x))[6])
        ngood += ng
        eps += ε
        for t in 1:T, k in 1:n_ccd
            good[(t-1)*n_ccd+k] || (p_ex[t] += 1)
        end
    end
    K = ag.n_draws
    return (; ueva = ueva / K, n_good = ngood / K, n_bad = n - ngood / K, n_obs = n,
            p_excluded = p_ex ./ (K * n_ccd), epsilon = eps / K, pseudocolour = npar == 6 ? pc / K : NaN,
            sigma5d_max = s5 / K, p_five_param = n5 / K)
end

# Σ_good w_i R²/(s2+ε²) = ν for ε ≥ 0 with fixed weights w_i (monotone in ε),
# by bisection on log ε.
function _solve_eps(R, good, wv, s2, ν)
    Q(ε) = (v = s2 + ε^2; sum((wv[i] * R[i]^2 / v for i in eachindex(R) if good[i]); init = 0.0))
    Q(0.0) <= ν && return 0.0
    lo, hi = -6.0, 3.0                                   # log10 ε in mas
    for _ in 1:50
        mid = (lo + hi) / 2
        Q(10^mid) > ν ? (lo = mid) : (hi = mid)
    end
    return 10^((lo + hi) / 2)
end
