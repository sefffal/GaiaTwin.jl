# The generator's host age and [Fe/H] distributions (truth.jl, "HOST AGE AND [Fe/H]") against GaiaTempest's: 10⁶ draws
# of `draw_log_age` against GaiaTempest's age prior (`GT.age_logprior` of the PhotometricModel default: uniform in
# linear age over `GT.AGE_SPAN_YR`), 10⁶ of `draw_feh` against N(−0.05, 0.22) truncated to the support of GaiaTempest's
# default [Fe/H] prior (one-sample KS statistics and histogram χ²), the span of the draws against the fit's age interim
# (every draw inside it), and `testset_logprior` against the two densities and its normalisation.
#
#   julia +1.12.6 --project=scripts/testset scripts/testset/check_host_age.jl [n = 10^6]
include(joinpath(@__DIR__, "truth.jl"))
using Printf

n = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 10^6
gtgrid = load_isochrone_grid(PATHS.mist)
pm = GT.PhotometricModel(gtgrid; G = 10.0, σG = 0.01, A0_prior = (0.0, 0.1))      # GaiaTempest's defaults
lo, hi = extrema(pm.log_age_prior)
@printf("GaiaTempest age interim and prior span: log age [%.6f, %.6f]; generator GT.AGE_SPAN_YR %s\n", lo, hi,
    GT.AGE_SPAN_YR)
extrema(pm.feh_prior) == FEH_SUPPORT || error("FEH_SUPPORT $FEH_SUPPORT is not GaiaTempest's [Fe/H] prior support " *
    "$(extrema(pm.feh_prior))")

const KS = Distributions.Kolmogorov()
function ks(r, F)
    r = sort(r); m = length(r)
    D = maximum(max(i / m - F(r[i]), F(r[i]) - (i - 1) / m) for i in 1:m)
    return D, 1 - cdf(KS, sqrt(m) * D)
end
function hist_chi2(r, F, edges)
    c = zeros(length(edges) - 1)
    for x in r
        c[clamp(searchsortedlast(edges, x), 1, length(c))] += 1
    end
    ex = length(r) .* [F(edges[k+1]) - F(edges[k]) for k in eachindex(c)]
    ok = ex .> 100
    return sum(abs2, (c[ok] .- ex[ok]) ./ sqrt.(ex[ok])), count(ok)
end

rng = Xoshiro(20261128)
la = [draw_log_age(rng) for _ in 1:n]
fe = [draw_feh(rng) for _ in 1:n]
@printf("age draws: log age in [%.6f, %.6f] (inside the interim: %s); fraction below 10^8 yr %.5f (prior %.5f)\n",
    extrema(la)..., all(x -> lo <= x <= hi, la), count(<(8.0), la) / n, (1e8 - 1e7) / (1.38e10 - 1e7))
Fage(x) = (exp10(x) - exp10(lo)) / (exp10(hi) - exp10(lo))           # the cdf of GaiaTempest's age prior in log age
D, p = ks(la, Fage); χ2, dof = hist_chi2(la, Fage, collect(range(lo, hi; length = 61)))
@printf("age vs GT.age_logprior: KS D %.2e (p %.3f), histogram χ² %.1f / %d bins\n", D, p, χ2, dof)
# the prior's density is GaiaTempest's (to rounding) where it is finite
xs = range(lo, hi; length = 1001)
@printf("max |log density − GT.age_logprior| over the span: %.2e\n",
    maximum(abs(testset_logprior(x, 0.0) - logpdf(FEH_DIST, 0.0) - GT.age_logprior(pm, x)) for x in xs))
D, p = ks(fe, x -> cdf(FEH_DIST, x)); χ2, dof = hist_chi2(fe, x -> cdf(FEH_DIST, x), collect(range(FEH_SUPPORT...; length = 46)))
@printf("[Fe/H] in [%.4f, %.4f]: vs N(−0.05, 0.22) truncated to %s: KS D %.2e (p %.3f), histogram χ² %.1f / %d bins; mean %.4f sd %.4f\n",
    extrema(fe)..., FEH_SUPPORT, D, p, χ2, dof, mean(fe), std(fe))
# normalisation of testset_logprior over (log age, [Fe/H]) by the midpoint rule
nx, ny = 4000, 2000
dx = (hi - lo) / nx; dy = (FEH_SUPPORT[2] - FEH_SUPPORT[1]) / ny
Z = sum(exp(testset_logprior(lo + (i - 0.5) * dx, FEH_SUPPORT[1] + (j - 0.5) * dy)) for i in 1:nx, j in 1:ny) * dx * dy
@printf("∫∫ exp(testset_logprior) = %.6f\n", Z)
