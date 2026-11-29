# The generator's host initial-mass distribution against GaiaTempest's host prior (`HostMassPrior`, the Kroupa 2001
# IMF): a large sample from each host pool's mass sampler (`draw_host_imf`, truth.jl "HOST IMF") and from the whole
# range, compared with GaiaTempest's production prior (the PhotometricModel default: `HostMassPrior` from the floor of
# GaiaTempest's own alive grid to 8 M☉) truncated to the same range: one-sample KS statistic and the histogram ratio
# in 0.1 dex bins. The pre-change samplers (v2 as built, 41255ff) are checked the same way for comparison.
#
#   julia +1.12.6 --project=scripts/testset scripts/testset/check_host_imf.jl [n = 10^6]
include(joinpath(@__DIR__, "truth.jl"))
using Printf

n = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 10^6
gtgrid = load_isochrone_grid(PATHS.mist)    # GaiaTempest's alive grid: MIST merged with the ultracool table (= merged_grid)
gt = GT.PhotometricModel(gtgrid; G = 10.0, σG = 0.01, A0_prior = (0.0, 0.1)).M_pri_prior   # GaiaTempest's default prior
imf = host_imf(gtgrid)                       # the generator's host IMF
@printf("GaiaTempest prior: [%.4g, %.4g] M☉; generator host IMF: [%.4g, %.4g] M☉\n", minimum(gt), maximum(gt),
    minimum(imf), maximum(imf))

Ftr(x, lo, hi) = (cdf(gt, x) - cdf(gt, lo)) / (cdf(gt, hi) - cdf(gt, lo))
function ks(r, lo, hi)
    r = sort(r); m = length(r)
    return maximum(max(i / m - Ftr(r[i], lo, hi), Ftr(r[i], lo, hi) - (i - 1) / m) for i in 1:m)
end
# histogram ratio: observed counts / expected under the truncated GaiaTempest prior, 0.1 dex bins
function hratio(r, lo, hi)
    e = collect(range(log10(lo), log10(hi); step = 0.1)); e[end] < log10(hi) && push!(e, log10(hi))
    c = zeros(length(e) - 1)
    for x in r
        c[clamp(searchsortedlast(e, log10(x)), 1, length(c))] += 1
    end
    p = [Ftr(exp10(e[k+1]), lo, hi) - Ftr(exp10(e[k]), lo, hi) for k in eachindex(c)]
    ex = length(r) .* p
    ok = ex .> 100
    z = (c[ok] .- ex[ok]) ./ sqrt.(ex[ok])
    return (; ratio = c[ok] ./ ex[ok], chi2 = sum(abs2, z), dof = count(ok), edges = e, ok)
end
function report(name, r, lo, hi)
    D = ks(r, lo, hi); h = hratio(r, lo, hi)
    pks = 1 - cdf(GT_KS, sqrt(length(r)) * D)
    @printf("%-34s [%6.4g, %5.3g]  n %8d  KS D %.2e (√n D %.3f, p %.3f)  hist ratio %.4f-%.4f  χ² %.1f / %d bins\n",
        name, lo, hi, length(r), D, sqrt(length(r)) * D, pks, minimum(h.ratio), maximum(h.ratio), h.chi2, h.dof)
    return (; D, pks, h)
end
const GT_KS = Distributions.Kolmogorov()     # asymptotic distribution of √n D

# the pre-change samplers (41255ff), for comparison
old_mist(rng, lo, hi) = while true
    l = lo + rand(rng) * (hi - lo); m = 10^l
    w = m < 0.5 ? m^(-0.3) : 0.5 * m^(-1.3)
    rand(rng) * (10^lo)^(-0.3) <= w && return m
end
old_wd(rng) = (a1 = 1 - 2.3; (0.83^a1 + rand(rng) * (8.0^a1 - 0.83^a1))^(1 / a1))

rng = Xoshiro(20261128)
pools = (("MIST pool (host_prior)", M_HBURN, min(exp10(gtgrid.log_mass[end]), 8.0)),
         ("low-mass pool (host_prior_low)", 0.01, 0.6),
         ("WD progenitors (host_prior_wd)", 0.83, 8.0),
         ("whole range", minimum(imf), 8.0))
println("-- generator (draw_host_imf with host_imf) vs GaiaTempest HostMassPrior --")
res = [report(nm, [draw_host_imf(rng, imf, lo, hi) for _ in 1:n], lo, hi) for (nm, lo, hi) in pools]
println("-- pre-change generator samplers vs GaiaTempest HostMassPrior --")
report("old MIST pool", [old_mist(rng, log10(M_HBURN), gtgrid.log_mass[end]) for _ in 1:n], M_HBURN,
    exp10(gtgrid.log_mass[end]))
report("old low-mass pool", [old_mist(rng, log10(0.01), log10(0.6)) for _ in 1:n], 0.01, 0.6)
report("old WD progenitors", [old_wd(rng) for _ in 1:n], 0.83, 8.0)
# the whole-range histogram ratio, bin by bin
h = res[end].h
println("-- whole range: observed / expected per 0.1 dex bin (bins with > 100 expected) --")
for (k, j) in enumerate(findall(h.ok))
    @printf("  log10 M %6.2f-%6.2f  %.4f\n", h.edges[j], h.edges[j+1], h.ratio[k])
end
