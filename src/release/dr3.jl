# Release layer: DR3-style per-source summaries and the G23H single-star
# UEVA model (Octofitter g23h.jl Eqs. D.8/D.9).

"""
    ueva_single(N, NF, sAL, satt, scal; dof = 5) -> (μ, σ)

G23H single-star UEVA expectation and its standard deviation (mas²).
`N` = astrometric_n_good_obs_al, `NF` = astrometric_matched_transits.
"""
function ueva_single(N, NF, sAL, satt, scal; dof = 5.0)
    NAL = N / NF
    μ = NAL / (N - dof) * ((NF - dof) * scal^2 + NF * sAL^2)
    σ = sqrt(2NAL / (N - dof)^2 * (NAL * (NF - dof) * scal^4 + NF * sAL^4 + 2NF * sAL^2 * scal^2))
    return μ, σ
end

"""Observed DR3 UEVA (mas²) from `astrometric_chi2_al`."""
ueva_observed(chi2, N, sAL, satt; dof = 5.0) = chi2 / (N - dof) * (satt^2 + sAL^2)

"""
    ueva_excess(model, tr, centroid; N, NF, sigma_tot = nothing)

N_AL/(N − 5) × (residual statistic of the per-transit centroids), the term
added to the single-star expectation.
"""
ueva_excess(m::TwinModel, tr::Transits, c; N, NF, sigma_tot = nothing) =
    N / NF / (N - 5.0) * residual_stat(m.agis, tr, c; sigma_tot)
