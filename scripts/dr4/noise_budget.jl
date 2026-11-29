# DR4 first pass, step 2: per-transit noise budget of single stars from the per-CCD epoch astrometry.
# Reads the plain export of the DR4 epoch reader (thread "Build the DR4 epoch-data reader"); no GaiaTempest needed.
#
#   julia --project=scripts scripts/dr4/noise_budget.jl <ccd.arrow> <transit.arrow> <out.csv> [ids.txt]
#
# Columns used; the raw prerelease names in brackets are accepted too:
#   ccd table      source_id, transit_id, ccd (1-9 = AF1-AF9; 0 = sky mapper, ignored), obs_time_yr [obs_time_tcb, ns
#                  from 2010.0], scan_pos_angle_deg [scan_pos_angle], centroid_pos_al_mas [centroid_pos_al],
#                  centroid_pos_error_al_mas [centroid_pos_error_al], used_by_agis_al, colour_factor_al (optional)
#   transit table  source_id, transit_id, parallax_factor_al, fov, g_mag
# Per source: weighted five-parameter fit (plus the colour term when colour_factor_al is present) to the CCD
# observations AGIS used; then
#   formal     median published per-CCD error
#   sd_ccd     robust scatter of the per-CCD residuals
#   sd_within  robust scatter of the CCDs about their own transit mean (error that differs between CCDs)
#   sd_transit robust scatter of the transit means
#   sd_common  sqrt(sd_transit^2 - sd_within^2 / n_ccd): error COMMON to the CCDs of a transit
#   rho        sd_common^2 / (sd_common^2 + sd_within^2): correlation between CCDs of one transit
# rho near 0 = independent per-CCD errors (optimistic per-transit error sd_within / 3); rho near 1 = calibration
# and attitude errors common to the transit (the pessimistic DR4 default chosen on 2026-11-16).
# Single stars only: an orbit or a blend also appears as common-mode error.
using Arrow, Statistics, LinearAlgebra, Printf
col(t, names...) = (for n in names; n in propertynames(t) && return collect(getproperty(t, n)); end; error("none of $(names) in the table"))
has(t, n) = n in propertynames(t)
mad(x) = 1.4826 * median(abs.(x .- median(x)))
fl(x) = Float64.(coalesce.(x, NaN))                       # missing -> NaN (unused or failed observations)
C = Arrow.Table(ARGS[1]); T = Arrow.Table(ARGS[2])
sid = Int64.(col(C, :source_id)); tid = Int64.(col(C, :transit_id)); ccd = Int.(col(C, :ccd))
tyr = has(C, :obs_time_yr) ? fl(col(C, :obs_time_yr)) : 2010.0 .+ fl(col(C, :obs_time_tcb)) ./ (365.25 * 86400e9)
psi = deg2rad.(fl(col(C, :scan_pos_angle_deg, :scan_pos_angle)))
y = fl(col(C, :centroid_pos_al_mas, :centroid_pos_al)); e = fl(col(C, :centroid_pos_error_al_mas, :centroid_pos_error_al))
used = Bool.(coalesce.(col(C, :used_by_agis_al), false)); cf = has(C, :colour_factor_al) ? fl(col(C, :colour_factor_al)) : nothing
tkey = Dict((Int64(a), Int64(b)) => k for (k, (a, b)) in enumerate(zip(col(T, :source_id), col(T, :transit_id))))
plx = fl(col(T, :parallax_factor_al)); gmag = fl(col(T, :g_mag))
ids = length(ARGS) >= 4 ? Set(parse.(Int64, filter(!isempty, readlines(ARGS[4])))) : Set(sid)
io = open(ARGS[3], "w")
println(io, "source_id,G,n_transits,n_ccd_used,frac_used,formal,sd_ccd,sd_within,sd_transit,sd_common,rho,per_transit_total,per_transit_if_independent,uwe")
@printf("%-20s %6s %5s %6s | %7s %7s %7s %7s %7s %5s | %s\n", "source", "G", "ntr", "used", "formal", "sd_ccd", "within", "transit", "common", "rho", "per-transit total / if independent (mas)")
for s in sort(collect(ids))
    all_ = findall(i -> sid[i] == s && 1 <= ccd[i] <= 9 && haskey(tkey, (s, tid[i])), eachindex(sid))
    I = [i for i in all_ if used[i] && isfinite(y[i]) && isfinite(e[i]) && e[i] > 0 && isfinite(psi[i]) && isfinite(tyr[i]) && isfinite(plx[tkey[(s, tid[i])]]) && (cf === nothing || isfinite(cf[i]))]
    length(I) < 60 && continue
    k = [tkey[(s, tid[i])] for i in I]
    t0 = mean(tyr[I]); dt = tyr[I] .- t0
    A = hcat(sin.(psi[I]), cos.(psi[I]), plx[k], dt .* sin.(psi[I]), dt .* cos.(psi[I]))
    cf === nothing || (A = hcat(A, cf[I]))
    w = 1 ./ e[I]
    β = (A .* w) \ (y[I] .* w)
    r = y[I] .- A * β
    # robust re-fit once without 5-sigma outliers (blunders must not set the budget)
    keep = abs.(r) .< 5 * mad(r)
    β = (A[keep, :] .* w[keep]) \ (y[I][keep] .* w[keep]); r = y[I] .- A * β
    tr = tid[I]; ut = unique(tr)
    means = Float64[]; within = Float64[]; nper = Int[]
    for u in ut
        j = findall(q -> tr[q] == u && keep[q], eachindex(tr)); length(j) >= 4 || continue
        m = mean(r[j]); push!(means, m); append!(within, r[j] .- m); push!(nper, length(j))
    end
    length(means) < 10 && continue
    nb = mean(nper)
    sdw = mad(within) * sqrt(nb / (nb - 1))                 # the transit mean was removed from nb values
    sdt = mad(means)
    sdc = sqrt(max(sdt^2 - sdw^2 / nb, 0.0))
    ρ = sdc^2 / (sdc^2 + sdw^2)
    G = median(gmag[unique(k)])
    uwe = sqrt(sum(abs2, r[keep] .* w[keep]) / (count(keep) - size(A, 2)))
    row = (s, G, length(means), length(I), length(I) / length(all_), median(e[I]), mad(r[keep]), sdw, sdt, sdc, ρ, sqrt(sdc^2 + sdw^2 / nb), sdw / sqrt(nb), uwe)
    println(io, join(row, ','))
    @printf("%-20d %6.2f %5d %6d | %7.3f %7.3f %7.3f %7.3f %7.3f %5.2f | %.3f / %.3f\n", s, G, length(means), length(I), row[6], row[7], sdw, sdt, sdc, ρ, row[12], row[13])
end
close(io)
