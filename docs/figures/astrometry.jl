# Stage 9: epoch astrometry. A star with a companion, on a real star's transits (DR3-span commanded scan law):
# (a) the measured along-scan transit centroids against the truth; (b) the same on the sky, each transit a 1-D
# constraint perpendicular to its scan; (c) the AGIS source update: per-CCD normalised residuals of a
# single-star five-parameter solution, coloured by the weight AGIS gives them.
include(joinpath(@__DIR__, "theme.jl"))
include(joinpath(@__DIR__, "common_field.jl"))
m = docs_model()
f = field_target()
sl = CommandedScanLaw()
tr, geom = scan_transits(sl, deg2rad(f.target.ra), deg2rad(f.target.dec), sl.t[1], sl.t[end])
fov = [g.fov for g in geom]
n = length(tr)

G, dG = 13.5, 3.0
P, a, e, inc, Ω, ω, T0 = 1.3, 14.0, 0.25, 50.0, 70.0, 40.0, 2016.1
dE, dN = relative_position(GTw.t_yr(tr), P, a, e, inc, Ω, ω, T0)
s = PairScene(G, dG, dE, dN; teff = (5600.0, 3900.0), logg = (4.5, 4.7))
sim = cached("astrometry_sim") do
    simulate(m, tr, s; seed = 21, fov, attitude = AttitudeNoise(MicroClanks(seed = 4)), t_gaia = [g.t0 for g in geom])
end
X = sim.ccd_centroid
cerr = [std(filter(isfinite, X[:, t])) / sqrt(count(isfinite, X[:, t])) for t in 1:n]

fig = Figure(size = (1150, 820))
ty = GTw.t_yr(tr)
ax = Axis(fig[1, 1:2]; xlabel = "time (Julian year)", ylabel = "AL offset from the barycentre (mas)",
          title = "a  transit centroids (window fit, per-CCD noise and attitude residual) against the photocentre")
scatter!(ax, ty, sim.photocentre; color = :transparent, strokecolor = :black, strokewidth = 1.2, markersize = 10, label = "true photocentre")
errorbars!(ax, ty, sim.centroid, cerr; color = C_DATA, whiskerwidth = 4)
scatter!(ax, ty, sim.centroid; color = OI.vermillion, markersize = 6, label = "measured transit centroid")
axislegend(ax; position = :lb, labelsize = 12)

# (b) on the sky
tt = range(2014.56, 2017.42; length = 800)
eE, eN = relative_position(collect(tt), P, a, e, inc, Ω, ω, T0)
β = GTw.beta_f(s) - s.beta_m
ax2 = Axis(fig[2, 1]; xlabel = "Δα* (mas)", ylabel = "Δδ (mas)", aspect = DataAspect(), xreversed = true,
           title = "b  each transit constrains one direction")
lines!(ax2, β .* eE, β .* eN; color = (:black, 0.5))
for t in 1:n
    sψ, cψ = sincos(tr.psi[t])
    ac = β * (dE[t] * cψ - dN[t] * sψ)                              # centre the segment beside the true position
    x0, y0 = sim.centroid[t] * sψ + ac * cψ, sim.centroid[t] * cψ - ac * sψ
    L = 0.9
    lines!(ax2, [x0 - L * cψ, x0 + L * cψ], [y0 + L * sψ, y0 - L * sψ]; color = (fov[t] == 1 ? C_FOV1 : C_FOV2, 0.8), linewidth = 1.5)
end
scatter!(ax2, β .* dE, β .* dN; color = :black, markersize = 4)
limits!(ax2, 5, -5, -4, 4)

# (c) what a single-star (five-parameter) solution of the per-CCD abscissae leaves
σ = median([std(filter(isfinite, X[:, t])) for t in 1:n])     # per-CCD scatter within a transit
A5 = design5(tr)
y = vec(X); A = repeat(A5; inner = (size(X, 1), 1))
ok = isfinite.(y)
β5 = A[ok, :] \ y[ok]
r = reshape(fill(NaN, length(y)), size(X)); r[ok] = y[ok] .- A[ok, :] * β5
rt = [mean(filter(isfinite, r[:, t])) for t in 1:n]
ptrue = sim.photocentre .- A5 * (A5 \ sim.photocentre)
ε = sqrt(max(mean(abs2, filter(isfinite, r)) - σ^2, 0.0))
ax3 = Axis(fig[2, 2]; xlabel = "time (Julian year)", ylabel = "AL residual (mas)",
           title = "c  residuals of a single-star solution")
scatter!(ax3, ty, ptrue; color = :transparent, strokecolor = :black, strokewidth = 1.2, markersize = 10, label = "true photocentre")
scatter!(ax3, ty, rt; color = OI.vermillion, markersize = 6, label = "transit mean of the CCD residuals")
text!(ax3, 0.02, 0.02; space = :relative, text = "per-CCD σ = $(round(σ; digits = 3)) mas, excess noise ε = $(round(ε; digits = 2)) mas",
      fontsize = 12, align = (:left, :bottom))
axislegend(ax3; position = :rt, labelsize = 11)
savefig(fig, "astrometry_epochs")
@info "astrometry" n mean(cerr) σ ε
