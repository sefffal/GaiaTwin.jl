# Stage 1b: the source universe. (a) the full-sky Gaia DR3 G < 13 universe that supplies gates; (b) one patch in the
# other field of view of a transit: real DR3 sources where they were fetched, synthetic sources elsewhere; (c) the
# magnitude distribution of the two in the fetched disc.
include(joinpath(@__DIR__, "theme.jl"))
include(joinpath(@__DIR__, "common_field.jl"))

f = field_target()
O = Arrow.Table(joinpath(PREP, "ofov_dr3span_pilot.arrow"))
S = Arrow.Table(joinpath(PREP, "scanlaw_v3_dr3span.arrow"))
# the transit of this star with the most real sources in its other-FoV patch
cnt = Dict{Int,Int}(); for p in O.pid; cnt[Int(p)] = get(cnt, Int(p), 0) + 1; end
pid = argmax(p -> get(cnt, p, 0), f.pids)
ra0, dec0 = S.ofov_ra[pid+1], S.ofov_dec[pid+1]
rr = findall(==(pid), O.pid)
real = gaia_universe((; source_id = O.source_id[rr], ra = O.ra[rr], dec = O.dec[rr], pmra = O.pmra[rr], pmdec = O.pmdec[rr],
                      phot_g_mean_mag = O.phot_g_mean_mag[rr], bp_rp = O.bp_rp[rr], phot_rp_mean_mag = O.phot_rp_mean_mag[rr]))
# local density of the real sources at G < 21 within 20″ sets the synthetic density
sep(ra, dec) = 3600 * rad2deg(acos(clamp(sum(GTw.radec_vec(deg2rad(ra), deg2rad(dec)) .* GTw.radec_vec(deg2rad(ra0), deg2rad(dec0))), -1, 1)))
in20 = [sep(real.ra[i] |> rad2deg, real.dec[i] |> rad2deg) < 20 for i in eachindex(real.G)]
ρ = count(in20 .& (real.G .< 21)) / (π * (20 / 3600)^2)
syn = synthetic_universe(Xoshiro(1), deg2rad(ra0), deg2rad(dec0), deg2rad(120 / 3600); density = ρ, G_min = 13.0, G_max = 21.0,
                         teff = [3500.0, 4500.0, 5500.0, 6500.0])
keep = [(d = sep(rad2deg(syn.ra[i]), rad2deg(syn.dec[i])); !(d < 20 || (d < 80 && syn.G[i] < 18))) for i in eachindex(syn.G)]

fig = Figure(size = (1150, 470))
# (a) all-sky
B = Arrow.Table(BRIGHT)
idx = 1:7:length(B.ra)
ε = deg2rad(62.87175); αG, δG, lΩ = deg2rad(192.85948), deg2rad(27.12825), deg2rad(122.93192)
function galactic(ra, dec)
    α, δ = deg2rad(ra), deg2rad(dec)
    b = asin(sin(δ) * sin(δG) + cos(δ) * cos(δG) * cos(α - αG))
    l = lΩ - atan(cos(δ) * sin(α - αG), sin(δ) * cos(δG) - cos(δ) * sin(δG) * cos(α - αG))
    return l, b
end
function hammer(l, b)
    l = mod(l + π, 2π) - π
    d = sqrt(1 + cos(b) * cos(l / 2))
    return -2sqrt(2) * cos(b) * sin(l / 2) / d, sqrt(2) * sin(b) / d
end
xy = [hammer(galactic(B.ra[i], B.dec[i])...) for i in idx]
ax = Axis(fig[1, 1]; aspect = DataAspect(), title = "a  Gaia DR3 G < 13 (gates), Galactic")
hidedecorations!(ax); hidespines!(ax)
scatter!(ax, first.(xy), last.(xy); color = (:black, 0.04), markersize = 1.2)

# (b) the patch
function tangent(ra, dec)
    u = GTw.radec_vec(deg2rad(ra), deg2rad(dec)); c = GTw.radec_vec(deg2rad(ra0), deg2rad(dec0))
    e, n = GTw._en(c); s = sum(u .* c)
    return 3600 * rad2deg(sum(u .* e) / s), 3600 * rad2deg(sum(u .* n) / s)
end
ax2 = Axis(fig[1, 2]; xlabel = "Δα* (″)", ylabel = "Δδ (″)", aspect = DataAspect(), xreversed = true,
           title = "b  an other-FoV patch: real and synthetic")
pr = [tangent(rad2deg(real.ra[i]), rad2deg(real.dec[i])) for i in eachindex(real.G)]
ps = [tangent(rad2deg(syn.ra[i]), rad2deg(syn.dec[i])) for i in findall(keep)]
msz(G) = 2 + 1.6 * max(21.5 - G, 0)
scatter!(ax2, first.(ps), last.(ps); markersize = msz.(syn.G[keep]), color = (OI.sky, 0.8), label = "synthetic")
scatter!(ax2, first.(pr), last.(pr); markersize = msz.(real.G), color = (OI.vermillion, 0.9), label = "Gaia DR3")
for (r, lab) in ((20, "20″: all G"), (80, "80″: G < 18"))
    lines!(ax2, r .* cos.(range(0, 2π; length = 200)), r .* sin.(range(0, 2π; length = 200)); color = :gray40, linewidth = 1)
    text!(ax2, -r * 0.71, r * 0.71; text = lab, fontsize = 10, align = (:left, :bottom))
end
limits!(ax2, 110, -110, -110, 110)
axislegend(ax2; position = :lb, labelsize = 11)

ax3 = Axis(fig[1, 3]; xlabel = "G", ylabel = "sources per 0.5 mag in 20″", title = "c  magnitudes within 20″")
bins = 12:0.5:21.5
syn20 = [sep(rad2deg(syn.ra[i]), rad2deg(syn.dec[i])) < 20 for i in eachindex(syn.G)]
stephist!(ax3, real.G[in20]; bins, color = OI.vermillion, label = "Gaia DR3")
stephist!(ax3, syn.G[syn20]; bins, color = OI.sky, label = "synthetic (same density)")
axislegend(ax3; position = :lt, labelsize = 11)
savefig(fig, "sources_universe")
@info "patch" pid length(real.G) count(in20) ρ count(keep)
