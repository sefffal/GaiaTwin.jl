# Stage 1: a system. Its components on the MIST main sequence, their PHOENIX spectra, and the orbit's relative,
# primary and photocentre paths over the DR4 baseline.
include(joinpath(@__DIR__, "theme.jl"))

plx = 25.0                               # mas (40 pc)
G, dG = 9.0, 2.5                         # catalogue G of the blend, contrast
ph = pair_photometry(G, dG, plx)
s = mist_sequence = GTw.mist_sequence()
lib = GTw.sed_library()

fig = Figure(size = (1100, 440))
ax1 = Axis(fig[1, 1]; xlabel = "BP − RP", ylabel = "M_G", yreversed = true, title = "a  MIST main sequence ([Fe/H] = 0)")
lines!(ax1, s.MBP .- s.MRP, s.MG; color = :gray60)
μ = -5log10(plx / 100)
for (c, lab, col) in ((ph.primary, "primary", OI.blue), (ph.secondary, "secondary", OI.vermillion))
    scatter!(ax1, [c.BP - c.RP], [c.G - μ]; color = col, markersize = 12, label = "$lab: $(round(Int, c.teff)) K, $(round(c.mass; digits = 2)) M⊙")
end
f1 = 10^(-0.4ph.primary.BP) + 10^(-0.4ph.secondary.BP); f2 = 10^(-0.4ph.primary.RP) + 10^(-0.4ph.secondary.RP)
scatter!(ax1, [-2.5log10(f1) + 2.5log10(f2)], [G - μ]; color = :black, marker = :xcross, markersize = 12, label = "unresolved blend")
axislegend(ax1; position = :lb, labelsize = 12)
xlims!(ax1, 0.2, 3.2); ylims!(ax1, 11, 1)

ax2 = Axis(fig[1, 2]; xlabel = "wavelength (µm)", ylabel = "F_λ (normalised)", title = "b  PHOENIX-ACES spectra")
for (c, col) in ((ph.primary, OI.blue), (ph.secondary, OI.vermillion))
    gs = unique(lib.logg); g = gs[argmin(abs.(gs .- c.logg))]
    idx = findall(==(g), lib.logg); i = idx[argmin(abs.(lib.teff[idx] .- c.teff))]
    f = lib.flux[i, :]; f = f ./ maximum(f)
    lines!(ax2, lib.fine, f; color = col, label = "$(round(Int, lib.teff[i])) K, log g $(lib.logg[i])")
end
axislegend(ax2; position = :rb, labelsize = 12)
xlims!(ax2, 0.32, 1.08)

# orbit: P = 4 yr, a = 40 mas relative, over the DR4 span
P, a, e, inc, Ω, ω, T0 = 4.0, 40.0, 0.35, 55.0, 30.0, 110.0, 2016.3
t = range(2014.56, 2020.05; length = 600)
dE, dN = relative_position(collect(t), P, a, e, inc, Ω, ω, T0)
sc = PairScene(G, dG, dE, dN)
β = GTw.beta_f(sc); bm = sc.beta_m
ax3 = Axis(fig[1, 3]; xlabel = "Δα* (mas)", ylabel = "Δδ (mas)", aspect = DataAspect(), xreversed = true,
           title = "c  orbit about the barycentre")
lines!(ax3, dE, dN; color = OI.vermillion, label = "secondary − primary")
lines!(ax3, -bm .* dE, -bm .* dN; color = OI.blue, label = "primary")
lines!(ax3, (β - bm) .* dE, (β - bm) .* dN; color = :black, label = "photocentre")
scatter!(ax3, [0.0], [0.0]; color = :black, marker = :cross, markersize = 10)
Legend(fig[2, 3], ax3; orientation = :horizontal, labelsize = 12, nbanks = 2)
savefig(fig, "sources_system")
