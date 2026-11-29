# Stage 2: spectra through the Gaia passbands. (a) EDR3 G, BP, RP passbands and the RVS band, with the G-band
# photon weights of a cool and a hot star; (b) DPAC's effective wavenumber ν_eff against T_eff, which sets the image
# shape (chromaticity); (c) G_RVS − G along the main sequence.
include(joinpath(@__DIR__, "theme.jl"))
lib = GTw.sed_library()

fig = Figure(size = (1150, 460))
ax = Axis(fig[1, 1]; xlabel = "wavelength (µm)", ylabel = "throughput / photon weight", title = "a  passbands")
vspan!(ax, 0.846, 0.870; color = (OI.purple, 0.25))
text!(ax, 0.875, 0.03; text = "RVS", align = (:left, :bottom), color = OI.purple, fontsize = 12)
for (p, lab, col) in ((lib.pass_g, "G", :black), (lib.pass_bp, "BP", OI.blue), (lib.pass_rp, "RP", OI.vermillion))
    lines!(ax, lib.fine, p ./ maximum(p); color = col, label = lab, linewidth = 1.5)
end
for (te, ls) in ((3500.0, :dash), (9000.0, :dot))
    gs = unique(lib.logg); idx = findall(==(4.5), lib.logg); i = idx[argmin(abs.(lib.teff[idx] .- te))]
    w = lib.flux[i, :] .* lib.fine .* lib.pass_g; w ./= maximum(w)
    lines!(ax, lib.fine, w; color = :gray40, linestyle = ls, linewidth = 1.5, label = "G photons, $(round(Int, te)) K")
end
xlims!(ax, 0.32, 1.08); ylims!(ax, 0, 1.05)
Legend(fig[2, 1], ax; orientation = :horizontal, nbanks = 2, labelsize = 11)

ax2 = Axis(fig[1, 2]; xlabel = "T_eff (K)", ylabel = "ν_eff (µm⁻¹)", xscale = log10, xticks = [3000, 4000, 6000, 10000],
           title = "b  effective wavenumber")
T = exp.(range(log(2900), log(10000); length = 60))
for (lg, col, lo, hi) in ((4.5, :black, 2900, 10000), (2.5, OI.orange, 3500, 6000))   # the giant grid spans 3500–6000 K
    Tk = filter(t -> lo <= t <= hi, T)
    lines!(ax2, Tk, [nu_eff(t; logg = lg) for t in Tk]; color = col, label = "log g = $lg")
end
hlines!(ax2, [1.43]; color = :gray60, linestyle = :dash)
text!(ax2, 9500, 1.43; text = "default colour", align = (:right, :bottom), fontsize = 11, color = :gray40)
axislegend(ax2; position = :rb, labelsize = 12)

ax3 = Axis(fig[1, 3]; xlabel = "BP − RP", ylabel = "G_RVS − G", title = "c  RVS magnitude on the main sequence")
s = GTw.mist_sequence()
k = findall(x -> 0.0 < x < 3.5, s.MBP .- s.MRP)
grp = s.MG[k] .- s.MRP[k]
lines!(ax3, s.MBP[k] .- s.MRP[k], [grvs_from_g_rp(s.MG[i], s.MRP[i]) - s.MG[i] for i in k]; color = :black)
savefig(fig, "photometry_passbands")
