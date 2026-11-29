# Stage 10: RVS spectra, epoch radial velocities and epoch photometry. (a) DR4-format epoch RVS spectra at two
# magnitudes; (b) a neighbour's dispersed spectrum in the target's RVS window; (c) epoch RVs of a binary from the
# cross-correlation of its composite spectrum, single- and double-lined light; (d) epoch G of the real field star
# of the crowding page, with and without the other field of view.
include(joinpath(@__DIR__, "theme.jl"))
include(joinpath(@__DIR__, "common_field.jl"))
lib = RVSLibrary(); inst = RVSInstrument()
rng = Xoshiro(5)
N(g) = inst.t_exp / 3 * 10^(-0.4 * (g - GTw.ZP_GRVS))           # electrons per RVS CCD
s58 = GTw.library_spectrum(lib, 5800.0, 4.5)
s45 = GTw.library_spectrum(lib, 4500.0, 4.5)

fig = Figure(size = (1150, 800))
ax = Axis(fig[1, 1]; xlabel = "wavelength (nm)", ylabel = "normalised flux + offset", title = "a  DR4 epoch RVS spectrum, 5800 K")
for (k, g) in enumerate((9.0, 12.5))
    sp = dr4_epoch_spectrum(lib, [s58], [12.0], [N(g)]; rng)
    y = hasproperty(sp, :flux) ? sp.flux : sp[1]
    lines!(ax, GTw.DR4_RVS_GRID, y .+ 0.6 * (2 - k); color = k == 1 ? :black : C_DATA, linewidth = 1, label = "G_RVS = $g")
end
axislegend(ax; position = :lb, labelsize = 11)

ax2 = Axis(fig[1, 2]; xlabel = "wavelength (nm)", ylabel = "e⁻ per pixel (×10³)", title = "b  a neighbour 1.2″ along scan in the window")
v_nb = 8.53 * 1200 / 58.9 + 20.0                                 # dispersion shift of its AL offset + its own RV
λ = exp.(GTw.pixel_grid(inst)) ./ 10
t1 = composite_pixels(lib, inst, [s58], [12.0], [3 * N(11.0)])
t2 = composite_pixels(lib, inst, [s45], [v_nb], [3 * N(11.5)])
lines!(ax2, λ, (t1 .+ t2) ./ 1e3; color = :black, label = "window content")
lines!(ax2, λ, t1 ./ 1e3; color = OI.blue, linewidth = 1, label = "target (G_RVS 11)")
lines!(ax2, λ, t2 ./ 1e3; color = C_CONTAM, linewidth = 1, label = "neighbour (G_RVS 11.5)")
axislegend(ax2; position = :lb, labelsize = 11)

# (c) a binary's epoch RVs (CCF with the primary's template), over 30 RVS transits
tyr = sort(2014.6 .+ 2.8 .* rand(Xoshiro(3), 30))
P, a, e, inc, ω, T0, plx = 0.9, 0.012, 0.3, 70.0, 60.0, 2015.5, 20.0
q = 0.75
vv = [orbit_rv(t, P, a, e, inc, ω, T0, plx, q) for t in tyr]
v1 = first.(vv); v2 = last.(vv)
g1 = 11.0
out = Dict{Symbol,Any}()
for (k, dg) in ((:faint, 4.0), (:bright, 1.0))
    comps = [s58, s45]; w = hcat(fill(3 * N(g1), 30), fill(3 * N(g1 + dg), 30))
    rv, σ = rvs_epochs(lib, inst, comps, hcat(v1, v2), w, Xoshiro(9); template = s58)
    out[k] = (; rv, σ)
end
tt = range(2014.6, 17.4 / 5 + 2014.0; length = 600)
ax3 = Axis(fig[2, 1]; xlabel = "time (Julian year)", ylabel = "RV (km s⁻¹)", title = "c  epoch RVs of a binary (q = 0.75)")
lines!(ax3, tt, [orbit_rv(t, P, a, e, inc, ω, T0, plx, q)[1] for t in tt]; color = (:black, 0.5), label = "primary (truth)")
errorbars!(ax3, tyr, out[:faint].rv, out[:faint].σ; color = OI.blue)
scatter!(ax3, tyr, out[:faint].rv; color = OI.blue, markersize = 7, label = "ΔG_RVS = 4: single-lined")
scatter!(ax3, tyr, out[:bright].rv; color = OI.vermillion, markersize = 7, label = "ΔG_RVS = 1: blended lines")
axislegend(ax3; position = :lb, labelsize = 11, nbanks = 2)
xlims!(ax3, 2014.5, 2017.5); ylims!(ax3, -18, 10)

# (d) epoch photometry of the field star of the crowding page
f = field_target()
sims = deserialize(joinpath(CACHE, "crowding_sims.jls"))
ws = deserialize(joinpath(CACHE, "crowding_ws.jls"))
ty = GTw.t_yr(f.tr)
g0 = f.G .- 2.5 .* log10.(sims.s0.g_flux); g1m = f.G .- 2.5 .* log10.(sims.s1.g_flux)
has = [!isempty(v) for v in ws.sources]
ax4 = Axis(fig[2, 2]; xlabel = "time (Julian year)", ylabel = "transit G (mmag, relative)", yreversed = true,
           title = "d  epoch G of the crowding page's star")
scatter!(ax4, ty, 1e3 .* (g0 .- median(g0)); color = :gray60, markersize = 6, label = "target alone")
scatter!(ax4, ty[has], 1e3 .* (g1m[has] .- median(g0)); color = C_CONTAM, markersize = 9, label = "with the other field of view")
axislegend(ax4; position = :lb, labelsize = 11)
savefig(fig, "spectra_rvs")
