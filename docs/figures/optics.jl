# Stage 4: optics. (a, b) the pixel-integrated 2-D PSF of a solar-type star through each telescope; (c) the AL
# line-spread function at three temperatures; (d) AL width and centroid against ν_eff in both fields of view.
include(joinpath(@__DIR__, "theme.jl"))
o = docs_model().optics

fig = Figure(size = (1150, 780))
lab = ("a  FoV 1, 5800 K", "b  FoV 2, 5800 K")
for (k, fov) in enumerate((1, 2))
    p = psf2d(o; fov, ccd = 5, teff = 5800.0, al_pix = 1.0, ac_box = 1.0)
    x = [p.x0 + (i - 1) * p.hx for i in axes(p.v, 1)]; y = [p.y0 + (j - 1) * p.hy for j in axes(p.v, 2)]
    v = Float64.(p.v); v ./= maximum(v)
    ax = Axis(fig[1, k]; xlabel = "along scan (mas)", ylabel = k == 1 ? "across scan (mas)" : "", title = lab[k])
    hm = heatmap!(ax, x, y, log10.(max.(v, 1e-5)); colormap = :inferno, colorrange = (-4, 0))
    xlims!(ax, -600, 600); ylims!(ax, -1800, 1800)
    k == 2 && Colorbar(fig[1, 3], hm; label = "log₁₀ intensity (peak = 1)")
end

g2 = fig[2, 1:3] = GridLayout()
ax = Axis(g2[1, 1]; xlabel = "along scan (mas)", ylabel = "LSF (per AL pixel)", title = "c  AL line-spread function, FoV 1")
for (te, col) in ((3500.0, OI.vermillion), (5800.0, OI.orange), (9000.0, OI.blue))
    x, l = GTw.lsf_al(psf2d(o; fov = 1, ccd = 5, teff = te))
    lines!(ax, x, l; color = col, label = "$(round(Int, te)) K")
end
xlims!(ax, -400, 400); axislegend(ax; position = :rt, labelsize = 12)

teffs = [3200.0, 3600, 4000, 4500, 5000, 5500, 6000, 7000, 8000, 9500]
nus = nu_eff.(teffs)
mom = Dict(f => [lsf_moments(psf2d(o; fov = f, ccd = 5, teff = t)) for t in teffs] for f in (1, 2))
ax2 = Axis(g2[1, 2]; xlabel = "ν_eff (µm⁻¹)", ylabel = "AL FWHM (pixels)", title = "d  AL width (equal in both)")
ax3 = Axis(g2[1, 3]; xlabel = "ν_eff (µm⁻¹)", ylabel = "LSF centroid shift (mas)", title = "e  chromatic shift (opposite signs)")
for (f, col) in ((1, C_FOV1), (2, C_FOV2))
    fw = [m.fwhm for m in mom[f]] ./ 58.9
    c = [m.centroid for m in mom[f]]
    c0 = c[argmin(abs.(nus .- 1.43))]
    scatterlines!(ax2, nus, fw; color = col)
    scatterlines!(ax3, nus, c .- c0; color = col, label = "FoV $f")
end
axislegend(ax3; position = :lb, labelsize = 12)
savefig(fig, "optics_psf")
