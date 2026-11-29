# Stage 5: detector and windows. (a–c) one noisy AF window in each window class; (d) electrons per AF CCD
# against G, with the gate that the flight table selects and the per-sample saturation level.
include(joinpath(@__DIR__, "theme.jl"))
o = docs_model().optics
det = GateTableDetector()
PIX_AL, PIX_AC = GTw.PIX_AL, GTw.PIX_AC
rng = Xoshiro(11)

p = psf2d(o; fov = 1, ccd = 5, teff = 5800.0)
function window(G; ph = (0.2, -0.3))
    geo = GTw.af_geometry(FlightAFWindows(), G)
    N, sat = GTw.exposure(det, G, :AF)
    xs = [((i - 1) - (geo.n_al - 1) / 2 + ph[1]) * PIX_AL for i in 1:geo.n_al]
    ys = [((j - 1) - 5.5 + ph[2]) * PIX_AC for j in 1:12]
    img = [p(x, y) for x in xs, y in ys]
    if geo.kind > 0
        img = sum(img; dims = 2)                       # 1-D: binned over 12 AC pixels on board
    end
    e = N .* img
    noisy = e .+ sqrt.(GTw.sample_var.(Ref(det), img, N)) .* randn(rng, size(e))
    return (; xs, ys, e, noisy = min.(noisy, sat), N, sat, geo)
end

fig = Figure(size = (1150, 760))
w0 = window(11.8)
ax = Axis(fig[1, 1]; xlabel = "AL sample", ylabel = "AC pixel", title = "a  G = 11.8: WC0, 2-D, 18 × 12 pixels", aspect = AxisAspect(18 * 58.9 / (12 * 176.8)))
hm = heatmap!(ax, 1:18, 1:12, w0.noisy ./ 1e3; colormap = :inferno)
Colorbar(fig[1, 2], hm; label = "10³ e⁻ per pixel")
for (k, (G, lab)) in enumerate(((15.0, "b  G = 15: WC1, 18 AL samples"), (19.0, "c  G = 19: WC2, 12 AL samples")))
    w = window(G)
    axk = Axis(fig[1, 2 + k]; xlabel = "AL sample", ylabel = "e⁻ per sample", title = lab)
    barplot!(axk, 1:length(w.e), vec(w.noisy); color = (:gray60, 0.8), gap = 0.1, label = "with noise")
    lines!(axk, 1:length(w.e), vec(w.e); color = :black, label = "expected")
    k == 1 && axislegend(axk; position = :rt, labelsize = 11)
end

Gs = range(5.5, 21; length = 400)
ax4 = Axis(fig[2, 1:2]; xlabel = "G", ylabel = "e⁻ per AF CCD", yscale = log10, title = "d  electrons per AF CCD: gates keep bright stars below saturation")
lines!(ax4, Gs, [GTw.exposure(det, g, :AF)[1] for g in Gs]; color = :black, label = "collected (with gate)")
lines!(ax4, Gs, [10^(0.4 * (GTw.ZP_G - g)) * 4494 * GTw.LINE_S for g in Gs]; color = :gray60, linestyle = :dash, label = "ungated")
axislegend(ax4; position = :rt, labelsize = 11)
ax5 = Axis(fig[2, 3:4]; xlabel = "G", ylabel = "TDI lines integrated", yscale = log2, title = "e  the AF gate table",
           yticks = [16, 128, 256, 512, 1024, 2048, 4494])
lines!(ax5, Gs, [GTw.af_lines(det, g) for g in Gs]; color = OI.blue)
for (gl, gG) in zip(det.gate_lines[2:end], det.gate_G)
    text!(ax5, gG + 0.1, gl; text = "G < $(gG)", fontsize = 10, align = (:left, :bottom))
end
savefig(fig, "detector_windows")
