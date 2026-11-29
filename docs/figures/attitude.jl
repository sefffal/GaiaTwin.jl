# Stage 7: attitude. (a) the true along-scan attitude excursion from micro-clanks over two minutes, and the
# reconstruction; (b) the residual left in the attitude, with and without the high-frequency corrective spline;
# (c) the residual a centroid inherits (averaged over its CCD's integration) for three window classes;
# (d) correlation of that residual between AF CCDs of the same transit.
include(joinpath(@__DIR__, "theme.jl"))
c = MicroClanks(seed = 4)
b = clank_block(c, 100)
t = b.t .- b.t[1]
sel = (t .>= 200) .& (t .<= 320)

fig = Figure(size = (1150, 780))
ax = Axis(fig[1, 1:2]; ylabel = "AL attitude (mas)", title = "a  true attitude (micro-clanks) and its reconstruction")
lines!(ax, t[sel], b.theta[sel]; color = :black, label = "true excursion θ")
lines!(ax, t[sel], b.theta[sel] .- b.resid[sel]; color = OI.orange, linestyle = :dash, label = "reconstructed (primary + corrective)")
for (k, (te, J, τ)) in enumerate(b.events)
    tt = te - b.t[1]
    (200 <= tt <= 320 && abs(J) >= 0.3) || continue
    vlines!(ax, [tt]; color = b.detected[k] ? (OI.green, 0.5) : (OI.vermillion, 0.6), linewidth = 1)
end
axislegend(ax; position = :lt, labelsize = 11)
ax2 = Axis(fig[2, 1:2]; xlabel = "time (s)", ylabel = "residual (mas)",
           title = "b  attitude residual (green lines: detected clanks > 0.3 mas; red: missed)")
lines!(ax2, t[sel], b.resid_noqc[sel]; color = (OI.vermillion, 0.8), label = "primary attitude only (EDR3 WC0b)")
lines!(ax2, t[sel], b.resid[sel]; color = OI.blue, label = "with the corrective attitude q_c")
for (k, (te, J, τ)) in enumerate(b.events)
    tt = te - b.t[1]
    (200 <= tt <= 320 && abs(J) >= 0.3) || continue
    vlines!(ax2, [tt]; color = b.detected[k] ? (OI.green, 0.5) : (OI.vermillion, 0.6), linewidth = 1)
end
axislegend(ax2; position = :lb, labelsize = 11)
linkxaxes!(ax, ax2); hidexdecorations!(ax; ticks = false)

R = cached("attitude_ccd") do
    an = AttitudeNoise(c)
    t0 = 1700.0 .+ 300.0 .* rand(Xoshiro(2), 6000)            # random transit times (scan-law days)
    Dict(G => ccd_attitude_residuals(an, t0, G) for G in (15.0, 12.0, 9.5))
end
ax3 = Axis(fig[3, 1]; xlabel = "per-CCD residual (µas)", ylabel = "density", yscale = log10,
           title = "c  residual in a CCD centroid")
for (G, lab, col) in ((15.0, "G 15 (ungated)", OI.blue), (9.5, "G 9.5 (gate 8)", OI.green), (12.0, "G 12 (WC0b, no q_c)", OI.vermillion))
    x = 1e3 .* vec(R[G])
    h = hist!(ax3, filter(v -> abs(v) < 1500, x); bins = range(-1500, 1500; length = 121), normalization = :pdf,
              color = (col, 0.45), strokecolor = col, strokewidth = 1, label = "$lab: rms $(round(Int, sqrt(mean(abs2, x)))) µas",
              fillto = 1e-7)
end
ylims!(ax3, 1e-6, 1); axislegend(ax3; position = :rt, labelsize = 10)
ax4 = Axis(fig[3, 2]; xlabel = "CCD separation (AF columns)", ylabel = "correlation", title = "d  correlation between CCDs of a transit (G 15)", xticks = 1:8)
X = R[15.0]
cors = [mean(cor(X[k, :], X[k+d, :]) for k in 1:9-d) for d in 1:8]
hlines!(ax4, [0.0]; color = :gray70)
scatterlines!(ax4, 1:8, cors; color = :black)
savefig(fig, "attitude_clanks")
@info "rms" [(G, 1e3 * sqrt(mean(abs2, R[G]))) for G in keys(R)] cors[1] 1e3 * sqrt(mean(abs2, vec(mean(X; dims = 1))))
