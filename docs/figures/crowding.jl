# Stage 6: other sources in the target's windows. (a) the real other-field-of-view sources that cross a G = 14.8
# star's AF windows over its DR3-span transits, CCD by CCD; (b) a controlled other-FoV source drifting across one
# transit's nine AF windows: per-CCD centroid pull, loss and truncation; (c) the effect on the real star's transit
# centroids.
include(joinpath(@__DIR__, "theme.jl"))
include(joinpath(@__DIR__, "common_field.jl"))

f = field_target()
teff = 200 * round(teff_of_nu(GTw.nu_eff_from_bprp(f.bp_rp)) / 200)
m = docs_model()
sl = CommandedScanLaw()
uh = GTw.radec_vec(deg2rad(f.target.ra), deg2rad(f.target.dec))
geom = [transit_geometry(sl, uh, f.fov[t], f.t_gaia[t]) for t in eachindex(f.t_gaia)]
ws = cached("crowding_ws") do
    window_scene(sl, field_universe(f.pids), f.target, geom; G = f.G, rng = Xoshiro(1), bright = bright_universe(),
                 onboard = rung2_ref().onboard, exclude = (f.source_id,))
end
n = length(f.tr)
sc = single_scene(f.G, n; teff)
sims = cached("crowding_sims") do
    tg = [g.t0 for g in ws.geom]
    s0 = Threads.@spawn simulate(m, f.tr, sc; seed = 7, fov = f.fov, t_gaia = tg)
    s1 = Threads.@spawn simulate(m, f.tr, sc; seed = 7, fov = f.fov, t_gaia = tg, ccd_sources = ccd_sources(ws, f.G),
                                 gate_lines = ws.gate_lines)
    (; s0 = fetch(s0), s1 = fetch(s1))
end

# (b): a controlled source, 1 mag brighter or 1.5 mag fainter, drifting 1.1″ per CCD across scan, 250 mas along scan
ral = fill(250.0, 9); rac = collect(range(-4400.0, 4400.0; length = 9))
demo = cached("crowding_demo") do
    T1 = Transits([f.tr.jd[1]], [f.tr.psi[1]], [f.tr.plx_factor[1]])
    s1 = single_scene(f.G, 1; teff)
    out = Dict{Symbol,Any}()
    out[:none] = simulate(m, T1, s1; seed = 3, fov = [1])
    for (k, dG, win) in ((:faint, 1.5, false), (:bright_nowin, -1.0, false), (:bright_win, -1.0, true))
        src = [[(; dG, r_al = ral, r_ac = rac, teff = 5000.0, logg = 4.5, fov = 2, smear = 300.0, window = win)]]
        out[k] = simulate(m, T1, s1; seed = 3, fov = [1], ccd_sources = src, gate_lines = fill(NaN, 9, 1))
    end
    out
end

fig = Figure(size = (1150, 820))
# (a) tracks
ax = Axis(fig[1, 1]; xlabel = "across scan (mas)", ylabel = "along scan (mas)",
          title = "a  other-FoV sources in the windows (real DR3 field)")
hw_al, hw_ac = 9 * 58.9, 6 * 176.8          # WC1 window: 18 AL samples, binned over 12 AC pixels
poly!(ax, Rect(-hw_ac, -hw_al, 2hw_ac, 2hw_al); color = (:gray80, 0.6), strokecolor = :gray40, strokewidth = 1)
Gs = Float64[]
for (t, v) in enumerate(ws.sources), s in v
    any(k -> abs(s.r_ac[k]) < 2hw_ac + 1500 && abs(s.r_al[k]) < 2500, 1:9) || continue
    lines!(ax, s.r_ac, s.r_al; color = s.G, colorrange = (13, 21), colormap = :viridis, linewidth = 1.5)
    scatter!(ax, s.r_ac, s.r_al; color = s.G, colorrange = (13, 21), colormap = :viridis, markersize = 5)
    push!(Gs, s.G)
end
Colorbar(fig[1, 2]; colorrange = (13, 21), colormap = :viridis, label = "G")
xlims!(ax, -6500, 6500); ylims!(ax, -2400, 2400)
text!(ax, 0, -hw_al - 60; text = "target window (WC1)", align = (:center, :top), fontsize = 12)

# (b) per-CCD effect of a controlled source
ax2 = Axis(fig[1, 3]; xlabel = "AF CCD", ylabel = "centroid shift (mas)", xticks = 1:9,
           title = "b  one source crossing nine CCDs")
base = demo[:none].ccd_centroid[:, 1]
for (k, lab, col) in ((:faint, "ΔG = +1.5", OI.blue), (:bright_nowin, "ΔG = −1, no window", OI.green),
                      (:bright_win, "ΔG = −1, own window", OI.vermillion))
    d = demo[k].ccd_centroid[:, 1] .- base
    scatterlines!(ax2, 1:9, d; color = col, label = lab, markersize = 8)
    fl = demo[k].ccd_acq_flags[:, 1]
    for c in 1:9
        fl[c] & 0x80 != 0 && text!(ax2, c, 0; text = "lost", color = col, align = (:center, :bottom), fontsize = 11, rotation = π / 2)
        fl[c] & 0x10 != 0 && scatter!(ax2, [c], [d[c]]; color = :white, strokecolor = col, strokewidth = 2, markersize = 12)
    end
end
axislegend(ax2; position = :lt, labelsize = 12)
ax2b = Axis(fig[1, 3]; yaxisposition = :right, ylabel = "source AC offset (mas)", ylabelcolor = :gray50,
            yticklabelcolor = :gray50, xticks = 1:9)
hidexdecorations!(ax2b); hidespines!(ax2b, :l, :b, :t)
lines!(ax2b, 1:9, rac; color = :gray70, linestyle = :dash)

# (c) the real star's transit centroids
ax3 = Axis(fig[2, 1:3]; xlabel = "time (Julian year)", ylabel = "transit centroid change (mas)",
           title = "c  the real field's effect on each transit centroid (same noise, with − without other sources)")
ty = GTw.t_yr(f.tr)
d = sims.s1.centroid .- sims.s0.centroid
has = [!isempty(v) for v in ws.sources]
scatter!(ax3, ty[.!has], d[.!has]; color = :gray60, markersize = 6, label = "no other-FoV source within reach")
scatter!(ax3, ty[has], d[has]; color = C_CONTAM, markersize = 9, label = "other-FoV source within reach")
lost = vec(any(sims.s1.ccd_acq_flags .& 0x80 .!= 0; dims = 1))
any(lost) && scatter!(ax3, ty[lost], d[lost]; color = :transparent, strokecolor = OI.vermillion, strokewidth = 2,
                      markersize = 14, label = "a window lost to a brighter source")
axislegend(ax3; position = :rt, labelsize = 12)
colsize!(fig.layout, 1, Relative(0.5))
savefig(fig, "crowding_windows")
@info "sources crossing" length(Gs) count(has) sum(lost) extrema(d)
