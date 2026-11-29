# Stage 3: the scanning law. (a) the focal plane in field angles for both fields of view; (b) one star's transits
# over the DR3 span: scan angle and along-scan parallax factor; (c) the number of field-of-view transits over the sky.
include(joinpath(@__DIR__, "theme.jl"))
include(joinpath(@__DIR__, "common_field.jl"))
using Base.Threads: @threads

sl = CommandedScanLaw()
f = field_target()
t1, t2 = sl.t[1], sl.t[end]

# (c) transits over the sky, on a Fibonacci grid, in ecliptic coordinates
counts = cached("scanning_skycounts") do
    N = 12000
    ε = deg2rad(23.4392911)
    lam = zeros(N); bet = zeros(N); n = zeros(Int, N)
    @threads for i in 1:N
        z = 1 - 2 * (i - 0.5) / N; φ = mod(i * π * (3 - sqrt(5)), 2π)
        r = sqrt(1 - z^2)
        xe, ye, ze = r * cos(φ), r * sin(φ), z                       # ecliptic unit vector
        x, y, zz = xe, ye * cos(ε) - ze * sin(ε), ye * sin(ε) + ze * cos(ε)   # → ICRS
        ra, dec = mod(atan(y, x), 2π), asin(zz)
        tr, _ = scan_transits(sl, ra, dec, t1, t2)
        lam[i] = φ; bet[i] = asin(z); n[i] = length(tr)
    end
    (; lam, bet, n)
end

# (b) the target's transits computed from the attitude
tr, geom = scan_transits(sl, deg2rad(f.target.ra), deg2rad(f.target.dec), t1, t2)

fig = Figure(size = (1150, 820))
# (a) focal plane
ax = Axis(fig[1, 1]; xlabel = "along-scan field angle η (deg)", limits = ((-0.66, 0.82), nothing), ylabel = "ζ in FoV 1 (deg)",
          title = "a  focal plane (both fields of view)", aspect = DataAspect())
ηrate = rad2deg(GTw.SPIN_RATE)        # deg s⁻¹
labs = String.(collect(GTw.FP_COLUMNS))
for c in eachindex(GTw.FP_COLUMNS), r in 1:7
    (c >= 14 && r < 4) && continue                                   # RVS: rows 4–7 only
    η = -GTw.column_dt(c) * ηrate                                    # a star crosses SM first: largest η first
    ζ = rad2deg(GTw.ROW4_ZETA_FOV1 - (r - 4) * GTw.ROW_PITCH)
    col = c <= 2 ? OI.sky : c <= 11 ? :gray75 : c <= 13 ? OI.orange : OI.purple
    w = 0.85 * GTw.CCD_DT * ηrate; h = 2 * rad2deg(GTw.ROW_HALF)
    poly!(ax, Rect(η - w / 2, ζ - h / 2, w, h); color = (col, 0.7), strokecolor = :gray30, strokewidth = 0.5)
    r == 7 && text!(ax, η, ζ - h / 2 - 0.01; text = labs[c], rotation = π / 2, align = (:right, :center), fontsize = 9)
    c == 1 && text!(ax, η + w / 2 + 0.015, ζ; text = "row $r", align = (:left, :center), fontsize = 9)
end
ζ1, ζ2 = 0.0, -rad2deg(GTw.ZETA_FOV_OFFSET)
scatter!(ax, [0.0, 0.0], [ζ1, ζ2]; color = [C_FOV1, C_FOV2], markersize = 12, marker = :xcross)
text!(ax, 0.02, ζ1; text = "FoV 1 origin", color = C_FOV1, align = (:left, :center), fontsize = 11)
text!(ax, 0.02, ζ2; text = "FoV 2 origin", color = C_FOV2, align = (:left, :center), fontsize = 11)
arrows2d!(ax, [0.55], [0.42], [-0.3], [0.0]; color = :black)
text!(ax, 0.40, 0.44; text = "star motion", align = (:center, :bottom), fontsize = 11)
ylims!(ax, -0.62, 0.5)

# (b) scan angle and parallax factor
ty = GTw.t_yr(tr)
fv = [g.fov for g in geom]
ax2 = Axis(fig[1, 2]; ylabel = "scan angle ψ (deg)", title = "b  transits of one star (DR3 span)")
ax3 = Axis(fig[2, 2]; xlabel = "time (Julian year)", ylabel = "AL parallax factor")
for (k, col, lab) in ((1, C_FOV1, "FoV 1"), (2, C_FOV2, "FoV 2"))
    s = fv .== k
    kw = k == 1 ? (; color = :transparent, strokecolor = col, strokewidth = 1.5, markersize = 11) : (; color = col, markersize = 6)
    scatter!(ax2, ty[s], rad2deg.(tr.psi[s]); label = lab, kw...)
    scatter!(ax3, ty[s], tr.plx_factor[s]; kw...)
end
axislegend(ax2; position = :lt, labelsize = 12)
linkxaxes!(ax2, ax3); hidexdecorations!(ax2; grid = false, ticks = false)

# (c) the sky
function hammer(l, b)
    l = mod(l + π, 2π) - π
    d = sqrt(1 + cos(b) * cos(l / 2))
    return -2sqrt(2) * cos(b) * sin(l / 2) / d, sqrt(2) * sin(b) / d
end
xy = hammer.(counts.lam, counts.bet)
ax4 = Axis(fig[2, 1]; aspect = DataAspect(), title = "c  field-of-view transits, DR3-span commanded law (ecliptic)")
hidedecorations!(ax4); hidespines!(ax4)
sc = scatter!(ax4, first.(xy), last.(xy); color = counts.n, colormap = :magma, markersize = 4.5, colorrange = (10, 90))
Colorbar(fig[2, 1][1, 2], sc; label = "transits", height = Relative(0.6))
colsize!(fig.layout, 1, Relative(0.55))
savefig(fig, "scanning_law")
@info "transits" length(tr) length(f.tr) extrema(counts.n) median(counts.n)
