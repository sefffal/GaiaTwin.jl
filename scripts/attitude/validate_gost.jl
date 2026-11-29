# Validate GaiaTwin's attitude layer (commanded scanning law) against GOST forecasts: across-scan field angle,
# CCD row, scan angle and the time of GOST's reference point relative to the AF7 crossing.
#   julia --project=scripts scripts/attitude/validate_gost.jl GOST.csv [nmax]
using GaiaTwin, Dates, Statistics, Printf
const G = GaiaTwin
path = ARGS[1]; nmax = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 20000
sl = G.CommandedScanLaw()
lines = readlines(path)
hdr = strip.(split(lines[1], ','))
col(name) = findfirst(h -> occursin(name, h), hdr)
ira, idec, itime, irow, izeta, ipsi, ifov = col("ra_rad"), col("dec_rad"), col("ObservationTimeAtGaia"), col("CcdRow"), col("zeta"), col("scanAngle"), col("Fov")
iplx = col("parallaxFactorAlong")
if ira === nothing
    ira, idec = col("ra[rad]"), col("dec[rad]")
end
function main(lines, ira, idec, itime, irow, izeta, ipsi, ifov, iplx, sl, nmax)
dplx = Float64[]; dz = Float64[]; dpsi = Float64[]; dt = Float64[]; rowok = Int[]; n = 0
step = max(1, (length(lines) - 1) ÷ nmax)
for l in lines[2:step:end]
    f = split(l, ',')
    u = G.radec_vec(parse(Float64, f[ira]), parse(Float64, f[idec]))
    s = f[itime]; utc = DateTime(s[1:min(end, 23)])
    jd = datetime2julian(utc)
    # UTC -> TCB: TT - UTC = 67.184 s (2012-07 .. 2015-06), 68.184 s (to 2016-12), 69.184 s after; TCB - TT = L_B (JD - 2443144.5) d
    ttu = utc < DateTime(2015, 7, 1) ? 67.184 : utc < DateTime(2017, 1, 1) ? 68.184 : 69.184
    t = jd - 2455197.5 + ttu / 86400 + 1.550519768e-8 * (jd - 2443144.5)
    G.covers(sl, t - 0.03) && G.covers(sl, t + 0.03) || continue
    fov = occursin("FovP", f[ifov]) || occursin("FoVP", f[ifov]) ? 1 : 2
    g = try G.transit_geometry(sl, u, fov, t) catch; continue end
    push!(dt, (g.t0 - t) * 86400)
    # at GOST's reference time (GAIATWIN constant REF_DT_AF7 before the AF7 crossing)
    tr = g.t0 + G.REF_DT_AF7 / 86400
    A = G.attitude(sl, tr); ua = G.aberrate(u, tr)
    _, ζr = G.field_angles(A, ua, fov)
    push!(dz, (ζr - parse(Float64, f[izeta])) * G.MAS_PER_RAD / 1000)
    push!(dpsi, rad2deg(rem2pi(G.scan_angle(A, ua) - parse(Float64, f[ipsi]), RoundNearest)) * 3600)
    push!(rowok, G.ccd_row(ζr, fov) == parse(Int, f[irow]))
    push!(dplx, G.parallax_factor_al(u, G.scan_angle(A, ua), tr) - parse(Float64, f[iplx]))
    n += 1
end
return n, dt, dz, dpsi, rowok, dplx
end
n, dt, dz, dpsi, rowok, dplx = main(lines, ira, idec, itime, irow, izeta, ipsi, ifov, iplx, sl, nmax)
q(x) = join([@sprintf("%.2f", quantile(x, p)) for p in (0.01, 0.16, 0.5, 0.84, 0.99)], " ")
println("transits compared: $n")
println("t(AF7 crossing) − t(GOST) [s]  1/16/50/84/99%: ", q(dt))
println("at the reference time: ζ − ζ_GOST [arcsec]                         : ", q(dz))
println("ψ − ψ_GOST [arcsec]                         : ", q(dpsi))
println("CCD row agrees: ", round(mean(rowok), digits = 4))
println("AL parallax factor − GOST                  : ", q(dplx))
