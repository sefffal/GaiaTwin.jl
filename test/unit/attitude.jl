# Attitude layer (src/attitude/scanlaw.jl): geometry on a synthetic scanning law, and, when the commanded
# scanning law is on disk, a regression against GOST forecasts.
using GaiaTwin, Test, Random, Dates
const GA = GaiaTwin

# a synthetic law: spin at the nominal rate about an axis that precesses slowly about the ecliptic-ish pole
function synthetic_law(; days = 1.0)
    t = collect(0.0:10/86400:days) .+ 2000.0
    ra1 = similar(t); dec1 = similar(t); ra2 = similar(t); dec2 = similar(t)
    for (i, ti) in enumerate(t)
        s = (ti - t[1]) * 86400
        θ = deg2rad(45.0); ϕp = 2π * s / (63 * 86400)          # precession on a 45° cone, 63 d period
        z = (sin(θ) * cos(ϕp), sin(θ) * sin(ϕp), cos(θ))
        a = abs(z[3]) < 0.9 ? (0.0, 0.0, 1.0) : (1.0, 0.0, 0.0)
        e1 = GA._unit(GA._cross(a, z)); e2 = GA._cross(z, e1)
        φ = GA.SPIN_RATE * s
        x = GA._add(GA._scale(e1, cos(φ)), GA._scale(e2, sin(φ))); y = GA._cross(z, x)
        f1 = GA._add(GA._scale(x, cos(GA.BASIC_ANGLE / 2)), GA._scale(y, sin(GA.BASIC_ANGLE / 2)))
        f2 = GA._add(GA._scale(x, cos(GA.BASIC_ANGLE / 2)), GA._scale(y, -sin(GA.BASIC_ANGLE / 2)))
        ra1[i], dec1[i] = rad2deg.(GA.vec_radec(f1)); ra2[i], dec2[i] = rad2deg.(GA.vec_radec(f2))
    end
    return GA.CommandedScanLaw(t, ra1, dec1, ra2, dec2)
end

@testset "attitude layer" begin
    sl = synthetic_law()
    A = GA.attitude(sl, 2000.3)
    @test abs(GA._dot(A.x, A.z)) < 1e-12 && abs(GA._dot(A.x, A.y)) < 1e-12
    # the spin is positive about z: a fixed direction's φ decreases at the spin rate
    u = GA._unit(GA._add(A.x, GA._scale(A.z, 0.002)))
    φ1, _ = GA.srs_angles(A, u); φ2, _ = GA.srs_angles(GA.attitude(sl, 2000.3 + 100 / 86400), u)
    @test isapprox((φ1 - φ2) / 100, GA.SPIN_RATE; rtol = 5e-3)        # the synthetic precession adds 0.3 %
    # a star crosses FoV 1, then FoV 2 Γ/ω later
    ta = GA.transit_time(sl, u, 1, 2000.5; window = 0.2)
    tb = GA.transit_time(sl, u, 2, ta + 1.775 / 24; window = 0.02)
    @test isapprox((tb - ta) * 86400, GA.BASIC_ANGLE / GA.SPIN_RATE; rtol = 5e-3)

    # same field of view: focal_offset agrees with project_al of the tangent-plane offset at the attitude's ψ
    g = GA.transit_geometry(sl, u, 1, ta)
    A0 = GA.attitude(sl, g.t0)
    ua = GA.aberrate(u, g.t0)
    e, n = GA._en(ua)
    for (dE, dN) in ((400.0, 0.0), (0.0, -900.0), (1500.0, 2200.0))
        s = GA._unit(GA._add(ua, GA._add(GA._scale(e, dE / GA.MAS_PER_RAD), GA._scale(n, dN / GA.MAS_PER_RAD))))
        ral, rac = GA.focal_offset(A0, ua, 1, s, 1)
        pal, pac = GA.project_al(dE, dN, g.psi)
        tol = 0.01 + 3e-5 * hypot(dE, dN)
        @test isapprox(ral, pal; atol = tol) && isapprox(rac, pac; atol = tol)
    end
    # the other field of view's direction lands on the target, and maps back
    for fov in 1:2
        gt = GA.transit_geometry(sl, u, fov, fov == 1 ? ta : tb)
        At = GA.attitude(sl, gt.t0)
        ral, rac = GA.focal_offset(At, GA.aberrate(u, gt.t0), fov, GA.aberrate(gt.v, gt.t0), 3 - fov)
        @test abs(ral) < 1.0 && abs(rac) < 1.0                       # mas (first-order aberration round trip)
        @test isapprox(acos(clamp(GA._dot(u, gt.v), -1, 1)), GA.BASIC_ANGLE; atol = deg2rad(0.3))
        # the two fields of view drift apart across scan (here 0.4″ per CCD from the precession) and slightly
        # along scan; the offset is zero at the AF7 origin
        r1, c1 = GA.column_offsets(sl, gt, u, gt.v, 3 - fov)
        @test abs(r1[7]) < 1 && abs(c1[7]) < 1
        @test maximum(abs.(diff(r1))) < 30 && 100 < maximum(abs.(diff(c1))) < 2000
    end
    # CCD rows (GOST row boundaries)
    @test GA.ccd_row(deg2rad(-0.06136), 1) == 4 && GA.ccd_row(deg2rad(0.06136), 2) == 4
    @test GA.ccd_row(deg2rad(0.2358), 1) == 1 && GA.ccd_row(deg2rad(-0.3585), 1) == 7
    @test GA.ccd_row(deg2rad(0.45), 1) == 0 && GA.ccd_row(deg2rad(-0.0118), 1) == 0   # off the plane; row gap
    @test GA.zeta_shift(1) == -GA.zeta_shift(2)
end

const SCANLAW = GA.scanlaw_path()
if isfile(SCANLAW)
    @testset "attitude vs GOST (DR3 commanded scanning law)" begin
        sl = GA.CommandedScanLaw(SCANLAW)
        L = readlines(joinpath(@__DIR__, "..", "fixtures", "gost_subset_dr3.csv"))
        h = split(L[1], ','); c(n) = findfirst(x -> occursin(n, x), h)
        dz = Float64[]; dψ = Float64[]; dp = Float64[]; rows = Bool[]; dt = Float64[]
        for l in L[2:end]
            f = split(l, ',')
            u = GA.radec_vec(parse(Float64, f[c("ra_rad")]), parse(Float64, f[c("dec_rad")]))
            utc = DateTime(f[c("ObservationTimeAtGaia")][1:min(end, 23)])
            jd = datetime2julian(utc)
            ttu = utc < DateTime(2015, 7, 1) ? 67.184 : utc < DateTime(2017, 1, 1) ? 68.184 : 69.184
            t = jd - 2455197.5 + ttu / 86400 + 1.550519768e-8 * (jd - 2443144.5)
            fov = occursin("P", f[c("Fov")]) ? 1 : 2
            g = GA.transit_geometry(sl, u, fov, t)
            tr = g.t0 + GA.REF_DT_AF7 / 86400
            A = GA.attitude(sl, tr); ua = GA.aberrate(u, tr)
            _, ζ = GA.field_angles(A, ua, fov)
            push!(dt, (tr - t) * 86400)
            push!(dz, (ζ - parse(Float64, f[c("zeta")])) * GA.MAS_PER_RAD)
            push!(dψ, rem2pi(GA.scan_angle(A, ua) - parse(Float64, f[c("scanAngle")]), RoundNearest) * GA.MAS_PER_RAD)
            push!(dp, GA.parallax_factor_al(u, GA.scan_angle(A, ua), tr) - parse(Float64, f[c("parallaxFactorAlong")]))
            push!(rows, GA.ccd_row(ζ, fov) == parse(Int, f[c("CcdRow")]))
        end
        @test maximum(abs.(dt)) < 0.1                 # s: GOST's reference is 31.13 s before AF7
        @test maximum(abs.(dz)) < 500                 # mas
        @test maximum(abs.(dψ)) < 5000              # 99 % within 0.7″ over 14 339 transits
        @test maximum(abs.(dp)) < 0.02
        @test count(rows) >= length(rows) - 1
    end
else
    @info "Skipping the GOST regression of the attitude layer (no scanning law at $SCANLAW)"
end
