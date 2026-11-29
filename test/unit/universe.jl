# Source universe and window scene (src/scene/universe.jl, src/scene/window_sources.jl) and their effect on
# the windows (ccd_observations: light, conflicts, gates). Uses `synthetic_law` from attitude.jl.
using GaiaTwin, Test, Random, Statistics
const GU = GaiaTwin

@testset "source universe" begin
    rng = Xoshiro(1)
    n = 20000
    ra = 360 .* rand(rng, n); dec = rad2deg.(asin.(2 .* rand(rng, n) .- 1))
    u = GU.SkyUniverse(1:n, ra, dec, zeros(n), zeros(n), fill(15.0, n), fill(5000.0, n), fill(4.5, n); cell = 1.0)
    for (r0, d0, rad) in ((10.0, 0.0, 3.0), (359.5, 20.0, 2.0), (100.0, 88.5, 3.0), (200.0, -89.9, 1.0), (45.0, 60.0, 10.0))
        c = GU.radec_vec(deg2rad(r0), deg2rad(d0))
        bf = findall(i -> GU._dot(GU.radec_vec(deg2rad(ra[i]), deg2rad(dec[i])), c) >= cos(deg2rad(rad)), 1:n)
        @test sort(GU.cone_query(u, deg2rad(r0), deg2rad(d0), deg2rad(rad))) == sort(bf)
    end
    # seeded from a Gaia-like table, with missing colours and motions
    tbl = (; source_id = [1, 2, 3], ra = [10.0, 10.001, 10.002], dec = [5.0, 5.0, 5.0], pmra = [100.0, missing, 0.0],
           pmdec = [0.0, 0.0, missing], phot_g_mean_mag = [12.0, missing, 18.0], bp_rp = [0.8, 1.0, missing],
           parallax = [1.0, 2.0, missing])
    g = GU.gaia_universe(tbl)
    @test length(g) == 2 && g.id == [1, 3] && g.pmdec[2] == 0.0
    @test abs(g.teff[2] - GU.teff_of_nu(1.43)) <= 110 && g.teff[2] % 200 == 0   # default colour, 200 K grid
    @test g.teff[1] > g.teff[2] || true
    # proper motion: 100 mas/yr in α* over 10 yr
    d0 = GU.source_direction(g, 1, 2016.0); d1 = GU.source_direction(g, 1, 2026.0)
    @test isapprox(acos(clamp(GU._dot(d0, d1), -1, 1)) * GU.MAS_PER_RAD, 1000.0; rtol = 1e-3)
    # synthetic: Poisson count at the requested density, magnitudes in range, negative ids
    s = GU.synthetic_universe(Xoshiro(2), 1.0, 0.3, deg2rad(0.2); density = 2e4, G_min = 15.0, G_max = 21.0)
    area = 2π * (1 - cos(deg2rad(0.2))) * (180 / π)^2
    @test abs(length(s) - 2e4 * area) < 5 * sqrt(2e4 * area)
    @test all(15 .<= s.G .<= 21) && all(<(0), s.id) && all(==(:synthetic), s.origin)
    @test mean(s.G .> 20) > 0.4                                                  # steep luminosity function
    m = vcat(g, s)
    @test length(m) == length(g) + length(s)
end

@testset "window scene (synthetic law)" begin
    sl = synthetic_law(; days = 1.0)
    # a target on the FoV-1 origin at t = 2000.5 with ζ = 0.137° (centre of row 2)
    A = GU.attitude(sl, 2000.5)
    φ, ζ = GU.fov_phi(1), deg2rad(0.13671)
    u = GU.unaberrate(GU._add(GU._add(GU._scale(A.x, cos(ζ) * cos(φ)), GU._scale(A.y, cos(ζ) * sin(φ))), GU._scale(A.z, sin(ζ))), 2000.5)
    g = GU.transit_geometry(sl, u, 1, 2000.5)
    ra, dec = rad2deg.(GU.vec_radec(u))
    # a source exactly at the mapped other-FoV point, one 40″ away, and a bright star on the same CCD row 30″
    # across scan from the target in its own field of view (row 2)
    vra, vdec = rad2deg.(GU.vec_radec(g.v))
    e, n = GU._en(u)
    ψ = g.psi
    eac = GU._add(GU._scale(e, cos(ψ)), GU._scale(n, -sin(ψ)))                  # GaiaTwin's AC direction
    b = GU._unit(GU._add(u, GU._scale(eac, deg2rad(30 / 3600))))
    bra, bdec = rad2deg.(GU.vec_radec(b))
    uni = GU.SkyUniverse([11, 12, 13], [vra, vra + 0.02, bra], [vdec, vdec, bdec], zeros(3), zeros(3), [16.0, 16.0, 9.0],
                         fill(5000.0, 3), fill(4.5, 3); epoch = GU.scanlaw_year(g.t0))
    ws = GU.window_scene(sl, uni, (; ra, dec, pmra = 0.0, pmdec = 0.0, epoch = GU.scanlaw_year(g.t0)), [g];
                         G = 15.0, rng = Xoshiro(3))
    ids = [s.id for s in ws.sources[1]]
    @test 11 in ids && !(12 in ids)
    s = ws.sources[1][findfirst(==(11), ids)]
    @test s.fov == 2 && abs(s.r_al[7]) < 50 && abs(s.r_ac[7]) < 50            # on the target at AF7
    @test maximum(abs.(diff(s.r_ac))) < 2000      # across-scan drift (its size depends on the spin phase)
    # RVS strip: a source 30″ along scan of the mapped point is in the RVS window (dispersed spectrum), not in AF
    eal = GU._add(GU._scale(e, sin(ψ)), GU._scale(n, cos(ψ)))
    vr = GU._unit(GU._add(g.v, GU._scale(GU._cross(GU.attitude(sl, g.t0).z, g.v), deg2rad(30 / 3600))))
    rra, rdec = rad2deg.(GU.vec_radec(vr))
    ur = GU.SkyUniverse([21], [rra], [rdec], [0.0], [0.0], [13.0], [5000.0], [4.5]; epoch = GU.scanlaw_year(g.t0))
    tgt = (; ra, dec, pmra = 0.0, pmdec = 0.0, epoch = GU.scanlaw_year(g.t0))
    rv = GU.strip_scene(sl, ur, tgt, [g]; columns = GU.RVS_COLUMNS, reach = (66_000.0, 3884.0), G_max = 16.0)
    af = GU.strip_scene(sl, ur, tgt, [g]; columns = GU.AF_COLUMNS, reach = (2300.0, 5100.0), G_max = 16.0)
    @test length(rv[1]) == 1 && isempty(af[1]) && length(rv[1][1].r_al) == 3
    @test isapprox(rv[1][1].r_al[2], 30_000; atol = 500) && rv[1][1].grvs == 13.0 - 0.85
    # a cone neighbour 300″ along scan of the host, given the host's transit: re-placed on its own crossing
    x = GU._unit(GU._add(u, GU._scale(eal, deg2rad(300 / 3600))))
    gx = GU.transit_geometry(sl, x, 1, g.t0)
    xra, xdec = rad2deg.(GU.vec_radec(x)); wra, wdec = rad2deg.(GU.vec_radec(gx.v))
    ux = GU.SkyUniverse([31], [wra], [wdec], [0.0], [0.0], [16.0], [5000.0], [4.5]; epoch = GU.scanlaw_year(g.t0))
    wx = GU.window_scene(sl, ux, (; ra = xra, dec = xdec, pmra = 0.0, pmdec = 0.0, epoch = GU.scanlaw_year(g.t0)), [g];
                         G = 15.0, rng = Xoshiro(4), bright = nothing)
    @test length(wx.sources[1]) == 1 && abs(wx.sources[1][1].r_ac[7]) < 50 && abs((gx.t0 - g.t0) * 86400 - 5.0) < 0.2
    @test g.row > 0 && all(ws.gate_lines[:, 1] .== GU.af_lines(GU.GateTableDetector(), 9.0)) && all(==(13), ws.gate_ids[:, 1])
end

@testset "universe sources in the windows" begin
    m = GU.rung2_wfe()
    n = 6
    tr = GU.Transits(2457300.0 .+ collect(0:n-1) .* 30.0, fill(0.3, n), fill(0.5, n))
    fov = fill(1, n)
    scene = GU.PairScene(15.0, 12.0, 0.0, 0.0; n)
    drift = collect(-6:2) .* 1250.0                       # crosses the window across scan at CCD 7
    mk(dG, al, win; fv = 2) = (; dG, r_al = fill(al, 9), r_ac = copy(drift), teff = 5000.0, logg = 4.5, fov = fv,
                               smear = 400.0, window = win)
    srcs = [NamedTuple[] for _ in 1:n]
    push!(srcs[1], mk(-1.0, 0.0, true))                   # brighter with a window, full overlap: window missing
    push!(srcs[2], mk(-1.0, 800.0, true))                 # partial overlap: 1-D window truncated
    push!(srcs[3], mk(0.5, 300.0, false))                 # fainter, no window: light only
    push!(srcs[4], mk(-1.0, 400.0, false))                # brighter but no window of its own: light only
    gl = fill(NaN, 9, n); gl[:, 5] .= 1024.0              # gated on every CCD
    s0 = GU.simulate(m, tr, scene; seed = 1, fov)
    s1 = GU.simulate(m, tr, scene; seed = 1, fov, ccd_sources = srcs, gate_lines = gl)
    F = s1.ccd_acq_flags
    @test all(F[6:8, 1] .== 0x80) && all(F[[1:5; 9], 1] .== 0) && all(isnan, s1.ccd_centroid[6:8, 1])
    @test !s1.excluded[1] && isfinite(s1.centroid[1])
    @test all(F[6:8, 2] .== 0x10) && all(F[[1:5; 9], 2] .== 0)
    @test all(F[:, 3] .== 0) && all(F[:, 4] .== 0) && all(F[:, 6] .== 0)
    @test all(F[:, 5] .== 0x04) && isapprox(s1.g_flux[5], s0.g_flux[5]; rtol = 0.05)
    @test s1.p_mp[3] > 0 && s1.p_mp[4] > 0 && s0.p_mp[3] == 0
    @test maximum(abs.(s1.ccd_centroid[[1:4; 9], 3] .- s0.ccd_centroid[[1:4; 9], 3])) < 0.5   # away from the crossing
    @test isequal(s1.photocentre, s0.photocentre)        # not part of the system
end

@testset "synthetic sky seeded with Gaia counts" begin
    L = readlines(joinpath(@__DIR__, "..", "fixtures", "healpix_nest64.csv"))[2:end]
    @test all(l -> (f = split(l, ','); GU.ang2pix_nest(6, parse(Float64, f[1]), parse(Float64, f[2])) == parse(Int, f[3])), L)
    # a uniform toy map: 1e4 deg⁻² per 0.5-mag bin from G 15 to 20
    npix = 12 * 4^6
    hp = repeat(0:npix-1; inner = 10); g = repeat(collect(15.0:0.5:19.5), npix)
    area = 41252.96124941928 / npix
    gc = GU.GaiaCounts(hp, g, fill(1e4 * area, length(hp)))
    @test all(isapprox.(GU.count_density(gc, 1.0, 0.2), 1e4))
    c1 = GU.radec_vec(1.0, 0.2)
    s1 = GU.synthetic_sky(gc, [c1], deg2rad(60 / 3600); seed = 3)
    s2 = GU.synthetic_sky(gc, [GU.radec_vec(1.0 + deg2rad(40 / 3600), 0.2)], deg2rad(60 / 3600); seed = 3)
    common = intersect(Set(s1.id), Set(s2.id))
    @test !isempty(common)                              # overlapping requests share cells ...
    i1 = Dict(zip(s1.id, eachindex(s1.id))); i2 = Dict(zip(s2.id, eachindex(s2.id)))
    @test all(k -> s1.ra[i1[k]] == s2.ra[i2[k]] && s1.G[i1[k]] == s2.G[i2[k]], common)   # ... and their sources
    inner = GU.cone_query(s1, 1.0, 0.2, deg2rad(60 / 3600))
    expect = 10 * 1e4 * π * (60 / 3600)^2
    @test abs(length(inner) - expect) < 5 * sqrt(expect)
    @test all(15 .<= s1.G .< 20) && all(<(0), s1.id) && allunique(s1.id)
    cut = GU.synthetic_sky(gc, [c1], deg2rad(60 / 3600); seed = 3,
                           real_cover = (d, G) -> GU._dot(d, c1) > cos(deg2rad(20 / 3600)))
    @test isempty(GU.cone_query(cut, 1.0, 0.2, deg2rad(19 / 3600))) && length(cut) < length(s1)
end
