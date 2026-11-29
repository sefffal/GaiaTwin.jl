using GaiaTwin, Test, Random
const GT = GaiaTwin

std_ok(x, σ) = abs(sqrt(sum(abs2, x) / length(x)) / σ - 1) < 0.5

@testset "unit" begin
    @testset "conventions" begin
        # AL unit vector is (sin ψ, cos ψ) in (α*, δ)
        @test all(isapprox.(GT.project_al(1.0, 0.0, π / 2), (1.0, 0.0); atol = 1e-15))
        @test all(isapprox.(GT.project_al(0.0, 1.0, 0.0), (1.0, 0.0); atol = 1e-15))
        al, ac = GT.project_al(3.0, 4.0, 0.7)
        @test hypot(al, ac) ≈ 5.0
    end

    @testset "numpy helpers" begin
        @test GT.np_arange(-1.0, 1.5, 0.5) == [-1.0, -0.5, 0.0, 0.5, 1.0]
        @test GT.np_convolve_same([1.0, 2, 3, 4, 5], [1.0, 1, 1]) == [3.0, 6, 9, 12, 9]
        @test GT.np_convolve_same([1.0, 2, 3, 4, 5], [1.0, 1, 1, 1]) == [3.0, 6, 10, 14, 12]
        f = GT.UniformInterp(0.0, 1.0, [0.0, 1.0, 4.0])
        @test f(0.5) ≈ 0.5 && f(1.5) ≈ 2.5 && f(-0.1) == 0.0 && f(2.1) == 0.0 && f(2.0) == 4.0
    end

    @testset "PSF normalisation" begin
        tab = GT.psf_table(SeparablePSF(sigma_al = 47.0, sigma_ac = 290.0))
        # sum over a pixel grid at any phase ≈ 1 (flux inside ±6″ AL, ±12″ AC)
        for ph in (-0.4, 0.0, 0.3)
            sal = sum(tab.al((k + ph) * GT.PIX_AL) for k in -100:100)
            sac = sum(tab.ac((k + ph) * GT.PIX_AC) for k in -67:67)
            @test isapprox(sal, 1; atol = 0.02)
            @test isapprox(sac, 1; atol = 0.03)
        end
        @test GT.ac_enclosed(tab, -1e5, 1e5) ≈ tab.ac_cum.y[end] - tab.ac_cum.y[1]
    end

    @testset "Kepler / relative position" begin
        # circular face-on orbit: separation = a, PA advances uniformly
        dE, dN = relative_position(2015.0, 2.0, 100.0, 0.0, 0.0, 0.0, 0.0, 2015.0)
        @test hypot(dE, dN) ≈ 100.0
        @test dN ≈ 100.0 && abs(dE) < 1e-10
        e = 0.6
        E = GT.kepler_E(1.3, e)
        @test E - e * sin(E) ≈ 1.3
    end

    @testset "IPD limits" begin
        m = rung1_v1()
        G, n = 10.0, 24
        rng = Xoshiro(1)
        ph = (rand(rng, n) .- 0.5, rand(rng, n) .- 0.5)
        # tiny separation: the IPD centroid → the photocentre, β_f ρ_AL from the primary
        r_al, r_ac = fill(3.0, n), zeros(n)
        for dG in (0.0, 1.0, 3.0)
            c = GT.centroid_offset(m.ipd, m.optics, m.detector, m.windows, G, dG, r_al, r_ac, ph...)
            f = 10^(-0.4dG)
            @test all(isapprox.(c, f / (1 + f) * 3.0; rtol = 0.02))
        end
        # wide AL separation, outside the window: the centroid is the primary
        c = GT.centroid_offset(m.ipd, m.optics, m.detector, m.windows, G, 0.0, fill(2500.0, n), r_ac, ph...)
        @test maximum(abs, c) < 1.0
        # rung 0 is the photocentre exactly
        c0 = GT.centroid_offset(Photocentre(), nothing, nothing, nothing, G, 1.0, r_al, r_ac, ph...)
        @test c0 ≈ fill(10^(-0.4) / (1 + 10^(-0.4)) * 3.0, n)
    end

    @testset "multipeak and SM monotone in separation" begin
        m = rung1_v1()
        n = 1
        ph = ([0.1], [-0.2])
        pmp(r) = GT.multipeak_prob(m.multipeak, m.optics, m.detector, m.windows, 9.0, 1.0, [r], [0.0], ph...)[1]
        @test pmp(20.0) == 0.0
        @test pmp(450.0) > 0.5
        psm(r) = GT.resolve_prob(m.onboard, m.optics, m.detector, 9.0, 1.0, [r], [0.0], ph...)[1]
        @test psm(100.0) < 0.01
        @test psm(2000.0) > 0.9
    end

    @testset "rung 0 end to end" begin
        n = 40
        rng = Xoshiro(3)
        tr = Transits(sort(rand(rng, n) .* 1000 .+ 2456900), rand(rng, n) .* 2π, rand(rng, n) .* 2 .- 1)
        dE, dN = relative_position(t_yr(tr), 1.5, 30.0, 0.2, 40.0, 10.0, 70.0, 2015.0)
        sc = PairScene(10.0, 1.5, dE, dN)
        m0 = rung0()
        sim = simulate(m0, tr, sc)
        @test sim.bias ≈ zeros(n) atol = 1e-12
        @test all(iszero, sim.p_mp) && all(iszero, sim.p_sm)
        a = aggregate(m0, tr, sim; N = 360.0, NF = 40.0)
        @test a.p_resolved == 0.0 && a.ipd_frac_multi_peak == 0.0 && a.ueva_excess > 0
        y = observe(sim, 0.1; rng = Xoshiro(4))
        @test length(y) == n && std_ok(y .- sim.centroid, 0.1)
        # a static secondary is pure 5p motion: zero excess
        st = PairScene(tr, 10.0, 1.5, 25.0, -40.0)
        @test aggregate(m0, tr, simulate(m0, tr, st); N = 360.0, NF = 40.0).ueva_excess < 1e-20
    end

    @testset "release window" begin
        tr = Transits([2456870.0, 2456895.0, 2457900.0, 2458000.0], zeros(4), zeros(4))
        @test length(filter(DR3, tr)) == 2              # astrometric span (EPSL excluded)
        @test length(filter(DR3, tr; astro = false)) == 3
    end

    @testset "model composition" begin
        m = rung1_v1()
        m2 = GT.with(m; agis = MinRatioDownweight())
        @test m2.agis isa MinRatioDownweight && m2.ipd === m.ipd
        @test occursin("SinglePSFBlend", sprint(show, m))
        cs = rung1_v1(onboard = :with_cs)
        @test cs.onboard.halo > 0 && cs.optics.halo == 0
    end
end


@testset "rung 1.5 (E1) layers" begin
    d = GateTableDetector()
    @test GT.af_lines(d, 13.0) == 4494 && GT.af_lines(d, 12.2) == 2900 && GT.af_lines(d, 5.0) == 16
    N, sat = GT.exposure(d, 15.0)
    @test N ≈ 10^(0.4 * (GT.ZP_G - 15)) * 4494 * GT.LINE_S && sat == d.fw_node
    Nsm, _ = GT.exposure(d, 15.0, :SM)
    @test Nsm / N ≈ 2900 / 4494
    @test GT.af_geometry(FlightAFWindows(), 10.0).n_al == 18 && GT.af_geometry(FlightAFWindows(), 10.0).n_ac == 12
    @test GT.af_geometry(FlightAFWindows(), 17.0).n_al == 12
    # saturated plateau is one peak, and a real secondary is still found beside it
    img = zeros(9, 5); img[3:5, 2:4] .= 1.0; img[8, 3] = 0.3
    P, Isec, _, _ = GT.secondary_prominence(img; cap = 1.0)
    @test Isec == 0.3 && P > 0
    m = rung1p5()
    @test m.windows isa FlightAFWindows && m.onboard.field === :full
    # full SM field: a ΔG = 2 neighbour at 4″ along scan is detectable (outside the 2.3″ fixed field)
    ph = ([0.1], [0.2])
    pfix = GT.resolve_prob(rung1_v1().onboard, m.optics, m.detector, 9.0, 2.0, [4000.0], [0.0], ph...)[1]
    pfull = GT.resolve_prob(m.onboard, m.optics, m.detector, 9.0, 2.0, [4000.0], [0.0], ph...)[1]
    @test pfix < 0.01 < 0.9 < pfull
    # the IPD with saturation still returns a sane centroid for a G = 5 primary
    c = GT.centroid_offset(m.ipd, m.optics, m.detector, m.windows, 5.0, 1.0, [3.0, 3.0], [0.0, 0.0], [0.1, -0.2], [0.0, 0.3])
    @test all(abs.(c .- 3.0 * 10^(-0.4) / (1 + 10^(-0.4))) .< 1.0)
end

@testset "rung 1.5 AGIS (E2)" begin
    @test agis_weight(1.5) == 1.0
    @test agis_weight(3.0) ≈ exp(-1) atol = 1e-6
    @test agis_weight(GT.Z_EXCL) ≈ 0.2
    rng = Xoshiro(7); n = 50
    tr = Transits(sort(rand(rng, n) .* 1000 .+ 2456900), rand(rng, n) .* 2π, rand(rng, n) .* 2 .- 1)
    ag = AGISRobust(n_draws = 4, base_rate = zeros(4))
    # a single star: UEVA ≈ the G23H single-star expectation, no exclusions beyond Gaussian tails
    a = GT.agis_update(ag, tr, zeros(n); G = 9.0, n_ccd = 9, sigma_al = 0.06, sigma_att = 0.077, sigma_cal = 0.15, seed = 1)
    μ, σ = ueva_single(9.0n, Float64(n), 0.06, 0.077, 0.15)
    @test abs(a.ueva - μ) < 3σ
    @test a.n_bad < 2
    # a centroid jump of 10 mas in 3 transits: those transits are excluded and the UEVA stays near single
    c = zeros(n); c[[5, 17, 30]] .= 10.0
    b = GT.agis_update(ag, tr, c; G = 9.0, n_ccd = 9, sigma_al = 0.06, sigma_att = 0.077, sigma_cal = 0.15, seed = 1)
    @test all(b.p_excluded[[5, 17, 30]] .> 0.99)
    @test abs(b.n_bad - 27) <= 2
    @test b.ueva < 3μ
    # aggregate + fates through a model
    m = GT.with(rung1p5(); agis = AGISRobust(n_draws = 2))
    sc = PairScene(tr, 9.0, 1.0, 150.0, 40.0)
    sim = simulate(m, tr, sc)
    agg = aggregate(m, tr, sim; N = 9.0n, NF = Float64(n), noise = (0.06, 0.077, 0.15), G = 9.0, seed = 3)
    @test length(transit_fates(m, sim, agg)) == n && haskey(agg, :n_bad)
end

@testset "rung 2 IPD (E3)" begin
    m = rung2_e3()
    n = 30
    # isolated star: centroids scatter about 0 with photon-limited σ, few flags
    c, fl = ccd_observations(m.ipd, m.optics, m.detector, m.windows, 11.0, 30.0, zeros(n), zeros(n); seed = 1)
    @test size(c) == (9, n)
    @test abs(sum(c) / length(c)) < 0.2 && sqrt(sum(abs2, c) / length(c)) < 2.0
    @test count(fl) / length(fl) < 0.05
    # a resolved ΔG = 1 companion at 400 mas AL: flagged and masked, centroid ≈ primary
    c2, fl2 = ccd_observations(m.ipd, m.optics, m.detector, m.windows, 11.0, 1.0, fill(400.0, n), zeros(n); seed = 2)
    @test count(fl2) / length(fl2) > 0.8
    @test abs(sum(c2) / length(c2)) < 5.0
    um = GT.with(m; ipd = WatershedIPD(mask = false))
    c3, _ = ccd_observations(um.ipd, um.optics, um.detector, um.windows, 11.0, 1.0, fill(400.0, n), zeros(n); seed = 2)
    @test abs(sum(c3) / length(c3)) > abs(sum(c2) / length(c2))
    # end to end through AGIS with per-CCD centroids
    rng = Xoshiro(9)
    tr = Transits(sort(rand(rng, n) .* 1000 .+ 2456900), rand(rng, n) .* 2π, rand(rng, n) .* 2 .- 1)
    sim = simulate(m, tr, PairScene(tr, 11.0, 1.0, 100.0, 20.0); seed = 4)
    @test size(sim.ccd_centroid) == (9, n)
    agg = aggregate(m, tr, sim; N = 9.0n, NF = Float64(n), noise = (0.06, 0.077, 0.15), G = 11.0, seed = 4)
    @test agg.n_obs == 9n && isfinite(agg.ueva)
end

@testset "X1/X2 scene colours and XP photometry" begin
    c = ms_colour_mags(4.78)                     # ~1 M☉
    @test abs(c.log_mass) < 0.02 && 0.7 < c.MBP - c.MRP < 0.95
    ph = pair_photometry(8.0, 2.0, 20.0)
    @test ph.secondary.G - ph.primary.G ≈ 2.0 atol = 1e-9
    @test (ph.secondary.BP - ph.secondary.RP) > (ph.primary.BP - ph.primary.RP)    # redder companion
    @test cstar_baseline(0.5 - 1e-9) ≈ cstar_baseline(0.5) atol = 0.01
    @test xp_fraction(XPWindows(), 0.0, 0.0) > 0.99 && xp_fraction(XPWindows(), 3000.0, 0.0) < 1e-5
    # an isolated star gives C* = its own baseline offset; a companion inside the
    # XP window but outside the AF window raises C*
    m = rung2_ref(); n = 20
    rng = Xoshiro(2)
    tr = Transits(sort(rand(rng, n) .* 1000 .+ 2456900), rand(rng, n) .* 2π, rand(rng, n) .* 2 .- 1)
    sim = simulate(m, tr, PairScene(tr, 9.0, 2.0, 0.0, 900.0); seed = 1)
    r = release_photometry(sim, pair_photometry(9.0, 2.0, 20.0; blended = false))
    @test r.Cstar - r.Cstar_primary > 0.05
end

@testset "RVS spectrum rung" begin
    @test GT.grvs_from_g_rp(8.0, 7.5) ≈ 7.5 + (-0.0397 - 0.2852 * 0.5 - 0.0330 * 0.25 - 0.0867 * 0.125)
    r = rv_statistics([1.0, 1.0, 1.0, 1.0], fill(0.1, 4))
    @test r.amplitude == 0 && r.chisq_pvalue ≈ 1
    @test GT.chisq_sf(3.84, 1) ≈ 0.05 atol = 1e-3
    v1, v2 = orbit_rv(2015.0, 10.0, 0.5, 0.0, 90.0, 0.0, 2015.0, 50.0, 1.0)
    @test v1 ≈ -v2                                   # equal masses: opposite velocities
    if isdir(GT.speclib_dir())
        lib = RVSLibrary(); inst = RVSInstrument()
        s = GT.library_spectrum(lib, 5800, 4.5)
        rv, σ = rvs_epochs(lib, inst, [s], fill(-12.7, 30, 1), fill(1e7, 30, 1), Xoshiro(1); template = s)
        @test abs(sum(rv) / 30 + 12.7) < 3 * σ[1] / sqrt(30) + 0.1
        rvb, _ = rvs_epochs(lib, inst, [s, s], [0.0 20.0], [1e7 1e7], Xoshiro(2); template = s)
        @test abs(rvb[1] - 10.0) < 1.0                # unresolved equal blend: flux-weighted velocity
    end
end

@testset "asymmetric LSF (twins experiment)" begin
    m = rung2_ref()
    ipd = GT.WatershedIPD(kappa = m.ipd.kappa, eta = m.ipd.eta, weights = :data, lsf_asym = 0.1)
    n = 40
    # single star: calibrated, so no mean bias
    c, _ = ccd_observations(ipd, m.optics, m.detector, m.windows, 10.0, 30.0, zeros(n), zeros(n); seed = 3)
    @test abs(sum(c) / length(c)) < 0.3
    tab = GT.psf_table(m.optics)
    t2 = GT._asym_table(tab, 0.1, GT.PIX_AL)
    xs = -300:1.0:300
    @test sum(t2.al.(xs)) ≈ sum(tab.al.(xs)) rtol = 0.02          # flux conserved
    @test sum(xs .* t2.al.(xs)) / sum(t2.al.(xs)) > 3.0           # light trailed to +AL
end

@testset "on-board window centring" begin
    c = OnboardCentring(sigma_al = 0.0, sigma_ac = 0.0)
    rng = GT.Xoshiro(1)
    # one SM peak: blend photocentre (ΔG = 0 → halfway)
    xc, yc = window_centres(c, 10.0, 0.0, [100.0], [0.0], [0.0], rng)
    @test xc[1] ≈ 50.0 && yc[1] == 0.0
    # two SM peaks (> 1.5 SM samples): the brighter peak, even with no own window
    xc, _ = window_centres(c, 10.0, 0.0, [400.0], [0.0], [0.0], rng)
    @test xc[1] == 0.0
    xc, _ = window_centres(OnboardCentring(sigma_al = 0.0, sigma_ac = 0.0, peak_sep = Inf), 10.0, 0.0, [400.0], [0.0], [0.0], rng)
    @test xc[1] ≈ 200.0
    # detected separately: the primary
    xc, _ = window_centres(c, 10.0, 0.0, [100.0], [0.0], [1.0], rng)
    @test xc[1] == 0.0
end

@testset "calibrated σ_c" begin
    @test sigma_c(0.0, 1.0) == 0.0                          # no response, no response error
    @test sigma_c(0.4, 0.5) ≈ (SIGMA_C_V2.a0 + 0.5SIGMA_C_V2.a1) * 0.4
    @test sigma_c(0.1, 6.0) == sigma_c(0.1, 2.5)          # a(ΔG) held beyond 2.5
    @test sigma_transit(0.0, 1.0, 500.0) ≈ SIGMA_C_V2.f_mas  # constant floor, not ∝ ρ_AL
end

@testset "epoch photometry" begin
    m = rung2_ref()
    tr = Transits(collect(range(2.457e6, 2.4578e6; length = 30)), collect(range(0, 2π; length = 30)), zeros(30))
    phot = pair_photometry(9.0, 0.5, 20.0; blended = false)
    # unresolved (ρ = 0): brighter than the primary by the full 2.5 log(1 + f)
    s0 = simulate(m, tr, PairScene(tr, 9.0, 0.5, 0.0, 0.0); seed = 2)
    e0 = epoch_photometry(s0, phot)
    @test sort(e0.g)[15] ≈ phot.primary.G - 2.5log10(1 + 10^(-0.2)) atol = 0.02
    # separated along scan: part of the companion's flux leaves the fit, G varies with scan angle
    s1 = simulate(m, tr, PairScene(tr, 9.0, 0.5, 150.0, 0.0); seed = 2)
    e1 = epoch_photometry(s1, phot)
    @test e1.rel_scatter > 5e0 * e0.rel_scatter
    @test maximum(e1.g) - minimum(e1.g) > 0.1
    @test GT.phot_floor(0.01, 0.006) ≈ 0.008
end

@testset "RVS fates" begin
    sim = (; r_al = zeros(3), r_ac = [0.0, 700.0, 3000.0], p_sm = [1.0, 1.0, 0.0])
    f = rvs_fates(sim, 8.0, 8.5; p_cat = 1.0)
    @test f.p_deblended ≈ [0.0, 1.0, 0.0]         # co-located: deblending fails; 700 mas AC: deblended; outside
    @test f.p_removed ≈ [1.0, 0.0, 0.0]
    @test rvs_fates(sim, 8.0, 12.0; p_cat = 1.0).p_removed == [0.0, 0.0, 0.0]   # fainter than G_RVS + 3: ignored
    @test rv_published_prob([1.0, 1.0, 0.0, 0.0]) ≈ 1.0
    @test rv_published_prob([1.0, 1.0, 1.0, 0.0]) ≈ 0.0
end

if isdir(GT.speclib_dir())
@testset "RVS blend layer" begin
    lib = RVSLibrary(); inst = RVSInstrument()
    s1 = GT.library_spectrum(lib, 5500.0, 4.5); s2 = GT.library_spectrum(lib, 5000.0, 4.5)
    @test broaden(lib, s1, 0.0) === s1
    @test sum(broaden(lib, s1, 30.0)) ≈ sum(s1) rtol = 1e-3                 # flux conserved
    @test abs(blend_rv_offset(lib, inst, s1, s2, 10.0, 0.2)) < 0.3          # blended lines: light-weighted
    @test blend_rv_offset(lib, inst, s1, s2, 60.0, 0.33) < -5               # separated: CCF stays on the primary
    rng = Xoshiro(3); Ne = inst.t_exp * 10^(-0.4 * (10.0 - GT.ZP_GRVS))
    obs = composite_pixels(lib, inst, (s1, s2), (-10.0, 30.0), (0.6Ne, 0.4Ne))
    obs .+= sqrt.(max.(obs, 0) .+ inst.ron^2) .* randn(rng, length(obs))
    f = sb2_fit(obs, s1, s2, lib, inst)
    @test abs(f.v1 + 10) < 3 && abs(f.v2 - 30) < 5 && sb2_detected(f, 10.0)
    @test !sb2_detected(f, 13.0)                                             # G_RVS > 12: not attempted
    sp = dr4_epoch_spectrum(lib, (s1,), (0.0,), (Ne,); rng)
    @test length(sp.flux) == 961 && 0.9 < sort(sp.flux)[481] < 1.05
    ob = composite_pixels(lib, inst, (broaden(lib, s1, 30.0),), (12.0,), (Ne,))
    @test abs(vbroad_fit(ob, s1, lib, inst) - 30) < 5
    # rvs_source with per-transit fates and the NSS-corrected wavelength reference
    m = rung2_ref()
    tr = Transits(collect(range(2.457e6, 2.4578e6; length = 20)), collect(range(0, 2π; length = 20)), zeros(20))
    sim = simulate(m, tr, PairScene(tr, 8.0, 0.5, 600.0, 200.0); seed = 1)
    phot = pair_photometry(8.0, 0.5, 20.0; blended = false)
    pars = (; teff1 = phot.primary.teff, logg1 = phot.primary.logg, teff2 = phot.secondary.teff, logg2 = phot.secondary.logg)
    g1 = grvs_from_g_rp(phot.primary.G, phot.primary.RP); g2 = grvs_from_g_rp(phot.secondary.G, phot.secondary.RP)
    fa = rvs_fates(sim, g1, g2; p_cat = 1.0)
    r = rvs_source(lib, inst, m.optics, tr, sim, phot, pars; v_orb = zeros(20, 2), beta_m = 0.4, n_epochs = 20,
                   sigma0 = 0.0, fates = fa, eta_ref = :nss, seed = 2)
    @test length(r.rv) == length(r.kept) <= 20 && r.published == (length(r.kept) >= 2)
end
end

@testset "epoch images" begin
    m = rung2_ref()
    tr = Transits(collect(range(2.457e6, 2.4578e6; length = 6)), collect(range(0, 2π; length = 6)), zeros(6))
    sc = PairScene(tr, 10.0, 1.0, 120.0, 40.0)
    ims = epoch_images(m, tr, sc; seed = 4)
    @test length(ims) == 6 * m.ipd.n_ccd
    @test size(ims[1].samples) == size(ims[1].w) == size(ims[1].z)
    sim = simulate(m, tr, sc; seed = 4)
    # the brightest sample sits near the primary's position (barycentre frame)
    k = argmax(ims[1].samples)
    @test abs(ims[1].w[k] - (-sc.beta_m * sim.r_al[1])) < 2 * GT.PIX_AL
end

@testset "RVS transit fate causes" begin
    sim = (; r_al = [0.0, 500.0, 500.0, 0.0], r_ac = [0.0, 300.0, 900.0, 3000.0], p_sm = [0.0, 0.0, 1.0, 0.0])
    f = rvs_transit_fates(sim, 8.0, 8.5; p_cat = 1.0)
    tot = sum(getproperty(f, k) for k in keys(RVS_FATE_CAUSES))
    @test all(isapprox.(tot, 1.0; atol = 1e-12))
    @test f.mar ≈ fill(0.546, 4)
    @test f.bright_contamination[2] > 0.4                     # windowless catalogue neighbour inside ±10 px
    @test f.deblended[3] > 0.4                                # its own window, 900 mas AC apart
    fu = rvs_transit_fates(sim, 8.0, 8.5; p_cat = 0.0)        # not a catalogue source (unresolved)
    @test fu.double_lined[1] == 0 && fu.blended[1] > 0        # no velocity difference: blended
    @test fu.double_lined[2] > 0                              # ρ_AL = 500 mas: lines 73 km/s apart
    @test all(k -> haskey(RVS_FATE_CAUSES[k], :companion), keys(RVS_FATE_CAUSES))
end

@testset "window priority (fainter target, brighter neighbour)" begin
    m = rung2_ref()
    n = 10
    c, fl, gf = ccd_observations(m.ipd, m.optics, m.detector, m.windows, 12.5, -4.0, fill(300.0, n), zeros(n);
                                 seed = 3, return_flux = true)
    @test all(isnan, c) && all(isnan, gf) && !any(fl)      # window truncated by the brighter star: not used
    c2, _ = ccd_observations(m.ipd, m.optics, m.detector, m.windows, 12.5, -4.0, fill(3000.0, n), zeros(n); seed = 3)
    @test all(isfinite, c2) && abs(sum(c2) / length(c2)) < 1   # beyond the window: only the wing bias
    c3, _ = ccd_observations(m.ipd, m.optics, m.detector, m.windows, 12.5, 4.0, fill(300.0, n), zeros(n); seed = 3)
    @test all(isfinite, c3)                                    # brighter target: unchanged
    tr = Transits(collect(range(2.457e6, 2.4578e6; length = 20)), collect(range(0, 2π; length = 20)), zeros(20))
    sim = simulate(m, tr, PairScene(tr, 12.5, -4.0, 1500.0, 0.0); seed = 1)   # windows overlap on some scans only
    @test any(sim.excluded) && !all(sim.excluded)
    a = aggregate(m, tr, sim; N = 180.0, NF = 20.0, noise = (0.1, 0.05, 0.1), G = 12.5, seed = 1)
    @test isfinite(a.ueva) && all(a.p_excluded[sim.excluded] .≈ 1)
end

@testset "centroid_scatter (response-table cell)" begin
    m = rung2_ref()
    c0 = centroid_scatter(m.ipd, m.optics, m.detector, m.windows, 10.0, 0.0, 0.0, 0.0; nseeds = 12)
    @test abs(c0.c_mean) < 0.5 && c0.c_var >= 0
    c1 = centroid_scatter(m.ipd, m.optics, m.detector, m.windows, 10.0, 0.0, 80.0, 0.0; nseeds = 12)
    @test 25 < c1.c_mean < 55                                  # near the photocentre (40 mas)
    c2 = centroid_scatter(m.ipd, m.optics, m.detector, m.windows, 10.0, 2.0, 2000.0, 0.0; nseeds = 12, c_var_iso = 0.1)
    @test abs(c2.c_mean) < 1 && c2.c_var_iso == 0.1            # resolved: on the primary
end

@testset "saturated plateaus keep the ρ → −ρ symmetry" begin
    m = rung2_ref()
    n = 48
    mc(r, s) = sum(ccd_observations(m.ipd, m.optics, m.detector, m.windows, 3.64, 0.04, fill(r, n), zeros(n); seed = s)[1]) / (n * m.ipd.n_ccd)
    @test abs(mc(300.0, 1) + mc(-300.0, 2)) / 2 < 0.05
    img = zeros(9, 5); img[2:3, 3] .= 5.0; img[7:8, 3] .= 5.0            # two equal plateaus
    @test Tuple(GT._central_max(img))[1] in (3, 7)                         # the inner edge, never the array-order first
    @test GT._nearest_on_plateau(img, 2, 3, 5, 3) == (3, 3)
end

@testset "on-board (VPU) magnitude threshold" begin
    import JSON
    v = VPUThreshold()
    # the defaults are the committed DR3 calibration
    a = JSON.parsefile(joinpath(dirname(dirname(@__DIR__)), "data", "calib", "onground", "vpu_threshold.json"))["adopted"]
    @test all(isapprox(getfield(v, f), a[string(f)]; atol = 5e-5) for f in fieldnames(VPUThreshold))
    @test vpu_detect_prob(v, 15.0) > 0.9999 && vpu_detect_prob(v, 25.0) < 1e-12
    @test abs(vpu_detect_prob(v, 20.7) - 0.5) < 0.01
    @test issorted([vpu_detect_prob(v, g) for g in 25.0:-0.1:15.0])
    m = rung2_ref()
    @test onboard_detect_prob(m.onboard, 20.0) == vpu_detect_prob(m.onboard.inner.vpu, 20.0)
    @test onboard_detect_prob(IdealOnboard(), 30.0) == 1.0
    # resolve_prob = the relative SM test × the companion's own threshold, on both optics paths and through the veto
    ral = [1500.0, 2500.0, 400.0]; rac = [0.0, 300.0, 900.0]; ph = GT.sampling_phases(3, 7; sm = true)
    for (G, dG) in ((19.0, 4.0), (12.0, 3.0), (20.5, 0.2))
        for on in (m.onboard, m.onboard.inner)
            loc = sm_local_resolve_prob(on, m.optics, m.detector, G, dG, ral, rac, ph...)
            @test GT.resolve_prob(on, m.optics, m.detector, G, dG, ral, rac, ph...) ≈ loc .* onboard_detect_prob(on, G + dG) rtol = 1e-12
        end
    end
    # the vanishing-S/N limit: a G 23 companion is never detected (the relative test alone gives ≈ Φ(−κ_SM))
    @test maximum(GT.resolve_prob(m.onboard.inner, m.optics, m.detector, 19.0, 4.0, ral, rac, ph...)) < 1e-4
end
