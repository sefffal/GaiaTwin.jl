# DR4 epoch-product reader (src/release/dr4.jl). Real-data test on the DR4
# prerelease epoch astrometry (ESA, 2026-06-26; 2 of the 12 sources, converted
# with tools/dr4fetch/gaia_fetch.py convert), synthetic tables for the products
# that have no public sample yet (epoch_image, RVS).
using GaiaTwin, Test, Arrow
const GTD = GaiaTwin

@testset "DR4 reader" begin
    @testset "transit_id" begin
        # BH3's first prerelease transit: OBMT decodes, fov/row in range
        d = GTD.decode_transit_id(120150603084362450)
        @test d.fov in (1, 2) && 1 <= d.ccd_row <= 7
        @test d.obmt_ns == 204800 * (120150603084362450 >> 17)
        lo, hi = GTD.transit_id_range(d.obmt_ns, d.obmt_ns)
        @test lo <= 120150603084362450 <= hi
        o = GTD.other_fov_transit_id(120150603084362450)
        @test GTD.decode_transit_id(o).fov == 3 - d.fov
        @test GTD.decode_transit_id(o).obmt_ns == d.obmt_ns
    end

    @testset "flag decoders" begin
        @test GTD.ipd_result(0x0080) == :success            # cosmic bit set, IPD fine
        @test GTD.isbit(0x0080, GTD.CCD_PROC_BITS.cosmic)
        @test GTD.ipd_result(14 | 0x20) == :not_attempted
        g = GTD.decode_gate(0x30 | 7)
        @test g.gate == 7 && g.release && g.multigate && !g.reconstructed
        @test GTD.ipd_strategy(0x0083) == :multi_masked
        @test GTD.shape_af_decode(86) == (offset = 5, length = 7)
        @test GTD.shape_af_decode(11) == (offset = 0, length = 12)
        @test GTD.shape_af_decode(-1).offset == -1
    end

    fx = joinpath(@__DIR__, "..", "fixtures", "dr4_prerelease_epoch_astrometry_subset.arrow")
    @testset "prerelease epoch astrometry" begin
        tbl = Arrow.Table(fx)
        sids = GTD.dr4_sources(tbl)
        @test 4318465066420528000 in sids                     # Gaia BH3
        ea = GTD.dr4_epoch_astrometry(tbl, 4318465066420528000)
        # times inside the DR4 span (2014-07-25 .. 2020-01-20), sorted transits
        @test all(2456863.0 .< ea.t_jd .< 2458869.0)
        @test issorted(ea.transit_id)
        @test all(1 .<= ea.ccd .<= 9)                         # SM dropped by default
        okψ = isfinite.(ea.psi)
        @test all(-π .<= ea.psi[okψ] .<= π)                   # scan_pos_angle in (-180°, 180°]
        # AF CCD times inside one transit span < 1 min, increasing with CCD
        k1 = findall(==(1), ea.itr)
        @test maximum(ea.t_jd[k1]) - minimum(ea.t_jd[k1]) < 60 / 86400
        # transit_id OBMT ordering agrees with TCB ordering
        obmt = [GTD.decode_transit_id(t).obmt_ns for t in ea.transit_id]
        tr = GTD.fov_transits(ea)
        n_geom = length(unique(ea.itr[isfinite.(ea.psi)]))
        @test length(tr) == n_geom < length(ea.transit_id)    # geometry-less transits skipped
        @test length(GTD.fov_transits(ea; used_only = true)) <= n_geom
        @test issorted(tr.jd) && issorted(obmt)
        # centroid errors positive, most CCDs used by AGIS for this bright star
        # some transits carry no centroid at all (NaN in every CCD); they are
        # kept as observations of a fate, and are never used by AGIS
        ok = isfinite.(ea.w)
        @test 0 < count(.!ok) < length(ok) ÷ 2
        @test !any(ea.used_al[.!ok])
        @test all(ea.σ_w[ok] .> 0)
        @test count(ea.used_al) / length(ea.used_al) > 0.8
        q = GTD.transit_quality(ea)
        @test length(q.n_af) == length(ea.transit_id)
        @test all(q.n_used .<= q.n_af .<= 9)
        # the BH3 photocentre orbit: centroids relative to (ra0, dec0) span
        # well over the per-CCD error (a 5p + orbit signal is present)
        @test maximum(ea.w[ok]) - minimum(ea.w[ok]) > 10 * maximum(ea.σ_w[ok])
        # with SM included the CCD index 0 appears
        ea0 = GTD.dr4_epoch_astrometry(tbl, 4318465066420528000; include_sm = true)
        @test any(==(0), ea0.ccd) && length(ea0.ccd) > length(ea.ccd)
    end

    @testset "epoch_image geometry (synthetic, data-model layout)" begin
        # one 2-D (g_class 0) transit: SM 40x6, AF1 18x6, AF2-9 18x12
        nsm = 240; naf = 108 + 8 * 216
        sm = Float32.(1:nsm); af = Float32.(1:naf)
        tbl = (source_id = [1], transit_id = [Int64(120150603084362450)], g_class = [0],
               sm_samples = [sm], af19_samples = [af],
               sample_pos_al = [collect(-500.0:10.0:-410.0)], sample_pos_ac = [fill(-1000.0, 10)],
               sample_size_al = [fill(58.9, 10)], sample_size_ac = [fill(176.8, 10)],
               shear_term_al = [fill(0.1, 10)], shear_term_ac = [fill(-0.2, 10)],
               background = [fill(2.0, 10)], gates = [Int8[12, 0, 0, 0, 0, 0, 0, 0, 0, 0]],
               ccd_acq_flags = [zeros(Int8, 10)], shape_af = [missing])
        ws = GTD.dr4_windows(tbl, 1)
        @test length(ws) == 10
        @test size(ws[1].samples) == (40, 6) && size(ws[2].samples) == (18, 6) && size(ws[3].samples) == (18, 12)
        # AC-fastest storage: sample (i, j) = element i*n_ac + j + 1
        @test ws[2].samples[1, 2] == 2f0 && ws[2].samples[2, 1] == 7f0
        @test ws[3].samples[1, 1] == 109f0                     # AF2 starts after AF1's 108
        @test ws[3].w[2, 1] - ws[3].w[1, 1] ≈ 58.9 && ws[3].w[1, 2] - ws[3].w[1, 1] ≈ 0.1
        @test ws[3].z[1, 2] - ws[3].z[1, 1] ≈ 176.8 && ws[3].z[2, 1] - ws[3].z[1, 1] ≈ -0.2
        @test GTD.decode_gate(ws[1].gate).gate == 12
        # a missing AF9 window (row 4) is skipped without shifting the others
        tbl2 = merge(tbl, (ccd_acq_flags = [Int8[0, 0, 0, 0, 0, 0, 0, 0, 0, -128]],))
        ws2 = GTD.dr4_windows(tbl2, 1)
        @test length(ws2) == 9 && ws2[end].ccd == 8
        @test GTD.window_shape(3, 2) == (12, 1) && GTD.window_shape(2, 1) == (12, 1)
    end

    @testset "RVS epochs (synthetic, data-model layout)" begin
        single = (source_id = [7, 7, 7, 8], transit_id = Int64[30, 10, 20, 10],
                  obs_time_rv = [2000.0, 1000.0, 1500.0, 1000.0],
                  radial_velocity = [10.0, 12.0, missing, 0.0],
                  radial_velocity_error = [1.0, 1.0, missing, 1.0],
                  rv_validity_flag = [true, false, false, true],
                  rv_invalid_reason = Int64[0, 1 << 9, 1 << 11, 0],      # outlier; no RV
                  radial_velocity_status = Int64[0, 0, 0, 0])
        double = (source_id = [7], transit_id = Int64[40], obs_time_rv = [2500.0],
                  radial_velocity_primary = [40.0], radial_velocity_primary_error = [2.0],
                  radial_velocity_secondary = [-30.0], radial_velocity_secondary_error = [3.0],
                  covariance_v1_v2 = [0.5], is_reordered = [false])
        E = GTD.dr4_rvs_epochs(single, 7; double)
        @test E.transit_id == [10, 20, 30, 40]
        @test E.t_bjd[1] ≈ 2455197.5 + 1000
        @test E.double == [false, false, false, true] && E.rv1[4] == 40.0
        @test GTD.rv_invalid_reasons(E.invalid_mask[1]) == [:outlier]
        # the outlier-invalidated epoch is kept under the ignorable policy,
        # dropped by DPAC's validity flag
        @test GTD.rvs_usable(E) == BitVector([1, 0, 1, 0])
        @test GTD.rvs_usable(E; policy = :dpac) == BitVector([0, 0, 1, 0])
        @test GTD.RVS_CCD_INVALID[76] == (:double_lined, false)
        λ = GTD.rvs_wavelength_grid()
        @test length(λ) == 961 && first(λ) == 846.0 && last(λ) ≈ 870.0
        sp = (source_id = [7], transit_id = Int64[10], flux = [ones(961)], flux_error = [fill(0.01, 961)],
              obs_time_rv = [1000.0], combined_ccds = [3], index = [Int16[0, 960]],
              combined_ccd_in_index = [Int16[2, 1]], deblended_ccds = [0], is_contaminated = [false],
              normalisation_method = [3])
        s = GTD.dr4_rvs_spectra(sp, 7)
        @test size(s.flux) == (961, 1) && s.n_ccd[1, 1] == 2 && s.n_ccd[961, 1] == 1 && s.n_ccd[500, 1] == 3
    end
end
