# Rung-1 parity with the Python reference (GaiaTempest fwdmodel/gaiawin.py).
# The fixture is built by make_fixture.py with explicit sampling phases, so the
# comparison is exact up to floating-point summation order.

using GaiaTwin, Test
import JSON
const GTp = GaiaTwin

@testset "parity with gaiawin.py" begin
    fx = JSON.parsefile(joinpath(@__DIR__, "rung1_fixture.json"))
    v1 = rung1_v1()
    models = Dict("v1" => v1, "default" => rung1())
    F(v) = Float64.(v)

    @testset "PSF tables" begin
        p = fx["psf"]
        x = F(p["x"])
        af = GTp.psf_table(v1.optics)
        sm = GTp.psf_table(SeparablePSF(v1.optics.sigma_al, v1.optics.sigma_ac, 1e-3);
                           al_pix = 2GTp.PIX_AL, ac_pix = 2GTp.PIX_AC)
        @test af.al.(x) ≈ F(p["af_al"]) rtol = 1e-9
        @test af.dal.(x) ≈ F(p["af_dal"]) rtol = 1e-9
        @test af.ac.(x) ≈ F(p["af_ac"]) rtol = 1e-9
        @test [GTp.ac_enclosed(af, -abs(a), abs(a)) for a in x] ≈ F(p["af_enc"]) rtol = 1e-9
        @test sm.al.(x) ≈ F(p["sm_al"]) rtol = 1e-9
        @test sm.ac.(x) ≈ F(p["sm_ac"]) rtol = 1e-9
    end

    @testset "per-transit response" begin
        worst = Dict("centroid" => 0.0, "p_mp" => 0.0, "p_sm" => 0.0)
        for c in fx["cases"]
            m = models[c["params"]]
            G, dG = c["G"], c["dG"]
            r_al, r_ac = F(c["r_al"]), F(c["r_ac"])
            ph = (F(c["ph_al"]), F(c["ph_ac"]))
            phs = (F(c["phs_al"]), F(c["phs_ac"]))
            cen = GTp.centroid_offset(m.ipd, m.optics, m.detector, m.windows, G, dG, r_al, r_ac, ph...)
            mp = GTp.multipeak_prob(m.multipeak, m.optics, m.detector, m.windows, G, dG, r_al, r_ac, ph...)
            # gaiawin.py has no absolute on-board threshold: compare the relative SM test, and check that resolve_prob
            # is that test times the companion's VPU threshold (VPUThreshold, at its own G + dG)
            sm = GTp.sm_local_resolve_prob(m.onboard, m.optics, m.detector, G, dG, r_al, r_ac, phs...)
            @test GTp.resolve_prob(m.onboard, m.optics, m.detector, G, dG, r_al, r_ac, phs...) ≈
                  sm .* onboard_detect_prob(m.onboard, G + dG) rtol = 1e-12
            worst["centroid"] = max(worst["centroid"], maximum(abs, cen .- F(c["centroid"])))
            worst["p_mp"] = max(worst["p_mp"], maximum(abs, mp .- F(c["p_mp"])))
            worst["p_sm"] = max(worst["p_sm"], maximum(abs, sm .- F(c["p_sm"])))
        end
        @info "rung-1 parity, worst absolute difference over $(length(fx["cases"])) cases" worst
        @test worst["centroid"] < 1e-6      # mas
        @test worst["p_mp"] < 1e-8
        @test worst["p_sm"] < 1e-8
    end

    @testset "source: simulate + aggregate" begin
        s = fx["source"]
        tr = Transits(F(s["jd"]), F(s["psi"]), F(s["plx"]))
        dE, dN = relative_position(t_yr(tr), s["orbit"]...)
        @test dE ≈ F(s["dE"]) rtol = 1e-10
        @test dN ≈ F(s["dN"]) rtol = 1e-10
        sc = PairScene(s["G"], s["dG"], dE, dN)
        sim = simulate(v1, tr, sc; phases = (F(s["ph_al"]), F(s["ph_ac"])), phases_sm = (F(s["phs_al"]), F(s["phs_ac"])))
        for k in ("r_al", "r_ac", "centroid", "photocentre", "bias", "p_mp", "p_sm")
            @test isapprox(getproperty(sim, Symbol(k)), F(s["sim"][k]); atol = 1e-6, rtol = 1e-8)
        end
        a = aggregate(v1, tr, sim; N = s["N"], NF = s["NF"])
        @test a.ipd_frac_multi_peak ≈ s["agg"]["ipd_frac_multi_peak"] rtol = 1e-8
        @test a.p_resolved ≈ s["agg"]["p_resolved"] rtol = 1e-8 atol = 1e-12
        @test a.ueva_excess ≈ s["agg"]["ueva_excess"] rtol = 1e-6
        dw = GTp.residual_stat(MinRatioDownweight(), tr, sim.centroid; sigma_tot = 0.35)
        @test dw ≈ s["dw"] rtol = 1e-6
        @test collect(ueva_single(410.0, 46.0, 0.12, 0.05, 0.08)) ≈ F(s["ueva_single"]) rtol = 1e-12
        @test ueva_observed(520.0, 410.0, 0.12, 0.05) ≈ s["ueva_observed"] rtol = 1e-12
    end
end
