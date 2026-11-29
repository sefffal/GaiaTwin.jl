# σ_blend table for the tier-1/2 RV likelihoods (DR4 RV design doc §A1): the RMS,
# and the 90th percentile, of (single-template CCF RV − light-weighted RV) of a
# two-component composite, versus line separation Δv, secondary light fraction w,
# vbroad and G_RVS. Nuisance space: primary Teff ∈ {4500, 5500, 6500} K (log g
# 4.5), secondary 0 / 500 / 1000 K cooler, and photon noise at G_RVS (40 draws).
#
#   julia --project=scripts scripts/rvs/sigma_blend_table.jl [out.csv]
using GaiaTwin, Printf, Random, Statistics
const GT = GaiaTwin

function main(out = joinpath(dirname(dirname(@__DIR__)), "tables", "sigma_blend_v1.csv"))
    lib = RVSLibrary(); inst = RVSInstrument()
    lnλ = GT.pixel_grid(inst)
    DV = [0.0, 5.0, 10.0, 15.0, 20.0, 26.0, 35.0, 50.0, 75.0]
    W = [0.05, 0.1, 0.2, 0.33, 0.5]
    VB = [0.0, 10.0, 30.0]
    GR = [8.0, 10.0, 12.0]
    mkpath(dirname(out))
    open(out, "w") do io
        println(io, "dv_kms,w2,vbroad_kms,grvs,rms_kms,p90_kms,mean_kms,n")
        for vb in VB, gr in GR, dv in DV, w in W
            d = Float64[]
            Ne = inst.t_exp * 10^(-0.4 * (gr - GT.ZP_GRVS))
            rng = Xoshiro(round(Int, 1000dv + 100w + vb + 10gr))
            for T1 in (4500.0, 5500.0, 6500.0), dT in (0.0, 500.0, 1000.0)
                s1 = broaden(lib, GT.library_spectrum(lib, T1, 4.5), vb)
                s2 = broaden(lib, GT.library_spectrum(lib, max(T1 - dT, 3000.0), 4.5), vb)
                tm = GT.sample_shifted(lib, s1, 0.0, lnλ)
                clean = composite_pixels(lib, inst, (s1, s2), (0.0, dv), (Ne * (1 - w), Ne * w))
                for _ in 1:40
                    obs = clean .+ sqrt.(max.(clean, 0) .+ inst.ron^2) .* randn(rng, length(clean))
                    push!(d, GT.ccf_rv(obs, tm, inst) - w * dv)
                end
            end
            q = sort(abs.(d))
            @printf(io, "%.0f,%.2f,%.0f,%.0f,%.4f,%.4f,%.4f,%d\n", dv, w, vb, gr, sqrt(mean(abs2, d)),
                    q[round(Int, 0.9length(q))], mean(d), length(d))
        end
    end
    println("wrote $out")
end
main(ARGS...)
