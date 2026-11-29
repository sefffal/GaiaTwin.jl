# Fractional accuracy σ_c of the partial-resolution centroid response
# c_frac(ρ_AL, ΔG) = (IPD centroid offset from the primary) / ρ_AL, for
# GaiaTempest's per-transit term σ² += (σ_c ρ_AL)² (coordinator request,
# 2026-11-02). Two components, both differences of c_frac (dimensionless):
#   model form  — E1 table (rung1p5_e1, noiseless single-PSF blend fit, what E's
#                 response_v1 table is built from) vs rung2_ref (noisy windows,
#                 watershed masking, data weights: the DR3 reference model);
#   instrument  — rms over rung2_ref variants that the DR3 targets cannot yet
#                 exclude: per-CCD LSF width ±23 %, asymmetric LSF (10 % trail),
#                 drift-scan shear (Rowell+2026 amplitude), model weights,
#                 on-board window centring.
# ρ_AC = 0 (the AL-only case); G = 10 (rung2_ref averaged over 400 transits).
#
# usage: julia --project=scripts scripts/cfrac_sigma.jl

using GaiaTwin, Printf, Statistics
const GT = GaiaTwin

const RAL = [50.0, 75.0, 100.0, 150.0, 200.0, 250.0, 300.0, 400.0]
const DG = [0.0, 0.5, 1.0, 2.0, 3.0, 5.0]
const NT = 400

function variant(ipd::GT.WatershedIPD; kw...)
    f = Dict(n => getfield(ipd, n) for n in fieldnames(GT.WatershedIPD))
    merge!(f, Dict(kw))
    GT.WatershedIPD(; f...)
end

function cfrac_e1(m, G, dG, r)
    c = 0.0
    for k in 1:8
        ph = GT.sampling_phases(1, 11 + k)
        c += GT.centroid_offset(m.ipd, m.optics, m.detector, m.windows, G, dG, [r], [0.0], ph...)[1]
    end
    return c / 8 / r
end

function cfrac_ref(m, ipd, G, dG, r)
    centres = ipd.centring === nothing ? nothing :
        GT.window_centres(ipd.centring, G, dG, fill(r, NT), zeros(NT), zeros(NT), GT.Xoshiro(7))
    c, flag = ccd_observations(ipd, m.optics, m.detector, m.windows, G, dG, fill(r, NT), zeros(NT);
                               seed = 11, centres)
    return mean(c) / r
end

function main()
    e1 = rung1p5_e1(); ref = rung2_ref(); G = 10.0
    vars = ["width" => variant(ref.ipd; ccd_width_spread = 0.23), "asym" => variant(ref.ipd; lsf_asym = 0.1),
            "shear" => variant(ref.ipd; shear_scale = 1.0), "wmodel" => variant(ref.ipd; weights = :model),
            "centring" => variant(ref.ipd; centring = OnboardCentring())]
    println("dG,rho_al,cfrac_e1,cfrac_ref,d_form,", join(first.(vars) .* "_d", ","), ",sig_instr,sig_c")
    for dG in DG, r in RAL
        ce = cfrac_e1(e1, G, dG, r); cr = cfrac_ref(ref, ref.ipd, G, dG, r)
        dv = [cfrac_ref(ref, v, G, dG, r) - cr for (_, v) in vars]
        si = sqrt(mean(dv .^ 2)); sc = sqrt(si^2 + (ce - cr)^2)
        @printf("%.1f,%.0f,%.4f,%.4f,%.4f,%s,%.4f,%.4f\n", dG, r, ce, cr, ce - cr,
                join((@sprintf("%.4f", d) for d in dv), ","), si, sc)
        flush(stdout)
    end
end
main()
