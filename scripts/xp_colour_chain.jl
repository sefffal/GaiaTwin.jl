# XP colour chain: blend XP colour → ν_eff → AF chromatic
# bias, vs ρ, ΔG and the components' colour difference.
#
# In DR3 a 5p source's IPD uses the LSF calibrated at its mean XP ν_eff
# (`nu_eff_used_in_astrometry`, Lindegren+2021 §3). For a blend that ν_eff is the
# colour of whatever the XP windows saw, while the AF fit sees a different light
# mix. Two error terms, both constant per source (ν_eff is one number for the
# whole mission), so a 5p fit cannot absorb them (the AL direction rotates with
# scan angle) and they add their square to the UEVA excess:
#   (a) location: chromatic shift k_c(ν − ν_used) per component, k_c differing
#       by CCD and FoV. k_c from Lindegren+2021 Fig. A.7 (default-colour IPD, WC1,
#       late mission): ≈ −4…+5 mas µm across the 10 CCD/FoV curves shown, rms
#       ≈ 3 mas µm. This is the intrinsic chromaticity the LSF calibration removes.
#   (b) width: diffraction width ∝ λ, so each component's LSF has its own width
#       while the template is that of ν_used. 1-D least-squares fit of the
#       ν_used template to the two-component profile, against the same fit with
#       both components at ν_used.
#
# usage: julia --project=scripts scripts/xp_colour_chain.jl

using GaiaTwin, Random, Statistics, Printf
const GT = GaiaTwin

nu_eff(c) = 1.76 - 1.61 / π * atan(0.531c)            # Lindegren+2021 Eq. 1, µm⁻¹
const K_RMS = 3.0                                      # mas µm, Fig. A.7

# 1-D AL LSF for a spectrum with ⟨1/λ⟩ = ν: the rung-1 Gaussian passband weights
# shifted in centre so their photon-weighted mean wavenumber is ν
function lsf_al(ν; blur = 47.0, step = 0.5, half = 3000.0)
    lam = collect(range(0.33, 1.05; length = 37))
    function weights(lc)
        w = exp.(-0.5 .* ((lam .- lc) ./ 0.17) .^ 2) .* (lam .>= 0.33) .* (lam .<= 1.05)
        w ./ sum(w)
    end
    lo, hi = 0.40, 0.95
    for _ in 1:60                                       # bisect the centre
        mid = (lo + hi) / 2
        sum(weights(mid) ./ lam) > ν ? (lo = mid) : (hi = mid)
    end
    w = weights((lo + hi) / 2)
    x = collect(-half:step:half)
    prof = zeros(length(x))
    for (wi, l) in zip(w, lam)
        k = GT.D_AL / (l * 1e-6) / GT.MAS_PER_RAD
        @. prof += wi * sinc(k * x)^2 * k
    end
    kk = collect(-4blur:step:4blur); g = exp.(-0.5 .* (kk ./ blur) .^ 2); g ./= sum(g)
    prof = GT.np_convolve_same(prof, g)
    nb = round(Int, GT.PIX_AL / step); prof = GT.np_convolve_same(prof, fill(1.0 / nb, nb)) .* GT.PIX_AL
    return x, prof
end
function sample(x, p, at)                              # linear interpolation, uniform x
    h = x[2] - x[1]
    map(at) do a
        u = (a - x[1]) / h; i = clamp(floor(Int, u) + 1, 1, length(x) - 1); t = clamp(u - (i - 1), 0, 1)
        (1 - t) * p[i] + t * p[i+1]
    end
end

# least-squares AL location of template (x, p) against data d at sample centres s
function fit_loc(x, p, s, d; x0 = 0.0)
    best = (Inf, x0)
    for c in x0-40:0.1:x0+40
        m = sample(x, p, s .- c); A = sum(m .* d) / sum(m .^ 2)
        r = sum((d .- A .* m) .^ 2); r < best[1] && (best = (r, c))
    end
    return best[2]
end

# AF fit weight on the secondary: the single-PSF fit absorbs a companion inside
# ~0.1″ and none of one beyond ~0.3″ (rung-1.5 g_flux behaviour)
af_weight(ρ) = clamp((300 - ρ) / 200, 0, 1)

function main()
    xp = XPWindows(); rng = Xoshiro(1)
    s = collect(-5.5:1:5.5) .* GT.PIX_AL                # 12 AF samples
    println("MG1,dG,rho_mas,bprp1,bprp2,dnu12,nu_used_minus_nu_af,sig_loc_mas,sig_width_mas,ueva_mas2")
    for MG1 in (3.5, 5.5, 7.5), dG in (0.0, 0.25, 0.5, 1.0, 2.0, 3.0), ρ in (30.0, 70.0, 100.0, 300.0, 700.0, 1500.0)
        c1 = GT.ms_colour_mags(MG1); c2 = GT.ms_colour_mags(MG1 + dG)
        b1, b2 = c1.MBP - c1.MRP, c2.MBP - c2.MRP
        ν1, ν2 = nu_eff(b1), nu_eff(b2)
        # XP mean colour over random scan angles (window on the primary)
        θ = 2π .* rand(rng, 200)
        fx = mean(GT.xp_fraction.(Ref(xp), ρ .* cos.(θ), ρ .* sin.(θ)))
        F(m) = 10^(-0.4m)
        bp = F(c1.MBP) + fx * F(c2.MBP); rp = F(c1.MRP) + fx * F(c2.MRP)
        ν_used = nu_eff(-2.5log10(bp / rp))
        # what the AF fit sees: G-flux weights, secondary scaled by af_weight
        wf = 10^(-0.4dG) * af_weight(ρ); β = wf / (1 + wf)
        ν_af = (1 - β) * ν1 + β * ν2
        σloc = K_RMS * abs(ν_af - ν_used)
        # width term along scan, mean over scan angles (|ρ_AL| = ρ|cos θ|)
        σw = 0.0
        if ρ <= 300
            xu, pu = lsf_al(ν_used); x1, p1 = lsf_al(ν1); x2, p2 = lsf_al(ν2)
            f2 = 10^(-0.4dG); errs = Float64[]
            for th in range(0, π / 2; length = 5)
                ra = ρ * cos(th); xc = f2 * ra / (1 + f2)
                d_true = sample(x1, p1, s) .+ f2 .* sample(x2, p2, s .- ra)
                d_ref = sample(xu, pu, s) .+ f2 .* sample(xu, pu, s .- ra)
                push!(errs, fit_loc(xu, pu, s, d_true; x0 = xc) - fit_loc(xu, pu, s, d_ref; x0 = xc))
            end
            σw = sqrt(mean(errs .^ 2))
        end
        @printf("%.1f,%.2f,%.0f,%.3f,%.3f,%.4f,%.4f,%.4f,%.4f,%.5f\n", MG1, dG, ρ, b1, b2, ν1 - ν2,
                ν_used - ν_af, σloc, σw, σloc^2 + σw^2)
    end
end
main()
