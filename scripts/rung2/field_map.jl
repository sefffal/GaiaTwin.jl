# Focal-plane map of the AL image width and of the single-star colour shift for a field-dependent
# wavefront, against the published ranges (FWHM 1.65-2.65 px across CCDs, typical strip means
# 1.80-2.07 px; colour shift 0-6 mas per inverse micron, corner CCDs 10-18).
#   julia --project=scripts scripts/rung2/field_map.jl
using GaiaTwin, Printf
const GT = GaiaTwin
m = rung2_ref()
ipd = GT.WatershedIPD(; Dict{Symbol,Any}(f => getfield(m.ipd, f) for f in fieldnames(typeof(m.ipd)))..., weights = :model)
mean_(x) = sum(x) / length(x)
T143 = GT.teff_of_nu(1.43)
function chroma(o, k, row)
    # position shift of a single star fitted with the default-colour template, slope against nu_eff (noise-free tables)
    νs = Float64[]; xs = Float64[]
    tm = psf2d(o; fov = 1, ccd = k, row, teff = T143)
    for te in (3400.0, 4000.0, 5000.0, 6400.0, 8000.0)
        tt = psf2d(o; fov = 1, ccd = k, row, teff = te)
        # ML position of tt against tm: zero of sum tt * d ln tm / dx on the AL profile (AC-summed)
        x, l = GT.lsf_al(tt); _, lm = GT.lsf_al(tm)
        best = 0.0; bv = Inf
        for sh in -20.0:0.25:20.0
            sc = 0.0
            for i in 20:length(x)-20
                (abs(x[i]) < 500) || continue
                j = i - sh / (x[2] - x[1]); j0 = floor(Int, j); t = j - j0
                mv = (1 - t) * lm[j0] + t * lm[j0+1]; dm = ((1 - t) * (lm[j0+1] - lm[j0-1]) + t * (lm[j0+2] - lm[j0])) / (2 * (x[2] - x[1]))
                mv > 1e-8 && (sc += l[i] * dm / mv)
            end
            abs(sc) < bv && ((bv, best) = (abs(sc), sh))
        end
        push!(νs, nu_eff(te)); push!(xs, best)
    end
    νm = mean_(νs); return sum((νs .- νm) .* (xs .- mean_(xs))) / sum(abs2, νs .- νm)
end
configs = [("uniform", (;)),
           ("defocus 40/25", (; ccd_defocus = 40.0, row_defocus = 25.0, n_rows = 3)),
           ("defocus 60/40", (; ccd_defocus = 60.0, row_defocus = 40.0, n_rows = 3)),
           ("defocus 40/25 + coma 0.6/0.4", (; ccd_defocus = 40.0, row_defocus = 25.0, ccd_coma = 0.6, row_coma = 0.4, n_rows = 3))]
for (tag, kw) in configs
    o = WFEOptics(; wfe = WFE(coma_al = 12.0), sigma_al = 22.4, sigma_ac = 322.0, kw...)
    println("== ", tag)
    for row in 1:o.n_rows
        fw = [lsf_moments(psf2d(o; fov = 1, ccd = k, row, teff = T143)).fwhm / GT.PIX_AL for k in 1:9]
        ch = [chroma(o, k, row) for k in (1, 5, 9)]
        @printf("  row %d  FWHM px by strip: %s   colour shift (strips 1, 5, 9): %s\n", row, join([@sprintf("%.2f", f) for f in fw], " "), join([@sprintf("%.1f", c) for c in ch], " "))
    end
    flush(stdout)
end
println("done")
