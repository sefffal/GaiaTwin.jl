# Does the σ_c floor scale with ρ_AL? Fits b·ρ_AL vs a constant floor f (mas) vs none to the
# per-bin calibration (tables/sigma_c_<tag>.csv) for ρ_AL ≥ 150 mas, counting the bins where the
# model already exceeds DR3 as s = 0 ± 0.001. Run from the repo root.
using GaiaTwin, Printf
const GT = GaiaTwin
const DG_MID = Dict(-0.1 => 0.45, 1.0 => 1.75, 2.5 => 3.25, 4.0 => 5.5)
e1 = rung1p5_e1()
function cfrac(dG, r; G = 8.0)
    c = 0.0
    for k in 1:8
        c += GT.centroid_offset(e1.ipd, e1.optics, e1.detector, e1.windows, G, dG, [r], [0.0], GT.sampling_phases(1, 11 + k)...)[1]
    end
    c / 8 / r
end
for tag in ("rung2_ref", "rung2_wc")
L = readlines("tables/sigma_c_$tag.csv"); h = split(L[1], ',')
rows = filter(r -> r["G_lo"] == "-Inf" && r["G_hi"] == "Inf", [Dict(zip(h, split(l, ','))) for l in L[2:end]])
P(r, k) = parse(Float64, r[k])
ρ = [P(r, "rho_al_rms") for r in rows]; d = [DG_MID[P(r, "dG_lo")] for r in rows]
c = [cfrac(d[i], ρ[i]) for i in eachindex(rows)]
s = [P(r, "s") for r in rows]; e = [max((P(r, "s_hi") - P(r, "s_lo")) / 2, 0.001) for r in rows]
over = [r["over"] == "true" for r in rows]
# per-transit σ in mas, compared as s_eff = σ_t / ρ_AL
models = Dict(
  "b ∝ ρ_AL (v1)" => (p, i) -> sqrt(((p[1] + p[2] * min(d[i], 2.5)) * c[i])^2 + p[3]^2),
  "const floor f (mas)" => (p, i) -> sqrt(((p[1] + p[2] * min(d[i], 2.5)) * c[i])^2 + (p[3] / ρ[i])^2),
  "no floor" => (p, i) -> (p[1] + p[2] * min(d[i], 2.5)) * c[i])
grids = Dict("b ∝ ρ_AL (v1)" => 0.0:0.00025:0.006, "const floor f (mas)" => 0.0:0.05:1.5, "no floor" => 0.0:0.0)
sel = findall(>=(150), ρ)
for (name, f, bs) in (("b ∝ ρ_AL", models["b ∝ ρ_AL (v1)"], 0.0:0.00025:0.004), ("const f mas", models["const floor f (mas)"], 0.0:0.05:1.5))
    prof = [minimum(sum(((f((a0, 0.0, b), i) - s[i]) / e[i])^2 for i in sel) for a0 in 0.0:0.0025:0.15) for b in bs]
    χmin = minimum(prof); lim = bs[findlast(<=(χmin + 4), prof)]
    @printf("%s %-12s ρ≥150: best %.4g, 95%% upper limit %.4g (Δχ²=4); per-transit at 500 mas: %.2f mas
", tag, name, bs[argmin(prof)], lim, name == "b ∝ ρ_AL" ? 500lim : lim)
end
for i in sel
    @printf("   ΔG %.2f ρ_AL %4.0f  s %.4f ± %.4f over=%s  (s·ρ_AL = %.2f mas)
", d[i], ρ[i], s[i], e[i], over[i], s[i]*ρ[i])
end
end
