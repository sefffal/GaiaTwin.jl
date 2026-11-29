# Per-transit response table for GaiaTempest's partial-resolution hook
# (fwdmodel/PartialResolution.jl). Same schema, axes and row order as
# fwdmodel/tables/response_v1.arrow (export_tables.py), so `PartialResolution.load`
# reads it unchanged:
#   columns G, dG, rho_al, rho_ac, p_mp, p_sm, c_frac; rows ordered
#   G, dG, rho_al, rho_ac (rho_ac fastest); each value averaged over 8 phases.
#   c_frac = IPD centroid offset from the PRIMARY / rho_al (f/(1+f) at rho_al = 0).
#
#   julia --project=scripts scripts/export_response.jl [model] [out.arrow] [coarse]
# model: rung1p5_e1 (default), rung1_v1, or rung2_ref.
#
# rung2_ref (noisy-window watershed IPD) has no noiseless
# centroid_offset: each cell is `centroid_scatter`, NSEED independent transits with
# their own phases and window noise. Extra columns: c_var (per-transit seed variance
# of the centroid, mas²), c_var_iso (the same for a single star at this G) and
# sigma_c_twin = √max(c_var − c_var_iso, 0)/rho_al, GaiaTwin's own per-transit
# response error for reference-SBC fits (evaluated at the fit's model state, like
# σ_c v2 for real data). `coarse` thins the ρ and ΔG axes (≈ 9× fewer cells) for a
# local run; the full grid (≈ 580k cells) is a fir job. A 4th argument lists G values
# ("2,3,4") for a supplement on the same ρ/ΔG axes, a 5th the ΔG values ("-" = default),
# and a 6th "fine" halves the ρ steps. G is the PRIMARY's magnitude.
# scripts/merge_response.py joins the pieces into one rectilinear table.

using GaiaTwin, Arrow, JSON
const GT = GaiaTwin

const G_AX = [5.0, 8.0, 10.0, 12.0, 13.0, 14.5, 16.0, 17.0, 19.0]
const DG_AX = collect(0.0:0.5:10.0)
const RAL_AX = vcat(collect(0.0:10.0:190.0), collect(200.0:25.0:975.0), collect(1000.0:100.0:3000.0))
const RAC_AX = vcat(collect(0.0:30.0:570.0), collect(600.0:100.0:3000.0))
const NPH = 8
const NSEED = 16
const RAL_COARSE = vcat(collect(0.0:20.0:180.0), collect(200.0:50.0:950.0), collect(1000.0:250.0:3000.0))
const RAC_COARSE = vcat(collect(0.0:60.0:540.0), collect(600.0:300.0:3000.0))
const DG_COARSE = collect(0.0:1.0:10.0)

function main_twin(out, coarse::Bool; Gs = G_AX, dGs = nothing, fine = false)
    m = rung2_ref()
    RAL, RAC, DG = coarse ? (RAL_COARSE, RAC_COARSE, DG_COARSE) : (RAL_AX, RAC_AX, DG_AX)
    dGs === nothing || (DG = dGs)
    if fine                                  # midpoints added: a ρ grid twice as fine (interpolation test)
        RAL = sort(vcat(RAL, (RAL[1:end-1] .+ RAL[2:end]) ./ 2))
        RAC = sort(vcat(RAC, (RAC[1:end-1] .+ RAC[2:end]) ./ 2))
    end
    ral = repeat(RAL; inner = length(RAC)); rac = repeat(RAC; outer = length(RAL)); n = length(ral)
    cols = Dict(k => Float64[] for k in ("G", "dG"))
    fcols = Dict(k => Float32[] for k in ("rho_al", "rho_ac", "p_mp", "p_sm", "c_frac", "c_var", "c_var_iso", "sigma_c_twin"))
    for G in Gs
        t0 = time()
        ci, _ = ccd_observations(m.ipd, m.optics, m.detector, m.windows, G, 30.0, zeros(400), zeros(400); seed = 7919)
        cit = vec(sum(ci; dims = 1)) ./ size(ci, 1); μ = sum(cit) / 400
        viso = sum(abs2, cit .- μ) / 399
        for (a, dg) in enumerate(DG)
            f = 10^(-0.4dg)
            sm = zeros(n)
            for k in 1:NPH
                sm .+= GT.resolve_prob(m.onboard, m.optics, m.detector, G, dg, ral, rac, GT.sampling_phases(n, 101 + k; sm = true)...)
            end
            res = Vector{Any}(undef, n)
            Threads.@threads for i in 1:n
                res[i] = centroid_scatter(m.ipd, m.optics, m.detector, m.windows, G, dg, ral[i], rac[i];
                                          nseeds = NSEED, seed = 1000i + 37a, c_var_iso = viso)
            end
            append!(cols["G"], fill(G, n)); append!(cols["dG"], fill(dg, n))
            append!(fcols["rho_al"], ral); append!(fcols["rho_ac"], rac)
            append!(fcols["p_mp"], [r.p_mp for r in res]); append!(fcols["p_sm"], sm ./ NPH)
            append!(fcols["c_frac"], [ral[i] > 0 ? res[i].c_mean / ral[i] : f / (1 + f) for i in 1:n])
            append!(fcols["c_var"], [r.c_var for r in res]); append!(fcols["c_var_iso"], fill(viso, n))
            append!(fcols["sigma_c_twin"], [ral[i] > 0 ? sqrt(max(res[i].c_var - viso, 0.0)) / ral[i] : 0.0 for i in 1:n])
        end
        println("G = $G done in $(round(time() - t0; digits = 1)) s"); flush(stdout)
    end
    meta = Dict("model" => "GaiaTwin rung2_ref", "params" => sprint(show, m), "nseed" => string(NSEED),
                "note" => "noisy-window IPD; c_frac = seed-mean centroid offset from the primary / rho_al; c_var = per-transit seed variance (mas^2); sigma_c_twin = sqrt(max(c_var - c_var_iso, 0)) / rho_al",
                "axes" => JSON.json(Dict("G" => Gs, "dG" => DG, "rho_al" => RAL, "rho_ac" => RAC)),
                "order" => "G, dG, rho_al, rho_ac (rho_ac fastest)",
                "G_convention" => "G is the PRIMARY's magnitude (PairScene / ccd_observations); the secondary is dG fainter")
    mkpath(dirname(out))
    tbl = (G = cols["G"], dG = cols["dG"], rho_al = fcols["rho_al"], rho_ac = fcols["rho_ac"], p_mp = fcols["p_mp"],
           p_sm = fcols["p_sm"], c_frac = fcols["c_frac"], c_var = fcols["c_var"], c_var_iso = fcols["c_var_iso"],
           sigma_c_twin = fcols["sigma_c_twin"])
    Arrow.write(out, tbl; metadata = meta, compress = :zstd)
    println("wrote $out, $(length(tbl.G)) rows")
end

function main(tag = "rung1p5_e1", out = joinpath(dirname(@__DIR__), "tables", "response_$(tag).arrow"), coarse = false;
              Gs = G_AX, dGs = nothing, fine = false)
    tag == "rung2_ref" && return main_twin(out, coarse; Gs, dGs, fine)
    m = tag == "rung1p5_e1" ? rung1p5_e1() : tag == "rung1_v1" ? rung1_v1() : error("model $tag")
    ral = repeat(RAL_AX; inner = length(RAC_AX))
    rac = repeat(RAC_AX; outer = length(RAL_AX))
    n = length(ral)
    cols = Dict(k => Float64[] for k in ("G", "dG"))
    fcols = Dict(k => Float32[] for k in ("rho_al", "rho_ac", "p_mp", "p_sm", "c_frac"))
    for G in G_AX
        t0 = time()
        res = Vector{NTuple{3,Vector{Float64}}}(undef, length(DG_AX))
        Threads.@threads for a in eachindex(DG_AX)
            dg = DG_AX[a]
            mp = zeros(n); sm = zeros(n); cf = zeros(n)
            for k in 1:NPH
                ph = GT.sampling_phases(n, 11 + k)
                phs = GT.sampling_phases(n, 101 + k; sm = true)
                mp .+= GT.multipeak_prob(m.multipeak, m.optics, m.detector, m.windows, G, dg, ral, rac, ph...)
                sm .+= GT.resolve_prob(m.onboard, m.optics, m.detector, G, dg, ral, rac, phs...)
                cf .+= GT.centroid_offset(m.ipd, m.optics, m.detector, m.windows, G, dg, ral, rac, ph...)
            end
            f = 10^(-0.4dg)
            res[a] = (mp ./ NPH, sm ./ NPH, [r > 0 ? c / NPH / r : f / (1 + f) for (c, r) in zip(cf, ral)])
        end
        for (a, dg) in enumerate(DG_AX)
            append!(cols["G"], fill(G, n)); append!(cols["dG"], fill(dg, n))
            append!(fcols["rho_al"], ral); append!(fcols["rho_ac"], rac)
            append!(fcols["p_mp"], res[a][1]); append!(fcols["p_sm"], res[a][2]); append!(fcols["c_frac"], res[a][3])
        end
        println("G = $G done in $(round(time() - t0; digits = 1)) s"); flush(stdout)
    end
    meta = Dict("model" => "GaiaTwin $tag", "params" => sprint(show, m),
                "note" => "GaiaTwin export; transits on the DR3 astrometric span. p_sm uses the full SM field (rung 1.5).",
                "axes" => JSON.json(Dict("G" => G_AX, "dG" => DG_AX, "rho_al" => RAL_AX, "rho_ac" => RAC_AX)),
                "order" => "G, dG, rho_al, rho_ac (rho_ac fastest)")
    mkpath(dirname(out))
    tbl = (G = cols["G"], dG = cols["dG"], rho_al = fcols["rho_al"], rho_ac = fcols["rho_ac"],
           p_mp = fcols["p_mp"], p_sm = fcols["p_sm"], c_frac = fcols["c_frac"])
    Arrow.write(out, tbl; metadata = meta, compress = :zstd)
    println("wrote $out, $(length(tbl.G)) rows")
end

main(get(ARGS, 1, "rung1p5_e1"), length(ARGS) >= 2 ? ARGS[2] : joinpath(dirname(@__DIR__), "tables", "response_$(get(ARGS, 1, "rung1p5_e1")).arrow"),
     get(ARGS, 3, "") == "coarse";
     Gs = length(ARGS) >= 4 ? parse.(Float64, split(ARGS[4], ',')) : G_AX,    # e.g. "2,3,4" for a bright-end supplement
     dGs = length(ARGS) >= 5 && ARGS[5] != "-" ? parse.(Float64, split(ARGS[5], ',')) : nothing,
     fine = get(ARGS, 6, "") == "fine")
