# FULL per-field-of-view response table of GaiaTwin `rung2_wfe` (model behaviour of commit 5231fe3) on the whole
# response_rung2_ref_v3 grid (20 G x 24 dG x 73 rho_al x 45 rho_ac), with the G axis extended at the faint end by
# five nodes (20, 20.5, 21, 21.5, 22: the "v3gridG22" grid, 25 G nodes). One G node per task. Nodes 1-20 are the
# v3 grid's, unchanged and in the same order, and every cell's random streams depend on its (dG, rho) indices only,
# never on G, so tasks 1-20 rebuild the v3-grid table value for value; the faint nodes reuse the same streams, as
# every G node of the v3 grid does.
#
#   julia --project=scripts scripts/rung2/fir_response/export_response_wfe_full.jl <out.arrow> <G index 1..25>
#   julia --project=scripts scripts/rung2/fir_response/export_response_wfe_full.jl trial <sub.arrow>
#
# Cell definition, columns and conventions are those of export_response_wfe.jl (the sub-table). Cells that are
# nodes of the sub-table's grid use the sub-table's random streams (its transit seeds and its on-board sampling
# phases), so the full table REPRODUCES THE SUB-TABLE EXACTLY there; all other cells use streams indexed on the
# full grid. `trial` computes a handful of sub-grid cells at G = 7 (plus a few new ones, for timing), compares
# every column with the existing sub-table and exits non-zero unless they are identical.
using GaiaTwin, Arrow, JSON
const GT = GaiaTwin
const TRIAL = ARGS[1] == "trial"
# full grid = response_rung2_ref_v3 axes, G extended to 22 (faint astrometric limit of a blended host, G ~ 21.25,
# plus the 2.5 log10(2) = 0.75 mag by which an equal twin's brighter star is fainter than the blend)
const G_AX = [2.0, 3.0, 4.0, 4.5, 5.0, 5.25, 5.5, 5.75, 6.0, 6.3, 6.5, 7.0, 8.0, 10.0, 12.0, 13.0, 14.5, 16.0, 17.0, 19.0,
              20.0, 20.5, 21.0, 21.5, 22.0]
const DG_AX = vcat([0.0, 0.05, 0.1, 0.25], collect(0.5:0.5:10.0))
const RAL_AX = vcat(collect(0.0:10.0:190.0), collect(200.0:25.0:975.0), collect(1000.0:100.0:3000.0))
const RAC_AX = vcat(collect(0.0:30.0:570.0), collect(600.0:100.0:3000.0))
# sub-table grid (export_response_wfe.jl)
const SG_AX = [6.0, 6.3, 6.5, 7.0, 8.0]
const SDG_AX = [0.0, 0.05, 0.1, 0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]
const SRAL_AX = vcat(collect(0.0:10.0:190.0), [200.0, 225.0, 250.0])
const SRAC_AX = RAC_AX
const NSEED = 16; const NPH = 8
const FULL_OFFSET = 50_000_000            # keeps the full-grid transit seeds clear of the sub-table's
v(x) = (μ = sum(x) / length(x); sum(abs2, x .- μ) / (length(x) - 1))
const SED = get(ENV, "GAIATWIN_SED", "")
SED == "phoenix" || error("set GAIATWIN_SED=phoenix: this table is defined on the PHOENIX colours")
GT.sed_library() === nothing && error("GAIATWIN_SED=phoenix but the PHOENIX table or the passband files were not found (GAIATWIN_SPECLIB, GAIATWIN_PASSBANDS)")
println("star colours: ", SED); flush(stdout)
m = rung2_wfe()
const ral = repeat(RAL_AX; inner = length(RAC_AX)); const rac = repeat(RAC_AX; outer = length(RAL_AX)); const n = length(ral)
const sral = repeat(SRAL_AX; inner = length(SRAC_AX)); const srac = repeat(SRAC_AX; outer = length(SRAL_AX)); const ns = length(sral)
# index of each full-grid (rho_al, rho_ac) cell in the sub-grid's list, 0 if it is not a sub-grid node
const SUBI = let d = Dict((sral[i], srac[i]) => i for i in 1:ns); [get(d, (ral[i], rac[i]), 0) for i in 1:n]; end
const NAMES = ("rho_al", "rho_ac", "p_mp", "p_sm", "c_frac", "c_var", "c_var_iso", "sigma_c_twin",
               "c_frac_fov1", "c_frac_fov2", "c_var_fov1", "c_var_fov2", "sigma_c_twin_fov1", "sigma_c_twin_fov2",
               # noise-cancelled response: every transit minus the single-star transit with the SAME seed (same
               # sub-pixel phases, same noise draws), and its Monte Carlo standard error
               "c_frac_cv", "c_frac_cv_fov1", "c_frac_cv_fov2", "c_frac_se", "c_frac_se_fov1", "c_frac_se_fov2")

"""All cells `cells` (indices into the full (rho_al, rho_ac) list) of one (G, dG) node; returns one tuple per cell."""
function node(G, a, viso, cells)
    dg = DG_AX[a]; f = 10^(-0.4dg)
    insub = G in SG_AX && dg in SDG_AX; as = insub ? findfirst(==(dg), SDG_AX) : 0
    sm = zeros(n)
    for k in 1:NPH
        sm .+= GT.resolve_prob(m.onboard, m.optics, m.detector, G, dg, ral, rac, GT.sampling_phases(n, 101 + k; sm = true)...)
    end
    if insub                                  # the sub-table's own on-board sampling phases on its own cells
        ssm = zeros(ns)
        for k in 1:NPH
            ssm .+= GT.resolve_prob(m.onboard, m.optics, m.detector, G, dg, sral, srac, GT.sampling_phases(ns, 101 + k; sm = true)...)
        end
        for i in 1:n; SUBI[i] > 0 && (sm[i] = ssm[SUBI[i]]); end
    end
    out = []
    for i in cells
        ct = Vector{Vector{Float64}}(undef, 2); dt_ = Vector{Vector{Float64}}(undef, 2); mp = 0.0
        for fv in 1:2
            seed = insub && SUBI[i] > 0 ? 1000SUBI[i] + 37as + 500000fv : FULL_OFFSET + 1000i + 37a + 500000fv
            c, fl = ccd_observations(m.ipd, m.optics, m.detector, m.windows, G, dg, fill(ral[i], NSEED), fill(rac[i], NSEED);
                                     seed = seed, fov = fill(fv, NSEED))
            ct[fv] = vec(sum(c; dims = 1)) ./ size(c, 1); mp += sum(fl) / length(fl) / 2
            z, _ = ccd_observations(m.ipd, m.optics, m.detector, m.windows, G, 30.0, fill(ral[i], NSEED), fill(rac[i], NSEED);
                                    seed = seed, fov = fill(fv, NSEED))
            dt_[fv] = ct[fv] .- vec(sum(z; dims = 1)) ./ size(z, 1)
        end
        se(x) = ral[i] > 0 ? sqrt(v(x) / length(x)) / ral[i] : 0.0
        all_ = vcat(ct...); mean_(x) = sum(x) / length(x)
        fr(x) = ral[i] > 0 ? x / ral[i] : f / (1 + f)
        sg(x) = ral[i] > 0 ? sqrt(max(x - viso, 0.0)) / ral[i] : 0.0
        push!(out, Float32.((ral[i], rac[i], mp, sm[i] / NPH, fr(mean_(all_)), v(all_), viso, sg(v(all_)),
                             fr(mean_(ct[1])), fr(mean_(ct[2])), v(ct[1]), v(ct[2]), sg(v(ct[1])), sg(v(ct[2])),
                             fr((mean_(dt_[1]) + mean_(dt_[2])) / 2), fr(mean_(dt_[1])), fr(mean_(dt_[2])),
                             sqrt(se(dt_[1])^2 + se(dt_[2])^2) / 2, se(dt_[1]), se(dt_[2]))))
    end
    return out
end
function viso_of(G)
    ci, _ = ccd_observations(m.ipd, m.optics, m.detector, m.windows, G, 30.0, zeros(400), zeros(400); seed = 7919, fov = fill(1, 400))
    return v(vec(sum(ci; dims = 1)) ./ size(ci, 1))
end

if TRIAL && length(ARGS) > 2            # timing / robustness probe: trial <sub.arrow> probe
    cells = [findfirst(i -> ral[i] == x && rac[i] == y, 1:n) for (x, y) in ((0.0, 0.0), (50.0, 0.0), (200.0, 300.0), (600.0, 0.0), (1500.0, 900.0), (3000.0, 3000.0))]
    for G in (2.0, 5.0, 10.0, 13.0, 14.5, 19.0, 20.0, 21.0, 22.0), a in (1, 10, 24)
        t1 = time(); rows = node(G, a, viso_of(G), cells)
        println("G=$G dG=$(DG_AX[a]): $(round(time() - t1; digits = 2)) s; c_frac ", [round(r[5]; digits = 3) for r in rows], " c_var ", [round(r[6]; sigdigits = 2) for r in rows]); flush(stdout)
    end
    exit(0)
end
if TRIAL
    ref = Arrow.Table(ARGS[2]); G = 7.0; viso = viso_of(G)
    key = Dict((ref.G[r], ref.dG[r], Float64(ref.rho_al[r]), Float64(ref.rho_ac[r])) => r for r in 1:length(ref.G))
    pick(al, ac) = [findfirst(i -> ral[i] == x && rac[i] == y, 1:n) for x in al for y in ac]
    cells = pick([0.0, 30.0, 100.0, 250.0], [0.0, 300.0, 1000.0]); new = pick([500.0, 1500.0], [0.0, 600.0])
    nbad = 0; ncmp = 0
    for dg in (0.0, 1.0, 3.0)
        a = findfirst(==(dg), DG_AX); t0 = time(); rows = node(G, a, viso, cells); dt = time() - t0
        for row in rows
            r = key[(G, dg, Float64(row[1]), Float64(row[2]))]
            for (j, k) in enumerate(NAMES)
                Symbol(k) in propertynames(ref) || continue
                x = getproperty(ref, Symbol(k))[r]; global ncmp += 1
                if !(x === row[j] || (isnan(x) && isnan(row[j])))
                    global nbad += 1; println("MISMATCH G=$G dG=$dg rho=($(row[1]), $(row[2])) $k: sub-table $x, here $(row[j])")
                end
            end
        end
        println("dG = $dg: $(length(rows)) sub-grid cells in $(round(dt; digits = 1)) s (includes the on-board pass)"); flush(stdout)
    end
    t1 = time(); node(G, findfirst(==(6.0), DG_AX), viso, new); dt1 = (time() - t1)
    println("$(length(new)) new cells (dG = 6): $(round(dt1; digits = 1)) s including the on-board pass over the whole node")
    for row in node(G, findfirst(==(2.0), DG_AX), viso, pick([300.0, 1000.0, 2000.0, 3000.0], [0.0]))
        println("G=7 dG=2 rho_al=$(row[1]): raw c_frac*rho = $(row[9] * row[1]) mas, noise-cancelled = $(row[16] * row[1]) +- $(row[19] * row[1]) mas (fov 1)")
    end
    println(nbad == 0 ? "TRIAL PASSED: $ncmp values identical to the sub-table" : "TRIAL FAILED: $nbad of $ncmp values differ")
    exit(nbad == 0 ? 0 : 1)
end

gi = parse(Int, ARGS[2]); G = G_AX[gi]
col = Dict(k => Float32[] for k in NAMES); Gc = Float64[]; dGc = Float64[]
t0 = time(); viso = viso_of(G)
for a in eachindex(DG_AX)
    for row in node(G, a, viso, 1:n)
        push!(Gc, G); push!(dGc, DG_AX[a])
        for (j, k) in enumerate(NAMES); push!(col[k], row[j]); end
    end
    println("G = $G, dG = $(DG_AX[a]) done, $(round((time() - t0) / 60; digits = 1)) min elapsed"); flush(stdout)
end
meta = Dict("model" => "GaiaTwin rung2_wfe (behaviour of commit 5231fe3)", "sed_source" => SED, "params" => sprint(show, m), "nseed_per_fov" => string(NSEED),
            "note" => "per-field-of-view response on the full v3 grid; identical to the sub-table on its cells; for rho_al < 0 use the other field of view's column at |rho_al|; pooled columns include the field-of-view-signed shift as variance",
            "axes" => JSON.json(Dict("G" => [G], "dG" => DG_AX, "rho_al" => RAL_AX, "rho_ac" => RAC_AX)),
            "order" => "G, dG, rho_al, rho_ac (rho_ac fastest)",
            "G_convention" => "G is the PRIMARY's magnitude; the secondary is dG fainter")
mkpath(dirname(abspath(ARGS[1])))
Arrow.write(ARGS[1], merge((; G = Gc, dG = dGc), (; (Symbol(k) => col[k] for k in NAMES)...)); metadata = meta, compress = :zstd)
println("wrote ", ARGS[1], ", ", length(Gc), " rows")
