# Add the per-transit source-creation detection probability `p_det` to a per-field-of-view response table.
#
#   julia +1.12.1 -t 4 --project=scripts scripts/onground/export_detection.jl \
#         <parent table.arrow> <sm_components.arrow> <detection_fit.json> <out.arrow>
#
# The output is the parent table, every column and row unchanged, plus one column
#   p_det   P(the companion yields a detection matched to its OWN catalogue source in this field-of-view transit):
#           on-board detection with its own window (the parent's p_sm route), on-board detection inside the
#           primary's conflict box, and on-ground (IDU multi-peak) detection, times the N14 contrast veto S; closed
#           at the table's edge to S(ΔG, ρ), the value GaiaTempest uses beyond the extent (scripts/onground/model.jl).
# and new metadata: table_version = <parent>/det2, parent_table_version, detection_* keys (model, parameters, inputs,
# the GaiaTwin commit of this export). `p_sm` keeps its meaning (the parent's on-board resolution probability, veto
# included) and is no longer the probability to use for catalogue resolution or detection flags: use `p_det`.
# The sm_components file must be on the parent's grid (scripts/onground/sm_components.jl run on the parent).

include(joinpath(@__DIR__, "model.jl"))

const PARENT, COMPF, FITF, OUT = ARGS[1], ARGS[2], ARGS[3], ARGS[4]
isfile(OUT) && error("$OUT exists; the export never overwrites a table")
t = Arrow.Table(PARENT)
g = load_grid(COMPF)
fit = JSON.parsefile(FITF)
θ = DetParams(e0 = fit["e0"], e1 = fit["e1"], e2 = fit["e2"], eps_gr = fit["eps_gr"])
# the fit must have been made with the VPU threshold of this GaiaTwin (model.jl applies ONB.inner.vpu)
get(fit, "version", "") == "det2" || error("$FITF is not a det2 fit (no VPU threshold); refit with calibrate.jl")
for f in fieldnames(VPUThreshold)
    fit["threshold"][string(f)] == getfield(ONB.inner.vpu, f) ||
        error("$FITF was fitted with VPU $f = $(fit["threshold"][string(f)]), GaiaTwin has $(getfield(ONB.inner.vpu, f))")
end
THRESHOLD[] || error("THRESHOLD is off")
pmeta = Dict{String,String}(Arrow.getmetadata(t))
pver = get(pmeta, "table_version", "")
isempty(pver) && error("$PARENT has no table_version")
get(g.meta, "source_table_version", "") == pver ||
    error("sm_components were built on table version '$(get(g.meta, "source_table_version", ""))', not on '$pver'")

# the components file must be the parent's grid, row for row
n = length(t.G)
n == prod(size(g.d_sm)) || error("components have $(prod(size(g.d_sm))) cells, the parent $n rows")
dims = size(g.d_sm); li = LinearIndices(dims)
for i4 in eachindex(g.G), i3 in eachindex(g.dG), i2 in eachindex(g.ral), i1 in eachindex(g.rac)
    r = li[i1, i2, i3, i4]
    (t.G[r] == g.G[i4] && t.dG[r] == g.dG[i3] && t.rho_al[r] == g.ral[i2] && t.rho_ac[r] == g.rac[i1]) ||
        error("parent row $r is not the components' cell (G, dG, rho_al, rho_ac order)")
end
all(Float32.(t.p_mp) .== vec(g.p_mp)) || error("components' p_mp differs from the parent's")

A, A0 = column(g, θ)
p = vec(A)
all(x -> isfinite(x) && 0 <= x <= 1, p) || error("p_det has values outside [0, 1]")
# closure check: at the edge p_det equals S exactly; report how much the closure moved the column
eal, eac = g.ral[end], g.rac[end]
for i4 in eachindex(g.G), i3 in eachindex(g.dG), i2 in eachindex(g.ral), i1 in eachindex(g.rac)
    (g.ral[i2] == eal || g.rac[i1] == eac) || continue
    s = isolated(g.G[i4], g.dG[i3], hypot(g.ral[i2], g.rac[i1]))
    abs(A[i1, i2, i3, i4] - s) < 1e-6 || error("closure failed at the edge: $(A[i1, i2, i3, i4]) vs S = $s")
end
dclos = maximum(abs.(A .- A0))
iw = argmax(abs.(A .- A0))
commit = strip(read(`git -C $(dirname(@__DIR__)) rev-parse --short HEAD`, String))
dirty = !isempty(strip(read(`git -C $(dirname(@__DIR__)) status --porcelain -- ../src scripts/onground`, String)))
dirty && error("uncommitted changes in src/ or scripts/onground: commit before exporting a versioned table")

meta = copy(pmeta)
meta["table_version"] = pver * "/det2"
meta["parent_table_version"] = pver
meta["detection_column"] = "p_det"
meta["detection_note"] = "p_det: per-transit P(companion detected AND matched to its own catalogue source), the companion's own on-board (VPU) threshold V(G + dG) and the ground veto INCLUDED, closed at the edge to V(G + dG) S(dG, rho) (GaiaTempest's beyond-extent value: detection_isolated_* times veto_survival). Read it in place of p_sm for catalogue resolution and detection flags. p_sm is unchanged from the parent (no VPU threshold)."
# the isolated-star detection probability V(G) on a fine grid of the source's OWN magnitude, for GaiaTempest's
# beyond-extent value V(G + |dG|) S(|dG|, rho) (linear interpolation, clamped: V = 1 below, 0 above the grid)
GV = collect(0.0:0.02:26.0)
meta["detection_isolated_G"] = JSON.json(GV)
meta["detection_isolated_p"] = JSON.json([onboard_detect_prob(ONB, x) for x in GV])
meta["detection_threshold"] = JSON.json(fit["threshold"]) * " (GaiaTwin VPUThreshold; V(G) = (1 - f_wide) Phi((g_lim - G)/sigma_core) + f_wide Phi((g_lim - G)/sigma_wide), G the companion's own magnitude; data/calib/onground/vpu_threshold.json)"
meta["detection_model"] = fit["model"] * "; " * fit["eps_in"]
meta["detection_params"] = JSON.json(Dict(k => fit[k] for k in ("e0", "e1", "e2", "eps_gr")))
meta["detection_fixed"] = JSON.json(fit["fixed"])
meta["detection_fit"] = FITF
meta["detection_sm_components"] = COMPF * " (" * get(g.meta, "phases", "") * ")"
meta["detection_closure"] = "p_det = V S [D + (1 - D) w], w = smoothstep((u - $(CLOSURE_U0)) / (1 - $(CLOSURE_U0))), u = max(|rho_al|/$(eal), |rho_ac|/$(eac)); largest change $(round(dclos; digits = 3)) at G $(g.G[iw[4]]), dG $(g.dG[iw[3]]), rho_al $(g.ral[iw[2]]), rho_ac $(g.rac[iw[1]])"
meta["detection_export_commit"] = commit
meta["detection_veto"] = "S(dG, rho) = floor + (1 - floor) Phi((log10 rho\" - (dG - c)/a)/w), c $(ONB.c), a $(ONB.a), w $(ONB.w), floor $(ONB.floor) (data/calib/e4/veto_fit.json; GaiaTempest E4_VETO)"

cols = Dict{Symbol,Any}(k => getproperty(t, k) for k in propertynames(t))
names = (propertynames(t)..., :p_det)
tbl = NamedTuple{names}(Tuple(k == :p_det ? Float32.(p) : collect(cols[k]) for k in names))
mkpath(dirname(abspath(OUT)))
Arrow.write(OUT, tbl; metadata = meta, compress = :zstd)
println("wrote $OUT: $(n) rows, table_version $(meta["table_version"]); closure moved p_det by at most $(round(dclos; digits = 3))")
