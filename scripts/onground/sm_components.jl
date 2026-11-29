# Sky-mapper detection of the companion WITHOUT the window-conflict box, on the response table's grid
#.
#
#   julia +1.12.1 -t 8 --project=scripts scripts/onground/sm_components.jl <response table.arrow> <out.arrow> <n phases> [G list]
#
# For every cell of the response table's grid (G, dG, rho_al, rho_ac; same axes and row order) this writes
#   d_sm   P(the companion is a separate SM local maximum above the RELATIVE on-board threshold), the rung2_ref
#          SMResolution test with its conflict box removed (`sm_local_resolve_prob`: without the companion's absolute
#          VPU threshold, which model.jl applies at G + dG; with GaiaTwin before sm-threshold this was `resolve_prob`), averaged over `n phases` SM sampling phases
#          (sampling_phases(n, 101 + k; sm = true), k = 1..n phases; the first 8 are the export's, so
#          n phases = 8 reproduces the table's p_sm; 32 is used for the detection column, because at
#          the detection threshold the 8-phase mean varies by up to 0.5 between phase streams);
# plus the table's own p_sm and p_mp, copied, so that the calibration reads one file. The model is the
# on-board layer of the production table (rung2_ref onboard: E4 SMResolution fit inside the N14 veto,
# separable SM optics), so d_sm × box × veto reproduces the table's p_sm exactly on every non-sub-table node.
using GaiaTwin, Arrow, JSON
const GT = GaiaTwin
const SRC = ARGS[1]; const OUT = ARGS[2]
# the GaiaTwin commit: from git, or (a copy without .git, e.g. on a cluster) from GAIATWIN_COMMIT, which must then be set
const COMMIT = isdir(joinpath(dirname(dirname(@__DIR__)), ".git")) || isfile(joinpath(dirname(dirname(@__DIR__)), ".git")) ?
    strip(read(`git -C $(@__DIR__) rev-parse --short HEAD`, String)) :
    (haskey(ENV, "GAIATWIN_COMMIT") ? ENV["GAIATWIN_COMMIT"] : error("not a git checkout: set GAIATWIN_COMMIT"))
t = Arrow.Table(SRC)
G_AX = sort(unique(collect(t.G))); DG_AX = sort(unique(collect(t.dG)))
RAL_AX = sort(unique(Float64.(t.rho_al))); RAC_AX = sort(unique(Float64.(t.rho_ac)))
const NPH = parse(Int, ARGS[3])
Gs = length(ARGS) >= 4 ? parse.(Float64, split(ARGS[4], ',')) : G_AX
all(in(G_AX), Gs) || error("G list $Gs is not on the table's G axis $G_AX")
ral = repeat(RAL_AX; inner = length(RAC_AX)); rac = repeat(RAC_AX; outer = length(RAL_AX)); n = length(ral)
nc = n * length(DG_AX)
m = rung2_ref()
inner = m.onboard.inner
inner isa SMResolution || error("rung2_ref onboard inner is $(typeof(inner)), expected SMResolution")
nobox = SMResolution(; Dict{Symbol,Any}(f => getfield(inner, f) for f in fieldnames(SMResolution))...,
                     conflict_al = -1e6, conflict_ac = -1e6)         # out_al = out_ac = 1: no box
phs = [GT.sampling_phases(n, 101 + k; sm = true) for k in 1:NPH]
nodes = [(G, a) for G in Gs for a in eachindex(DG_AX)]
dsm = Dict{Tuple{Float64,Int},Vector{Float32}}()
lk = ReentrantLock(); t0 = time(); done = Threads.Atomic{Int}(0)
Threads.@threads for (G, a) in nodes
    s = zeros(n)
    for k in 1:NPH
        s .+= GT.sm_local_resolve_prob(nobox, m.optics, m.detector, G, DG_AX[a], ral, rac, phs[k]...)
    end
    lock(lk) do; dsm[(G, a)] = Float32.(s ./ NPH); end
    Threads.atomic_add!(done, 1)
    done[] % 24 == 0 && (println("$(done[]) / $(length(nodes)) nodes, $(round(time() - t0; digits = 1)) s"); flush(stdout))
end
# rows of the source table for the chosen G values (order G, dG, rho_al, rho_ac with rho_ac fastest)
gi = Dict(G => i for (i, G) in enumerate(G_AX))
rows = vcat([((gi[G] - 1) * nc + 1):(gi[G] * nc) for G in Gs]...)
all(t.G[r] == Gs[1 + (k - 1) ÷ nc] for (k, r) in enumerate(rows)) || error("row order of $SRC is not G-major")
d = vcat([vcat([dsm[(G, a)] for a in eachindex(DG_AX)]...) for G in Gs]...)
meta = Dict("source_table" => SRC, "source_table_version" => something(get(Arrow.getmetadata(t), "table_version", nothing), ""),
            "model" => "rung2_ref onboard inner SMResolution, sm_local_resolve_prob (relative test, no VPU threshold), with the conflict box removed (conflict_al = conflict_ac = -1e6)",
            "commit" => COMMIT,
            "params" => sprint(show, inner), "phases" => "sampling_phases(n, 101 + k; sm = true), k = 1..$NPH (full-grid streams)", "n_phases" => string(NPH),
            "order" => "G, dG, rho_al, rho_ac (rho_ac fastest)",
            "axes" => JSON.json(Dict("G" => Gs, "dG" => DG_AX, "rho_al" => RAL_AX, "rho_ac" => RAC_AX)))
Arrow.write(OUT, (; G = t.G[rows], dG = t.dG[rows], rho_al = t.rho_al[rows], rho_ac = t.rho_ac[rows], d_sm = d,
                  p_sm = t.p_sm[rows], p_mp = t.p_mp[rows]); metadata = meta, compress = :zstd)
println("wrote $OUT: $(length(rows)) rows in $(round(time() - t0; digits = 1)) s")
