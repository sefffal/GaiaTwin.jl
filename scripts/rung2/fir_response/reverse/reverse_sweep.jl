# REVERSE response columns of the response table: the FAINTER star of a pair as the window owner, the brighter star dG
# brighter at (rho_al, rho_ac) from it, on the test set's allon model with the response-colour far-field rules (the
# same `cell_sim` as export_response_colour.jl's g_frac_rev, at the base colour 5800 K / 5800 K). Per cell, over the
# transits on which the fainter star's window is not lost to the brighter one's (window priority):
#   c_frac_rev      noise-cancelled centroid offset of the fainter star's own window / rho_al (pair minus same-seed
#                   single star), positive TOWARDS the brighter star; rho_al = 0: 1 / (1 + f) (the photocentre's)
#   c_frac_rev_se   its Monte Carlo standard error
#   p_mp_rev        per-TRANSIT multi-peak probability of the fainter star's window (at least one AF window flagged)
#   n_kept          transits kept (of 2 NT); p_lost = 1 - n_kept / (2 NT) (a check of GaiaTempest's loss box)
#   g_frac_rev      the brighter star's flux in the fainter's fitted amplitude (export_response_colour.jl's column, here
#                   a check of the subgrid's interpolation against the full-grid column)
# On the table's G and dG nodes and a coarse subgrid of its rho_al, rho_ac nodes, interpolated onto the full grid by
# merge_reverse.py. G is the BRIGHTER star (the table's primary), as for g_frac_rev.
#
#   julia --project=scripts scripts/rung2/fir_response/reverse/reverse_sweep.jl <out.arrow> <G index> <chunk> <nchunk>
#   julia --project=scripts scripts/rung2/fir_response/reverse/reverse_sweep.jl trial
using Arrow, JSON
include(joinpath(@__DIR__, "..", "allon_cell.jl"))
const TRIAL = ARGS[1] == "trial"
# G and dG: every node of the table's axes (G to 21.5: a brighter star fainter than that has no windowed companion);
# a first run with 16 G and 13 dG nodes left a G/dG interpolation error ~3x the Monte Carlo noise at G 2-13 (merge_reverse.py)
const G_SUB = [2.0, 3.0, 4.0, 4.5, 5.0, 5.25, 5.5, 5.75, 6.0, 6.3, 6.5, 7.0, 8.0, 10.0, 12.0, 13.0, 14.5, 16.0, 17.0, 19.0,
               20.0, 20.5, 21.0, 21.5]
const DG_SUB = vcat([0.0, 0.05, 0.1, 0.25], collect(0.5:0.5:15.0))
const RAL_SUB = [0.0, 20.0, 40.0, 60.0, 80.0, 100.0, 150.0, 200.0, 250.0, 300.0, 400.0, 500.0, 600.0, 800.0, 1000.0, 1200.0,
                 1400.0, 1600.0, 2000.0, 2400.0, 2800.0, 3000.0]
const RAC_SUB = [0.0, 300.0, 600.0, 900.0, 990.0, 1050.0, 1110.0, 1170.0, 1260.0, 1500.0, 1800.0, 2400.0, 3000.0]
const NT = parse(Int, get(ENV, "REV_NT", "32"))
const SEED0 = 9_400_000_000
const SED = get(ENV, "GAIATWIN_SED", "")
SED == "phoenix" || error("set GAIATWIN_SED=phoenix: this table is defined on the PHOENIX colours")
GT.sed_library() === nothing && error("GAIATWIN_SED=phoenix but the PHOENIX table or the passband files were not found")
const m = twin_model()
const ral = repeat(RAL_SUB; inner = length(RAC_SUB)); const rac = repeat(RAC_SUB; outer = length(RAL_SUB)); const n = length(ral)
"Unique seed of (dG index a, cell i, field of view fv); independent of G (every G node reuses the streams)."
seed_of(a, i, fv) = SEED0 + (fv - 1) + 2 * ((i - 1) + n * (a - 1))
const NAMES = (:rho_al, :rho_ac, :c_frac_rev, :c_frac_rev_se, :p_mp_rev, :n_kept, :g_frac_rev)

function revrow(G, a, i)
    dg = DG_SUB[a]; f = 10^(-0.4dg); ρ = ral[i]
    d = Float64[]; mp = 0; gr = Float64[]
    for fv in 1:2
        q = cell_sim(m, G + dg, -dg, ρ, rac[i], fv, seed_of(a, i, fv), NT)
        for t in 1:NT
            (q.lost[t] || !isfinite(q.c[t])) && continue
            push!(d, q.c[t] - q.c0[t]); mp += q.nmp[t] > 0
            isfinite(q.gf[t]) && push!(gr, (q.gf[t] - q.gf0[t]) * f)
        end
    end
    k = length(d)
    mn(x) = isempty(x) ? 0.0 : sum(x) / length(x)
    se = k > 1 && ρ > 0 ? sqrt(sum(abs2, d .- mn(d)) / (k - 1) / k) / ρ : 0.0
    c = ρ > 0 ? mn(d) / ρ : 1 / (1 + f)
    return (ρ, rac[i], c, se, k > 0 ? mp / k : 0.0, Float64(k), mn(gr))
end

if TRIAL
    for G in parse.(Float64, split(get(ENV, "TRIAL_G", "5.5:13.0:19.0"), ':'))
        cells = [findfirst(j -> ral[j] == x && rac[j] == y, 1:n) for x in (100.0, 400.0, 1000.0) for y in (0.0, 1050.0)]
        a = findfirst(==(3.0), DG_SUB)
        revrow(G, a, cells[1])
        t0 = time(); rows = [revrow(G, a, i) for i in cells]; dt = (time() - t0) / length(cells)
        println("G $G: $(round(dt; digits = 3)) s per cell -> $(round(dt * n * length(DG_SUB) / 3600; digits = 2)) core-h per G node; ",
                join(["ρ($(r[1]),$(r[2])): c $(round(r[3]; sigdigits = 3)) mp $(round(r[5]; digits = 2)) kept $(Int(r[6])) g $(round(r[7]; sigdigits = 3))" for r in rows], "; "))
        flush(stdout)
    end
    exit(0)
end

gi = parse(Int, ARGS[2]); G = G_SUB[gi]; chunk = parse(Int, ARGS[3]); nchunk = parse(Int, ARGS[4])
as_ = [a for a in eachindex(DG_SUB) if (a - 1) % nchunk == chunk - 1]
cols = [Float64[] for _ in NAMES]; Gc = Float64[]; dGc = Float64[]
t0 = time()
for a in as_
    for i in 1:n
        r = revrow(G, a, i)
        push!(Gc, G); push!(dGc, DG_SUB[a])
        for j in eachindex(NAMES); push!(cols[j], r[j]); end
    end
    println("G = $G, dG = $(DG_SUB[a]) done, $(round((time() - t0) / 60; digits = 1)) min elapsed"); flush(stdout)
end
commit = get(ENV, "GAIATWIN_COMMIT", "")
isempty(commit) && (commit = strip(read(`git -C $(@__DIR__) rev-parse --short HEAD`, String)))
meta = Dict("model" => "GaiaTwin test-set allon model (twin_model) with the response-colour far-field rules; base colour 5800 K / 5800 K",
            "params" => sprint(show, m), "sed_source" => SED, "ntransit_per_fov" => string(NT), "export_commit" => commit,
            "axes" => JSON.json(Dict("G" => G_SUB, "dG" => DG_SUB, "rho_al" => RAL_SUB, "rho_ac" => RAC_SUB)),
            "note" => "reverse: the fainter star's own window, the brighter (G) at (rho_al, rho_ac); means over transits not lost")
mkpath(dirname(abspath(ARGS[1])))
Arrow.write(ARGS[1], merge((; G = Gc, dG = dGc), NamedTuple{NAMES}(Tuple(cols))); metadata = meta)
println("wrote ", ARGS[1], ", ", length(Gc), " rows in $(round((time() - t0) / 60; digits = 1)) min")
