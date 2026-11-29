# Colour subgrid of the response table: the allon model's noise-cancelled response (centroid shift, per-transit
# multi-peak probability, on-board resolution probability, IPD flux) of a pair at component temperatures (T1, T2), on
# a reduced grid of (G, dG) nodes and a set of (rho_al, rho_ac) cells along and across scan, with seeds common to all
# colours and G nodes (so that the colour dependence is not buried in Monte Carlo noise). The per-node colour
# parameters (merge_colour.py) are fitted from these sweeps against the (5800 K, 5800 K) sweep, which must be included.
#
#   julia --project=scripts colour_sweep.jl <out dir> <c1:c2[,c1:c2...]> [G list] [dG list]
#
# c1, c2: the BP − RP of the primary and the secondary; each is imaged with the PHOENIX spectrum of the MIST main-sequence
# star of that colour (GaiaTwin's `mist_sequence`, the relation the test set draws its stars from: Teff and log g).
# With COLOUR_AXIS=teff the combinations are temperatures instead (log g 4.5).
# Writes <out dir>/colour_<c1>_<c2>.arrow per combination. A task holds whole colour combinations (every G and dG node),
# so the image tables of their temperatures are built once.
using Arrow, JSON
include(joinpath(@__DIR__, "..", "allon_cell.jl"))
const NT = parse(Int, get(ENV, "COLOUR_NT", "32"))
const SEED0 = 8_300_000_000
const G_NODES = [2.0, 4.0, 5.5, 7.0, 8.0, 10.0, 12.0, 13.0, 14.5, 16.0, 17.0, 19.0, 20.5, 22.0]
const DG_NODES = [0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.5, 6.0, 9.0, 15.0]
# cells: the along-scan line (rho_ac = 0) at the table's rho_al nodes to 1800 mas, across-scan lines at rho_al 60 and
# 250 mas (rho_ac to 2100, 75 mas steps through the AF window's edge), and a diagonal
const RAL_LINE = vcat(collect(0.0:10.0:190.0), collect(200.0:25.0:975.0), collect(1000.0:100.0:1800.0))
const RAC_LINE = vcat(collect(150.0:75.0:1575.0), [1700.0, 1850.0, 2100.0])
const CELLS = vcat([(x, 0.0) for x in RAL_LINE], [(60.0, y) for y in RAC_LINE], [(250.0, y) for y in RAC_LINE],
                   [(x, x) for x in (50.0, 100.0, 150.0, 200.0, 300.0, 450.0, 700.0)])
const SED = get(ENV, "GAIATWIN_SED", "")
SED == "phoenix" || error("set GAIATWIN_SED=phoenix")
GT.sed_library() === nothing && error("GAIATWIN_SED=phoenix but the PHOENIX table or the passband files were not found")
outdir = ARGS[1]
const AXIS = get(ENV, "COLOUR_AXIS", "bprp")
AXIS in ("bprp", "teff") || error("COLOUR_AXIS must be bprp or teff")
combos = [Tuple(parse.(Float64, split(c, ':'))) for c in split(ARGS[2], ',')]
# the MIST main sequence by colour: (Teff, log g) of the star of BP − RP c (monotone over the sequence; an error outside)
const MS = GT.mist_sequence()
function ms_star(c)
    bprp = MS.MBP .- MS.MRP
    o = sortperm(bprp); x = bprp[o]
    x[1] <= c <= x[end] || error("BP - RP $c is outside the MIST main sequence ($(x[1]) to $(x[end]))")
    k = clamp(searchsortedlast(x, c), 1, length(x) - 1); u = (c - x[k]) / (x[k+1] - x[k])
    return (1 - u) * MS.Teff[o[k]] + u * MS.Teff[o[k+1]], (1 - u) * MS.logg[o[k]] + u * MS.logg[o[k+1]]
end
star(c) = AXIS == "teff" ? (c, 4.5) : ms_star(c)
Gs = length(ARGS) >= 3 ? parse.(Float64, split(ARGS[3], ',')) : G_NODES
dGs = length(ARGS) >= 4 ? parse.(Float64, split(ARGS[4], ',')) : DG_NODES
m = twin_model()
GT.PSF2D_MAX[] = parse(Int, get(ENV, "GAIATWIN_PSF2D_MAX", "4500"))   # a mixed-colour task needs ~3000 tables (~2.2 MB each)
seed_of(a, i, fv) = SEED0 + (fv - 1) + 2 * ((i - 1) + length(CELLS) * (a - 1))
function sweep(c1, c2, out)
    (T1, g1), (T2, g2) = star(c1), star(c2)
    # dG-major: the template colour (the blend's) changes with dG, so each dG's image tables are used up before the next
    jobs = [(G, a, i) for a in eachindex(dGs) for G in Gs for i in eachindex(CELLS)]
    rows = Vector{NTuple{14,Float64}}(undef, length(jobs))
    t0 = time()
    Threads.@threads :dynamic for j in eachindex(jobs)
        G, a, i = jobs[j]; dg = dGs[a]; ral, rac = CELLS[i]
        sh = zeros(2); pt = zeros(2); psm = 0.0; gfr = 0.0; gse = 0.0
        for fv in 1:2
            r = cell_sim(m, G, dg, ral, rac, fv, seed_of(a, i, fv), NT; teff = (T1, T2), logg = (g1, g2))
            sh[fv] = sum(r.c .- r.c0) / NT; pt[fv] = count(>(0), r.nmp) / NT; psm += sum(r.p_sm) / NT / 2
            gfr += sum(r.gf .- r.gf0) / NT / 2
        end
        f = 10^(-0.4dg)
        rows[j] = (G, dg, c1, c2, ral, rac, (sh[1] + sh[2]) / 2, sh[1], sh[2], (pt[1] + pt[2]) / 2, pt[1], pt[2], psm, gfr / f)
    end
    names = (:G, :dG, AXIS == "teff" ? :teff1 : :bprp1, AXIS == "teff" ? :teff2 : :bprp2, :rho_al, :rho_ac, :shift, :shift_fov1, :shift_fov2, :p_mp_transit, :p_mp_transit_fov1,
             :p_mp_transit_fov2, :p_sm, :g_frac)
    commit = get(ENV, "GAIATWIN_COMMIT", ""); isempty(commit) && (commit = strip(read(`git -C $(@__DIR__) rev-parse --short HEAD`, String)))
    meta = Dict("model" => "allon twin_model (allon_cell.jl)", "params" => sprint(show, m), "ntransit_per_fov" => string(NT),
                "export_commit" => commit, "colour_axis" => AXIS, "colour" => "$c1,$c2", "teff" => "$T1,$T2", "logg" => "$g1,$g2", "nu_eff" => "$(GT.nu_eff(T1)),$(GT.nu_eff(T2))", "sed_source" => SED,
                "note" => "shift: noise-cancelled centroid offset (mas, pair minus same-seed single star), pooled and per FoV; g_frac: (IPD flux of the pair - single star) / f, f the secondary's G flux ratio")
    mkpath(dirname(abspath(out)))
    Arrow.write(out, NamedTuple{names}(Tuple([r[k] for r in rows] for k in 1:14)); metadata = meta)
    println("wrote $out: $(length(rows)) rows in $(round((time() - t0) / 60; digits = 1)) min"); flush(stdout)
end
for (c1, c2) in combos
    lab(c) = AXIS == "teff" ? string(round(Int, c)) : string(round(c; digits = 3))
    f = joinpath(outdir, "colour_$(lab(c1))_$(lab(c2)).arrow")
    isfile(f) && (println("exists: $f"); continue)
    sweep(c1, c2, f * ".tmp"); mv(f * ".tmp", f)
end
