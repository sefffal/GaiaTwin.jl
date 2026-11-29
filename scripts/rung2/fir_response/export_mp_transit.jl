# Per-TRANSIT multi-peak probability of GaiaTwin `rung2_wfe` (model behaviour of commit 5231fe3) on the full
# v3gridG22 response grid, from the SAME simulated transits as the response table's per-window `p_mp`.
#
#   julia --project=scripts scripts/rung2/fir_response/export_mp_transit.jl <out.arrow> <G index 1..25> [<chunk> <nchunk>]
#   julia --project=scripts scripts/rung2/fir_response/export_mp_transit.jl trial <table.arrow>
#
# Why. The table's `p_mp` (export_response_wfe_full.jl) is the fraction of AF WINDOWS flagged multi-peak: per cell
# and field of view `ccd_observations` simulates NSEED = 16 transits x 9 AF CCDs, and p_mp = mean over the two
# fields of view of (flagged windows / 144). DR4's `multipeak` is a per-TRANSIT flag: the transit has more than one
# source in its CCD windows, i.e. at least one AF window with a second peak (GaiaTwin's test set implements it so).
# Here the same simulation is kept per window and reduced per transit: p_mp_transit = mean over fields of view and
# transits of any(flag[k, t] for k in 1:9). The correlation between a transit's windows (same separation, same
# smear level; independent noise, sub-pixel phases and per-CCD wavefront) is simulated, not assumed.
#
# Same simulations. Each cell and field of view calls `ccd_observations` with the table's seed and NT = 64
# transits. The random stream is consumed transit by transit, so transits 1-16 are bit-identical to the table's 16;
# the script also returns p_mp recomputed from them with the table's arithmetic (`p_mp_check`), which the merge
# requires to equal the table's `p_mp` everywhere. Transits 17-64 extend the same stream (more transits, not a new
# model) to bring the Monte Carlo error of the per-transit fraction from <= 0.09 to <= 0.045.
#
# Columns (keys G, dG, rho_al, rho_ac as in the table):
#   p_mp_check            per-window fraction from transits 1-16 (must equal the table's p_mp)
#   p_mp_transit          per-transit any-AF-window fraction over 2 x NT transits
#   p_mp_transit_fov1/2   the same per field of view (NT transits each)
#   p_mp_transit_se       its binomial standard error, sqrt(p(1-p)/(2 NT))
#   p_mp_window_all       per-window fraction over all 2 x NT x 9 windows (consistency: ~ p_mp)
#   p_mp_transit_16       per-transit fraction over transits 1-16 only (the table's own transits)
using GaiaTwin, Arrow, JSON
const GT = GaiaTwin
const TRIAL = ARGS[1] == "trial"
# grid and streams: export_response_wfe_full.jl, verbatim
const G_AX = [2.0, 3.0, 4.0, 4.5, 5.0, 5.25, 5.5, 5.75, 6.0, 6.3, 6.5, 7.0, 8.0, 10.0, 12.0, 13.0, 14.5, 16.0, 17.0, 19.0,
              20.0, 20.5, 21.0, 21.5, 22.0]
const DG_AX = vcat([0.0, 0.05, 0.1, 0.25], collect(0.5:0.5:10.0))
const RAL_AX = vcat(collect(0.0:10.0:190.0), collect(200.0:25.0:975.0), collect(1000.0:100.0:3000.0))
const RAC_AX = vcat(collect(0.0:30.0:570.0), collect(600.0:100.0:3000.0))
const SG_AX = [6.0, 6.3, 6.5, 7.0, 8.0]
const SDG_AX = [0.0, 0.05, 0.1, 0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]
const SRAL_AX = vcat(collect(0.0:10.0:190.0), [200.0, 225.0, 250.0])
const SRAC_AX = RAC_AX
const NSEED = 16
const FULL_OFFSET = 50_000_000
const NT = 64                              # transits per cell and field of view (1-16 = the table's)
const SED = get(ENV, "GAIATWIN_SED", "")
SED == "phoenix" || error("set GAIATWIN_SED=phoenix: this table is defined on the PHOENIX colours")
GT.sed_library() === nothing && error("GAIATWIN_SED=phoenix but the PHOENIX table or the passband files were not found (GAIATWIN_SPECLIB, GAIATWIN_PASSBANDS)")
m = rung2_wfe()
const ral = repeat(RAL_AX; inner = length(RAC_AX)); const rac = repeat(RAC_AX; outer = length(RAL_AX)); const n = length(ral)
const sral = repeat(SRAL_AX; inner = length(SRAC_AX)); const srac = repeat(SRAC_AX; outer = length(SRAL_AX)); const ns = length(sral)
const SUBI = let d = Dict((sral[i], srac[i]) => i for i in 1:ns); [get(d, (ral[i], rac[i]), 0) for i in 1:n]; end
const NAMES = ("rho_al", "rho_ac", "p_mp_check", "p_mp_transit", "p_mp_transit_fov1", "p_mp_transit_fov2",
               "p_mp_transit_se", "p_mp_window_all", "p_mp_transit_16")

"""All cells `cells` of one (G, dG) node; one tuple per cell (see the header for the columns)."""
function node(G, a, cells)
    dg = DG_AX[a]
    insub = G in SG_AX && dg in SDG_AX; as = insub ? findfirst(==(dg), SDG_AX) : 0
    out = []
    for i in cells
        mp = 0.0; tr = zeros(2); tr16 = 0.0; wall = 0.0
        for fv in 1:2
            seed = insub && SUBI[i] > 0 ? 1000SUBI[i] + 37as + 500000fv : FULL_OFFSET + 1000i + 37a + 500000fv
            _, fl = ccd_observations(m.ipd, m.optics, m.detector, m.windows, G, dg, fill(ral[i], NT), fill(rac[i], NT);
                                     seed = seed, fov = fill(fv, NT))
            f16 = fl[:, 1:NSEED]
            mp += sum(f16) / length(f16) / 2                        # the table's arithmetic, on its 16 transits
            anyt = vec(any(fl; dims = 1))
            tr[fv] = sum(anyt) / NT
            tr16 += sum(anyt[1:NSEED]) / NSEED / 2
            wall += sum(fl) / length(fl) / 2
        end
        p = (tr[1] + tr[2]) / 2
        push!(out, Float32.((ral[i], rac[i], mp, p, tr[1], tr[2], sqrt(p * (1 - p) / (2NT)), wall, tr16)))
    end
    return out
end

if TRIAL                                   # a few cells at G 7 and G 16 against the table's p_mp
    ref = Arrow.Table(ARGS[2])
    key = Dict((ref.G[r], ref.dG[r], Float64(ref.rho_al[r]), Float64(ref.rho_ac[r])) => r for r in 1:length(ref.G))
    pick(al, ac) = [findfirst(i -> ral[i] == x && rac[i] == y, 1:n) for x in al for y in ac]
    nbad = 0; ncmp = 0
    for G in (7.0, 16.0), dg in (0.0, 1.0, 3.0)
        a = findfirst(==(dg), DG_AX); t0 = time()
        rows = node(G, a, pick([0.0, 30.0, 100.0, 250.0, 500.0], [0.0, 300.0]))
        for row in rows
            r = key[(G, dg, Float64(row[1]), Float64(row[2]))]; x = ref.p_mp[r]; global ncmp += 1
            x === row[3] || (global nbad += 1; println("MISMATCH G=$G dG=$dg rho=($(row[1]), $(row[2])): table p_mp $x, here $(row[3])"))
            println("G=$G dG=$dg rho=($(row[1]), $(row[2])): p_mp $(row[3]) (table $x), all-64 window $(round(row[8]; digits = 3)), ",
                    "transit $(round(row[4]; digits = 3)) (16: $(round(row[9]; digits = 3))), indep 1-(1-p)^9 = $(round(1 - (1 - row[8])^9; digits = 3))")
        end
        println("G=$G dG=$dg: $(length(rows)) cells in $(round(time() - t0; digits = 1)) s"); flush(stdout)
    end
    println(nbad == 0 ? "TRIAL PASSED: $ncmp p_mp values identical to the table" : "TRIAL FAILED: $nbad of $ncmp p_mp values differ")
    exit(nbad == 0 ? 0 : 1)
end

gi = parse(Int, ARGS[2]); G = G_AX[gi]
chunk = length(ARGS) >= 4 ? parse(Int, ARGS[3]) : 1; nchunk = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 1
as_ = [a for a in eachindex(DG_AX) if (a - 1) % nchunk == chunk - 1]
col = Dict(k => Float32[] for k in NAMES); Gc = Float64[]; dGc = Float64[]
t0 = time()
for a in as_
    for row in node(G, a, 1:n)
        push!(Gc, G); push!(dGc, DG_AX[a])
        for (j, k) in enumerate(NAMES); push!(col[k], row[j]); end
    end
    println("G = $G, dG = $(DG_AX[a]) done, $(round((time() - t0) / 60; digits = 1)) min elapsed"); flush(stdout)
end
meta = Dict("model" => "GaiaTwin rung2_wfe (behaviour of commit 5231fe3)", "sed_source" => SED, "params" => sprint(show, m),
            "nseed_per_fov" => string(NSEED), "ntransit_per_fov" => string(NT), "G" => string(G), "chunk" => "$chunk/$nchunk",
            "order" => "G, dG, rho_al, rho_ac (rho_ac fastest) within this piece")
mkpath(dirname(abspath(ARGS[1])))
Arrow.write(ARGS[1], merge((; G = Gc, dG = dGc), (; (Symbol(k) => col[k] for k in NAMES)...)); metadata = meta, compress = :zstd)
println("wrote ", ARGS[1], ", ", length(Gc), " rows")
