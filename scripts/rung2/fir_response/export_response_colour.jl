# FULL per-field-of-view response table on the test set's "allon" model (allon_cell.jl) with the far-field rules of
# branch response-colour (the gate, the calibration and the template colour see only the secondary light that reaches
# the on-board object and the BP/RP windows), every column in one pass: centroid response (raw and noise-cancelled),
# its scatter, per-window and per-TRANSIT multi-peak probabilities, the on-board resolution probability and the IPD
# flux, all from the same simulated transits (GaiaTwin.simulate, the test set's call). Base colour 5800 K / 5800 K;
# the colour dependence is the separate colour subgrid (colour/), fitted onto this table by colour/merge_colour.py.
#
#   julia --project=scripts scripts/rung2/fir_response/export_response_colour.jl <out.arrow> <G index> [<chunk> <nchunk>]
#   julia --project=scripts scripts/rung2/fir_response/export_response_colour.jl trial
#
# Grid "v3gridG22dG15ac30": G as v3gridG22 (25 nodes, 2-22); dG 0, 0.05, 0.1, 0.25, 0.5 ... 15 in 0.5 (34 nodes);
# rho_al as v3 (73 nodes, 0-3000); rho_ac 0-1500 in 30 mas and 1600-3000 in 100 mas (66 nodes): the AF window's
# across-scan edge (half width 1062 mas, window centring scatter 60 mas, AC core 100 mas) moves the response and the
# multi-peak flags on a 30 mas scale between 1000 and 1500 mas, which the v3 axis (100 mas there) did not resolve.
#
# Per cell and field of view: NT transits (cell seed, see `seed_of`), each the pair and the same-seed single star.
# Columns (Float32):
#   p_mp                       per-WINDOW multi-peak fraction (all 2 NT x 9 windows)
#   p_mp_transit[_fov1/2]      per-TRANSIT: at least one AF window flagged (DR4 `multipeak`), correlation simulated
#   p_mp_transit_se            binomial standard error of p_mp_transit
#   p_sm                       on-board resolution probability (simulate's p_sm: the allon on-board layer, VPU included)
#   c_frac[_fov1/2]            noise-cancelled centroid offset / rho_al (pair minus same-seed single star)
#   c_frac_se[_fov1/2]         its Monte Carlo standard error
#   c_frac_raw[_fov1/2]        plain mean centroid / rho_al
#   c_var[_fov1/2]             variance of the per-transit centroid (pooled column includes the FoV-signed shift)
#   c_var_iso                  single-star per-transit centroid variance at this G (allon, 400 transits)
#   sigma_c_twin[_fov1/2]      sqrt(max(c_var - c_var_iso, 0)) / rho_al
#   c_dvar_fov1/2              variance of the noise-cancelled per-transit difference (the blend's own scatter)
#   g_frac                     IPD flux: (fitted G flux of the pair - same-seed single star) / f, mean over CCDs, transits
#                              and both fields of view = the fraction of the SECONDARY's G flux taken into the PRIMARY's
#                              fitted amplitude (1 for an unresolved pair, 0 where none of its light is in the fit)
#   g_frac_se                  its Monte Carlo standard error
#   g_frac_rev                 the reverse: the fraction of the PRIMARY's (brighter star's) G flux taken into the fitted
#                              amplitude of the SECONDARY's own window (the fainter star as window owner, the brighter at
#                              (rho_al, rho_ac) from it; window priority and truncation act), mean over the transits not
#                              lost to the priority (0 where every transit is lost); NT_REV transits per field of view;
#                              0 for a secondary fainter than G 21.5 (never windowed: above the VPU limit 20.7)
# rho_al = 0: c_frac* = f / (1 + f), sigma 0 (as v3).
using Arrow, JSON
include(joinpath(@__DIR__, "allon_cell.jl"))
const TRIAL = ARGS[1] == "trial"
const G_AX = [2.0, 3.0, 4.0, 4.5, 5.0, 5.25, 5.5, 5.75, 6.0, 6.3, 6.5, 7.0, 8.0, 10.0, 12.0, 13.0, 14.5, 16.0, 17.0, 19.0,
              20.0, 20.5, 21.0, 21.5, 22.0]
const DG_AX = vcat([0.0, 0.05, 0.1, 0.25], collect(0.5:0.5:15.0))
const RAL_AX = vcat(collect(0.0:10.0:190.0), collect(200.0:25.0:975.0), collect(1000.0:100.0:3000.0))
const RAC_AX = vcat(collect(0.0:30.0:1500.0), collect(1600.0:100.0:3000.0))
const NT = parse(Int, get(ENV, "ALLON_NT", "64"))
const NT_REV = parse(Int, get(ENV, "ALLON_NT_REV", "16"))
const G_REV_MAX = 21.5
const SEED0 = 7_100_000_000
const SEED_REV = 500_000_000
const SED = get(ENV, "GAIATWIN_SED", "")
SED == "phoenix" || error("set GAIATWIN_SED=phoenix: this table is defined on the PHOENIX colours")
GT.sed_library() === nothing && error("GAIATWIN_SED=phoenix but the PHOENIX table or the passband files were not found")
const m = twin_model()
const ral = repeat(RAL_AX; inner = length(RAC_AX)); const rac = repeat(RAC_AX; outer = length(RAL_AX)); const n = length(ral)
"Unique seed of (dG index a, cell i, field of view fv); independent of G (every G node reuses the streams, as v3)."
seed_of(a, i, fv) = SEED0 + (fv - 1) + 2 * ((i - 1) + n * (a - 1))
const NAMES = ("rho_al", "rho_ac", "p_mp", "p_mp_transit", "p_mp_transit_fov1", "p_mp_transit_fov2", "p_mp_transit_se", "p_sm",
               "c_frac", "c_frac_fov1", "c_frac_fov2", "c_frac_se", "c_frac_se_fov1", "c_frac_se_fov2",
               "c_frac_raw", "c_frac_raw_fov1", "c_frac_raw_fov2", "c_var", "c_var_fov1", "c_var_fov2", "c_var_iso",
               "sigma_c_twin", "sigma_c_twin_fov1", "sigma_c_twin_fov2", "c_dvar_fov1", "c_dvar_fov2",
               "g_frac", "g_frac_se", "g_frac_rev")
vr(x) = (μ = sum(x) / length(x); sum(abs2, x .- μ) / (length(x) - 1))

function cellrow(G, a, i, viso)
    dg = DG_AX[a]; f = 10^(-0.4dg); ρ = ral[i]
    ct = Vector{Vector{Float64}}(undef, 2); dt = similar(ct); pt = zeros(2); pw = 0.0; psm = 0.0
    gd = Float64[]; gr = Float64[]
    for fv in 1:2
        r = cell_sim(m, G, dg, ρ, rac[i], fv, seed_of(a, i, fv), NT)
        ct[fv] = r.c; dt[fv] = r.c .- r.c0
        pt[fv] = count(>(0), r.nmp) / NT; pw += sum(r.nmp) / (r.K * NT) / 2; psm += sum(r.p_sm) / NT / 2
        append!(gd, (r.gf .- r.gf0) ./ f)
        if G + dg <= G_REV_MAX
            # the fainter star's own window, the brighter dG brighter at (rho_al, rho_ac) from it: the fraction of the
            # brighter star's flux in the fainter's amplitude = (its flux change in units of its own flux) x f
            q = cell_sim(m, G + dg, -dg, ρ, rac[i], fv, seed_of(a, i, fv) + SEED_REV, NT_REV)
            for t in 1:NT_REV
                isfinite(q.gf[t]) && push!(gr, (q.gf[t] - q.gf0[t]) * f)
            end
        end
    end
    fr(x) = ρ > 0 ? x / ρ : f / (1 + f)
    sg(x) = ρ > 0 ? sqrt(max(x - viso, 0.0)) / ρ : 0.0
    se(x) = ρ > 0 ? sqrt(vr(x) / length(x)) / ρ : 0.0
    mn(x) = sum(x) / length(x)
    all_ = vcat(ct...); p = (pt[1] + pt[2]) / 2
    return Float32.((ρ, rac[i], pw, p, pt[1], pt[2], sqrt(p * (1 - p) / (2NT)), psm,
                     fr((mn(dt[1]) + mn(dt[2])) / 2), fr(mn(dt[1])), fr(mn(dt[2])),
                     sqrt(se(dt[1])^2 + se(dt[2])^2) / 2, se(dt[1]), se(dt[2]),
                     fr(mn(all_)), fr(mn(ct[1])), fr(mn(ct[2])), vr(all_), vr(ct[1]), vr(ct[2]), viso,
                     sg(vr(all_)), sg(vr(ct[1])), sg(vr(ct[2])), vr(dt[1]), vr(dt[2]),
                     mn(gd), sqrt(vr(gd) / length(gd)), isempty(gr) ? 0.0 : mn(gr)))
end
function viso_of(G)
    c = Float64[]
    for fv in 1:2
        r = cell_sim(m, G, DG_SINGLE, 0.0, 0.0, fv, 7919 + fv, 200)
        append!(c, r.c)
    end
    return vr(c)
end

if TRIAL                 # timing per G and a few cells; also checks that the same seed reproduces itself
    pick(al, ac) = [findfirst(j -> ral[j] == x && rac[j] == y, 1:n) for x in al for y in ac]
    cells = pick([0.0, 50.0, 250.0, 1000.0, 2500.0], [0.0, 300.0, 1140.0, 3000.0])
    for G in (get(ENV, "TRIAL_G", "") == "" ? G_AX : parse.(Float64, split(ENV["TRIAL_G"], ',')))
        viso_of(G); a = findfirst(==(1.0), DG_AX)
        cellrow(G, a, cells[1], 0.0)                       # warm the image tables
        t0 = time(); rows = [cellrow(G, a, i, 0.0) for i in cells]; dt = (time() - t0) / length(cells)
        again = cellrow(G, a, cells[7], 0.0)
        again == rows[7] || error("cell not reproducible at G $G")
        println("G $G: $(round(dt; digits = 3)) s per cell (NT $NT, 2 FoV, pair + single) -> ",
                round(dt * n * length(DG_AX) / 3600; digits = 1), " core-h per G node; ",
                join(["ρ($(r[1]),$(r[2])): c $(round(r[9]; sigdigits = 3)) mp_t $(round(r[4]; digits = 2))" for r in rows[[3, 7, 11]]], "; "))
        flush(stdout)
    end
    exit(0)
end

gi = parse(Int, ARGS[2]); G = G_AX[gi]
chunk = length(ARGS) >= 4 ? parse(Int, ARGS[3]) : 1; nchunk = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 1
as_ = [a for a in eachindex(DG_AX) if (a - 1) % nchunk == chunk - 1]
col = Dict(k => Float32[] for k in NAMES); Gc = Float64[]; dGc = Float64[]
t0 = time(); viso = viso_of(G)
for a in as_
    for i in 1:n
        row = cellrow(G, a, i, viso)
        push!(Gc, G); push!(dGc, DG_AX[a])
        for (j, k) in enumerate(NAMES); push!(col[k], row[j]); end
    end
    println("G = $G, dG = $(DG_AX[a]) done, $(round((time() - t0) / 60; digits = 1)) min elapsed"); flush(stdout)
end
commit = get(ENV, "GAIATWIN_COMMIT", "")
isempty(commit) && (commit = strip(read(`git -C $(@__DIR__) rev-parse --short HEAD`, String)))
meta = Dict("model" => "GaiaTwin test-set allon model (scripts/testset/simulate.jl twin_model) with the response-colour far-field rules",
            "ntransit_rev_per_fov" => string(NT_REV), "params" => sprint(show, m),
            "sed_source" => SED, "ntransit_per_fov" => string(NT), "export_commit" => commit, "G" => string(G),
            "chunk" => "$chunk/$nchunk", "axes" => JSON.json(Dict("G" => G_AX, "dG" => DG_AX, "rho_al" => RAL_AX, "rho_ac" => RAC_AX)),
            "order" => "G, dG, rho_al, rho_ac (rho_ac fastest) within this piece")
mkpath(dirname(abspath(ARGS[1])))
Arrow.write(ARGS[1], merge((; G = Gc, dG = dGc), (; (Symbol(k) => col[k] for k in NAMES)...)); metadata = meta, compress = :zstd)
println("wrote ", ARGS[1], ", ", length(Gc), " rows in $(round((time() - t0) / 60; digits = 1)) min")
