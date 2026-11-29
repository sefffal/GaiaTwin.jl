# The allon simulator on the test set's actual pair transits (geometry.jl output), for the table validation.
#
#   julia --project=scripts validate_sim.jl <geometry.arrow> <out.arrow> <task> <ntask>
#
# Per star (stars split round-robin over tasks) and transit: GaiaTwin.simulate with the star's own geometry (rho_al,
# rho_ac, field of view and Julian date of every transit), host and image-secondary magnitudes, twice:
#   *_tab  the table's colour convention (5800 K / log g 4.5 both, no extinction): what the table should reproduce
#          up to interpolation and Monte Carlo error;
#   *_col  the stars' own SEDs and extinction (the test set's inputs; tsed/gsed as simulate.jl): what the table's
#          colour convention leaves out.
# shift = pair centroid minus the same-seed single star (mas); nmp = AF windows flagged multi-peak (of 9);
# gfrac = (IPD flux of the pair minus the same-seed single star) / f, the secondary's share in the primary's amplitude;
# bprp_h, bprp_c = the stars' BP − RP on the MIST main sequence at their Teff (GaiaTwin `mist_sequence`, held at its
# ends: 2886 K and 16147 K), the colour a GaiaTempest lookup is given.
using Arrow
include(joinpath(@__DIR__, "..", "allon_cell.jl"))
geo = Arrow.Table(ARGS[1]); task = parse(Int, ARGS[3]); ntask = parse(Int, ARGS[4])
m = twin_model()
tsed(x) = isfinite(x) ? x : 5800.0; gsed(x) = isfinite(x) ? x : 4.5
ids = sort(unique(geo.star_id)); mine = ids[task:ntask:end]
out = (; star_id = Int[], t = Int[], shift_tab = Float64[], shift_col = Float64[], nmp_tab = Int8[], nmp_col = Int8[],
       psm_tab = Float64[], lost_tab = Bool[], gfrac_tab = Float64[], gfrac_col = Float64[], bprp_h = Float64[], bprp_c = Float64[])
const MS = GT.mist_sequence()
function ms_bprp(T)
    o = sortperm(MS.Teff); x = MS.Teff[o]; c = (MS.MBP .- MS.MRP)[o]
    T <= x[1] && return c[1]; T >= x[end] && return c[end]
    k = searchsortedlast(x, T); u = (T - x[k]) / (x[k+1] - x[k])
    return (1 - u) * c[k] + u * c[k+1]
end
t0 = time()
for (j, sid) in enumerate(mine)
    r = findall(==(sid), geo.star_id)
    T = length(r); Gh = geo.Gh[r[1]]; dG = geo.Gc[r[1]] - Gh
    jd = geo.epoch[r] .+ 2400000.5; fv = Int.(geo.fov[r])
    a = cell_sim(m, Gh, dG, geo.ral[r], geo.rac[r], fv, 900_000 + sid, T; jd)
    b = cell_sim(m, Gh, dG, geo.ral[r], geo.rac[r], fv, 900_000 + sid, T; jd,
                 teff = (tsed(geo.teff_h[r[1]]), tsed(geo.teff_c[r[1]])), logg = (gsed(geo.logg_h[r[1]]), gsed(geo.logg_c[r[1]])),
                 a0 = geo.A0[r[1]])
    append!(out.star_id, fill(sid, T)); append!(out.t, geo.t[r])
    append!(out.shift_tab, a.c .- a.c0); append!(out.shift_col, b.c .- b.c0)
    append!(out.nmp_tab, a.nmp); append!(out.nmp_col, b.nmp); append!(out.psm_tab, a.p_sm); append!(out.lost_tab, a.lost)
    f = 10^(-0.4dG)
    append!(out.gfrac_tab, (a.gf .- a.gf0) ./ f); append!(out.gfrac_col, (b.gf .- b.gf0) ./ f)
    append!(out.bprp_h, fill(ms_bprp(tsed(geo.teff_h[r[1]])), T)); append!(out.bprp_c, fill(ms_bprp(tsed(geo.teff_c[r[1]])), T))
    Arrow.write(ARGS[2], out)                       # after every star: a killed task keeps what it finished
    println("star $sid ($j/$(length(mine))): G $(round(Gh; digits = 2)) dG $(round(dG; digits = 2)), $T transits, $(round(time() - t0; digits = 0)) s"); flush(stdout)
end
Arrow.write(ARGS[2], out)
println("wrote $(ARGS[2]): $(length(out.t)) transits")
