# N14 model side: predicted per-transit on-board detection fraction of the
# secondary, ⟨p_sm⟩ over the primary's DR3-span transits, for every DR3 pair.
# The DR3 analogue is the survival s = matched_transits(secondary)/matched_transits(primary).
#   GAIATWIN_DATA=... julia --project=scripts scripts/n14/model.jl <fwdmodel dir> [model]
include(joinpath(@__DIR__, "..", "fit_e1.jl"))

function main_n14(fw, tag)
    scan = load_scanlaw()
    # "e4inner": the E4 on-board model without its veto, for alternating the
    # veto fit (fit_e4.py) with the ORB6 on-board refit (fit_e1.jl, GAIATWIN_VETO=1)
    m = tag == "rung1p5_e1" ? rung1p5_e1() : tag == "rung1_v1" ? rung1_v1() :
        tag == "e4inner" ? (e = rung1p5_e4(); GT.with(e; onboard = e.onboard.inner)) : error(tag)
    t = Arrow.Table(joinpath(DATA, "ueva_sample.arrow"))   # not all pairs; use the pair sample directly below
    p = Arrow.Table(joinpath(DATA, "pairs_n14.arrow"))
    out = joinpath(DATA, "n14", "n14_model_$tag.csv")
    open(out, "w") do io
        println(io, "hip,psm_mean")
        for i in eachindex(p.hip)
            tr = get(scan, p.gaia_source_id[i], nothing)
            (tr === nothing || length(tr) < 8) && continue
            r = GT.project_al.(p.dE_mas[i], p.dN_mas[i], tr.psi)
            ph = GT.sampling_phases(length(tr), p.gaia_source_id[i] % 2^31; sm = true)
            ps = GT.resolve_prob(m.onboard, m.optics, m.detector, p.G[i], p.dG[i], first.(r), last.(r), ph...)
            println(io, p.hip[i], ',', sum(ps) / length(ps))
        end
    end
    println("wrote $out")
end

main_n14(ARGS[1], get(ARGS, 2, "rung1p5_e1"))
