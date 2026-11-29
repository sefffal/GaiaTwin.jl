# Every star of a test set through GaiaTempest's test-set loader (driver/bench/testset_source.jl `source_star`): the
# stored parallax interim must agree with the loader's (`testset_plx_prior`), the cone must cover it, and `StarInputs`
# must build. One line per star, a CSV of the interims and the cones, and the failures at the end.
#
#   julia +1.12.6 --project=scripts/testset scripts/testset/loader_check.jl <test-set dir> <out.csv> [star ids...]
#
# The test-set dir holds products-v2.1/stars.arrow and products-v2.1/catalogue.arrow (the loader's paths).
using GaiaTempest, Arrow, Printf

dir, outcsv = ARGS[1], ARGS[2]
ENV["GAIATEMPEST_TESTSET"] = dir
include(joinpath(pkgdir(GaiaTempest), "driver", "bench", "testset_source.jl"))

function main(dir, outcsv, only)
    src = star_source()
    ids = isempty(only) ? source_ids(src) : only
    t = src.t
    failed = Tuple{Int64,String}[]
    io = open(outcsv, "w")
    println(io, "star_id,status,n_cands,rv_block,plx_interim,plx_interim_sigma,cone_radius_mas,rho_max_mas,error")
    for id in ids
        i = src.rows[id]
        try
            st = source_star(src, id)
            nc = length(st.target.cands)
            rvb = st.rvs !== nothing
            @printf(io, "%d,ok,%d,%s,%.10g,%.10g,%.8g,%.8g,\n", id, nc, rvb, t.plx_interim[i], t.plx_interim_sigma[i],
                    t.cone_radius_mas[i], t.rho_max_mas[i])
            println("star $id: StarInputs ok, $nc candidates, RV block $rvb")
        catch e
            msg = replace(sprint(showerror, e), '\n' => ' ', ',' => ';')
            msg = msg[1:min(end, 400)]
            push!(failed, (id, msg))
            @printf(io, "%d,error,0,false,%.10g,%.10g,%.8g,%.8g,%s\n", id, t.plx_interim[i], t.plx_interim_sigma[i],
                    t.cone_radius_mas[i], t.rho_max_mas[i], msg)
            println("star $id: ERROR ", msg)
        end
        flush(stdout); flush(io)
    end
    close(io)
    println("$(length(ids) - length(failed)) of $(length(ids)) stars build StarInputs; $(length(failed)) failed")
    for (id, m) in failed
        println("  FAILED $id: $m")
    end
end

main(dir, outcsv, parse.(Int64, ARGS[3:end]))
