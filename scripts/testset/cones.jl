# The cone of test-set stars under the generator's rule (simulate.jl `star_cone`: host pass, the catalogue entries
# within the 10″ floor, the radius from their neighbour-corrected interim), without the rest of the catalogue: the
# stage-B selection and its cost before a run.
#
#   julia -t N --project=. cones.jl <inputs dir> <out.csv> [seed=20261126] <star ids...>
#
# Per star: the near interim (fit, σ_int), the radius, the field sources of the fetched cone inside it (what the
# catalogue pass will simulate) and the host-pass time. Stars run concurrently (TS_MAX_STARS at a time).
include(joinpath(@__DIR__, "run_chunk.jl"))
using Printf

function cones_main(args)
    indir, outcsv = args[1], args[2]
    seed = parse(Int, args[3])
    ids = parse.(Int, args[4:end])
    GTw.PSF2D_MAX[] = parse(Int, get(ENV, "GAIATWIN_PSF2D_MAX", "12000"))
    L = star_loader(indir)
    W = load_world()
    io = open(outcsv, "w")
    println(io, "star_id,n_transits,plx_5p,plx_err_5p,chi2red_5p,plx_interim_sigma,R_arcsec,n_field_fetched,n_field_in_cone,",
            "n_near_entries,t_s")
    lk = ReentrantLock()
    sem = Base.Semaphore(parse(Int, get(ENV, "TS_MAX_STARS", string(max(1, Threads.nthreads())))))
    @sync for sid in ids
        Threads.@spawn Base.acquire(sem) do
            try
                host, cr, scan, field = L.inputs_of(sid)
                t0 = time()
                sc = star_cone(W, host, cr, scan, field; seed)
                nin = count(i -> sc.srcs[i].kind === :field && sc.ρref(i) <= sc.R, 1:length(sc.srcs) - 1)
                nne = count(c -> c !== nothing, sc.cands[sc.near_i])
                f = sc.ic1.fit
                lock(lk) do
                    @printf(io, "%d,%d,%.9g,%.9g,%.9g,%.9g,%.6g,%d,%d,%d,%.1f\n", sid, sc.hp.star.n_transits, f.plx, f.plx_err,
                            f.chi2red, sc.ic1.interim[2], sc.R / 1000, length(field.source_id), nin, nne, time() - t0)
                    flush(io)
                    println("star $sid: R $(round(sc.R / 1000; digits = 1))″, $nin field sources (of $(length(field.source_id))), ",
                            "χ²_red $(round(f.chi2red; digits = 2)), σ_int $(round(sc.ic1.interim[2]; digits = 3)) mas, ",
                            "$(round(time() - t0; digits = 1)) s"); flush(stdout)
                end
            catch e
                lock(lk) do
                    println("ERROR star $sid: ", sprint(showerror, e, catch_backtrace())[1:min(end, 3000)]); flush(stdout)
                end
            end
        end
    end
    close(io)
end

cones_main(ARGS)
