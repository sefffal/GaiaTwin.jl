# The parallax interim and the cone of existing test-set products under GaiaTempest's neighbour-corrected, capped
# interim (branch plx-interim-cap), without re-simulating: the rule of simulate.jl step 5 applied to the products.
#
#   julia -t N --project=. reinterim.jl <test-set dir> <out products dir> [report.csv]
#
# Per star of <dir>/products: the interim from its catalogue entries within the 10″ floor (and every resolved
# companion; which entries the generator simulated first is decided, as there, by the true separation at J2017.5,
# truth/catalogue.arrow `true_rho_mas`) sizes the radius R = max(10″, 1.25 ρ_max); the catalogue is cut to R (the same
# rule) and the stored fit and interim are the loader's own (`testset_interim`) on the cut products, which R must cover.
# A star whose new radius exceeds the radius its catalogue is complete to (beyond 1e-9 relative, the roundoff between
# the generator's former fit and GaiaTempest's) cannot be cut: it is left out of the output and listed (it must be
# re-simulated; the neighbours' variance A in the errors widens σ̂ and so the interim of a star without excess noise
# slightly). Writes <out>/stars.arrow and <out>/catalogue.arrow (same columns; `plx_5p`,
# `plx_err_5p`, `chi2red_5p`, `plx_interim`, `plx_interim_sigma`, `rho_max_mas`, `cone_radius_mas`, `n_cat` replaced)
# and a per-star report.
using Printf
include(joinpath(@__DIR__, "simulate.jl"))       # CONE, cone_of, the loader's testset_interim

function main(args)
    dir, out = args[1], args[2]
    rep = length(args) >= 3 ? args[3] : joinpath(out, "reinterim_report.csv")
    mkpath(out)
    t = Arrow.Table(joinpath(dir, "products", "stars.arrow"))
    c = Arrow.Table(joinpath(dir, "products", "catalogue.arrow"))
    tc = Arrow.Table(joinpath(dir, "truth", "catalogue.arrow"))
    table = GT.load_response_table(_TS_PATHS.response_table)
    truth = Dict((Int64(tc.star_id[k]), Int64(tc.cand_source_id[k])) => (String(tc.origin[k]), Float64(tc.true_rho_mas[k]))
                 for k in eachindex(tc.star_id))
    rows = Dict{Int64,Vector{Int}}()
    for (k, s) in enumerate(c.star_id); push!(get!(rows, Int64(s), Int[]), k); end
    ns = length(t.star_id)
    res = Vector{Any}(nothing, ns)
    Rmin = CONE.min_radius_arcsec * 1000
    Threads.@threads :dynamic for i in 1:ns
        sid = Int64(t.star_id[i])
        ks = get(rows, sid, Int[])
        tr = [truth[(sid, Int64(c.cand_source_id[k]))] for k in ks]
        within(r) = [ks[j] for j in eachindex(ks) if tr[j][1] == "companion" || tr[j][2] <= r]
        near = within(Rmin)
        ic1 = testset_interim(t, i, c, near, Rmin, table)
        R = cone_of(ic1.interim).cone_radius_mas
        Rold = t.cone_radius_mas[i]
        # the same radius to roundoff (the generator's own five-parameter fit against GaiaTempest's, no light) is not
        # a larger one
        if R > Rold * (1 + 1e-9)
            res[i] = (; sid, keep = Int[], ok = false, why = "grows", R, Rold, ic1, ic = ic1, cf = cone_of(ic1.interim), nnear = length(near))
            continue
        end
        keep = within(R)
        ic = testset_interim(t, i, c, keep, R, table)
        cf = cone_of(ic.interim)
        ok = cf.rho_max_mas <= R
        res[i] = (; sid, keep, ok, why = ok ? "" : "uncovered", R, Rold, ic1, ic, cf, nnear = length(near))
    end
    good = [i for i in 1:ns if res[i].ok]
    bad = [i for i in 1:ns if !res[i].ok]
    open(rep, "w") do io
        println(io, "star_id,status,plx_5p_old,plx_err_5p_old,chi2red_5p_old,sigma_old,R_old_arcsec,n_cat_old,n_near,",
                "chi2red_near,sigma_near,plx_5p,plx_err_5p,chi2red_5p,sigma_new,R_new_arcsec,rho_max_new_arcsec,n_cat_new")
        for i in 1:ns
            r = res[i]
            @printf(io, "%d,%s,%.9g,%.9g,%.9g,%.9g,%.6g,%d,%d,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g,%.6g,%.6g,%d\n", r.sid,
                r.ok ? "ok" : r.why, t.plx_5p[i], t.plx_err_5p[i], t.chi2red_5p[i], t.plx_interim_sigma[i], r.Rold / 1000,
                t.n_cat[i], r.nnear, r.ic1.fit.chi2red, r.ic1.interim[2], r.ic.fit.plx, r.ic.fit.plx_err, r.ic.fit.chi2red,
                r.ic.interim[2], r.R / 1000, r.cf.rho_max_mas / 1000, length(r.keep))
        end
    end
    println("$(length(good)) stars recomputed, $(length(bad)) left out: ",
            join(["$(res[i].sid) ($(res[i].why))" for i in bad], ", "))
    # products: the kept stars with the new columns, their cut catalogues
    new = Dict(:plx_5p => [res[i].ic.fit.plx for i in good], :plx_err_5p => [res[i].ic.fit.plx_err for i in good],
               :chi2red_5p => [res[i].ic.fit.chi2red for i in good], :plx_interim => [res[i].ic.interim[1] for i in good],
               :plx_interim_sigma => [res[i].ic.interim[2] for i in good], :rho_max_mas => [res[i].cf.rho_max_mas for i in good],
               :cone_radius_mas => [res[i].R for i in good], :n_cat => [length(res[i].keep) for i in good])
    st = (; (k => (haskey(new, k) ? new[k] : collect(getproperty(t, k)[good])) for k in propertynames(t))...)
    Arrow.write(joinpath(out, "stars.arrow"), st)
    kc = reduce(vcat, [res[i].keep for i in good]; init = Int[])
    ct = (; (k => collect(getproperty(c, k)[kc]) for k in propertynames(c))...)
    Arrow.write(joinpath(out, "catalogue.arrow"), ct)
    println("wrote $(length(good)) stars, $(length(kc)) catalogue entries to $out")
end

main(ARGS)
