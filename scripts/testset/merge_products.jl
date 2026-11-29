# Merge the chunk outputs of run_chunk.jl into the test set's products and truth.
#
#   julia +1.12.6 --project=scripts/testset scripts/testset/merge_products.jl <inputs dir> <chunks dir> <test-set dir> [seed=20261126]
#
# Writes <test-set dir>/products/stars.arrow (one row per star: everything StarInputs is built from, plus the DR4-like
# per-CCD and photometric columns; simulated observables only), products/catalogue.arrow (the cone's catalogue
# entries per star; observables only), truth/hosts.arrow (with the host-side truth bookkeeping), truth/companions.arrow
# (the truth with the observed outcomes joined: detections, catalogue resolution, CPM-candidate status, signal sizes),
# truth/catalogue.arrow (origin and truth of every catalogue entry) and truth/field.arrow (every field source of the
# cones: the truth used, detections, catalogue outcome).
include(joinpath(@__DIR__, "truth.jl"))
using Printf

cols(rows) = (; (k => [getproperty(x, k) for x in rows] for k in keys(first(rows)))...)
# A star simulated again (a later chunk file, in name order, holds it: e.g. the re-runs `*_99xx`) takes its rows from
# that file only, in all three tables
function latest_file(dir)
    fs = sort(filter(f -> startswith(f, "stars_") && endswith(f, ".arrow"), readdir(dir)))
    owner = Dict{Int,String}()
    for f in fs, s in Arrow.Table(joinpath(dir, f)).star_id
        owner[Int(s)] = replace(f, "stars_" => "")
    end
    return owner
end
function readall(dir, prefix, owner)
    fs = sort(filter(f -> startswith(f, prefix) && endswith(f, ".arrow"), readdir(dir)))
    rows = NamedTuple[]
    for f in fs
        tag = replace(f, prefix => "")
        t = Arrow.Table(joinpath(dir, f))
        ks = propertynames(t)
        for i in 1:length(getproperty(t, ks[1]))
            get(owner, Int(t.star_id[i]), "") == tag || continue
            push!(rows, (; (k => (x = getproperty(t, k)[i]; x isa AbstractVector ? collect(x) : x) for k in ks)...))
        end
    end
    return rows
end

function main(args)
    indir, chdir, out = args[1], args[2], args[3]
    seed = length(args) >= 4 ? parse(Int, args[4]) : 20261126
    mkpath(joinpath(out, "products")); mkpath(joinpath(out, "truth"))
    owner = latest_file(chdir)
    stars = readall(chdir, "stars_", owner); cands = readall(chdir, "cands_", owner); outc = readall(chdir, "outcomes_", owner)
    ctru = readall(chdir, "candtruth_", owner); fout = readall(chdir, "fieldout_", owner); htru = readall(chdir, "hosttruth_", owner)
    hto = Dict(r.star_id => r for r in htru)
    sort!(stars; by = r -> r.star_id)
    H = Arrow.Table(joinpath(indir, "truth_hosts.arrow")); C = Arrow.Table(joinpath(indir, "truth_companions.arrow"))
    D = Arrow.Table(joinpath(indir, "hosts_dr3.arrow"))
    hi = Dict(Int(H.star_id[i]) => i for i in eachindex(H.star_id)); di = Dict(Int(D.star_id[i]) => i for i in eachindex(D.star_id))
    # v2: no interim parallax drawn about the truth (v1's plx0); the cone radius (cone_radius_mas) is in the star rows,
    # sized by simulate.jl from the simulated catalogue solution
    srows = stars
    # every cone must lie inside the DR3 cone that was fetched for it
    F = Arrow.Table(joinpath(indir, "field.arrow"))
    fetched = Dict{Int,Float64}()
    for i in eachindex(F.star_id); fetched[Int(F.star_id[i])] = F.cone_radius_deg[i] * 3.6e6; end
    bad = [s.star_id for s in srows if s.cone_radius_mas > get(fetched, s.star_id, 60_000.0) * (1 + 1e-9)]
    isempty(bad) || @warn "cone wider than the fetched DR3 cone (fetch more: fetch_field_ext.py)" bad
    Arrow.write(joinpath(out, "products", "stars.arrow"), cols(srows))
    Arrow.write(joinpath(out, "products", "catalogue.arrow"), cols(cands))
    isempty(ctru) || Arrow.write(joinpath(out, "truth", "catalogue.arrow"), cols(ctru))
    isempty(fout) || Arrow.write(joinpath(out, "truth", "field.arrow"), cols(fout))
    # truth with outcomes
    oc = Dict((r.star_id, r.body) => r for r in outc)
    sim_ids = Set(r.star_id for r in stars)
    crows = NamedTuple[]
    for i in eachindex(C.star_id)
        sid = Int(C.star_id[i]); sid in sim_ids || continue
        r = (; (k => getproperty(C, k)[i] for k in propertynames(C))...)
        h = hi[sid]
        o = get(oc, (sid, r.body), nothing)
        # signal sizes: the semi-major axis of the host's reflex orbit due to this body alone (mas), and its RV
        # semi-amplitude (km/s); the true Jacobi orbit sizes are in the system, this is the per-body scale
        Mtot = H.mass[h] + r.mass
        a_au = cbrt((r.P_days / DAY_YR)^2 * Mtot)
        a_reflex = r.kind == "binary" || r.sub > 0 ? NaN : a_au * r.mass / Mtot * H.plx[h]
        K = r.kind == "binary" || r.sub > 0 ? NaN : 29.785 * r.mass / sqrt(Mtot) / sqrt(a_au) * sin(r.inc) / sqrt(1 - r.e^2)
        push!(crows, merge(r, (; a_au, sep_mas_mean = a_au * H.plx[h], a_reflex_mas = a_reflex, K_host_kms = K,
            G_app = o === nothing ? Inf : o.G, dG = o === nothing ? Inf : o.dG, rho_ref_mas = o === nothing ? NaN : o.rho_ref_mas,
            n_det = o === nothing ? 0 : o.n_det, resolved = o === nothing ? false : o.resolved,
            in_host_image = o === nothing ? false : o.in_image, catalogue_5p = o === nothing ? false : o.catalogue_5p,
            # a CPM candidate: a resolved catalogue source inside the star's cone (all of them here)
            cpm_candidate = o === nothing ? false : o.resolved)))
    end
    Arrow.write(joinpath(out, "truth", "companions.arrow"), cols(crows))
    hrows = NamedTuple[]
    for s in srows
        h = hi[s.star_id]
        r = (; (k => getproperty(H, k)[h] for k in propertynames(H))...)
        ht = hto[s.star_id]
        push!(hrows, merge(r, (; (k => getproperty(ht, k) for k in keys(ht) if k != :star_id)...)))
    end
    Arrow.write(joinpath(out, "truth", "hosts.arrow"), cols(hrows))
    @printf("merged %d stars, %d catalogue entries, %d companion rows, %d field sources\n", length(srows), length(cands), length(crows), length(fout))
end

main(ARGS)
