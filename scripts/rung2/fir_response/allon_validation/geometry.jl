# allon validation: per-transit pair geometry (with SED parameters, det/loss flags, errors, image count)
# Per-transit pair geometry (host -> image-secondary companion) of the GaiaTwin test set stars, for comparing the
# response table's multi-peak predictions with the simulated flags. Orbits as GaiaTwin-testset truth.jl build_system
# (copied), scan frame as simulate.jl alc/rel_EN: ral = dE sψ + dN cψ, rac = dE cψ − dN sψ.
#   julia --project=<GaiaTempest> testset_geometry.jl <stars.arrow> <companions.arrow> <hosts.arrow> <out.arrow> [v2]
using GaiaTempest, Arrow, Statistics
const PO = GaiaTempest.PlanetOrbits
stars_p, comps_p, hosts_p, out_p = ARGS[1:4]; v2 = length(ARGS) > 4
S = Arrow.Table(stars_p); C = Arrow.Table(comps_p); H = Arrow.Table(hosts_p)
apparent(M, plx, A0, k) = M + 5 * log10(100 / plx) + k * A0
hrow = Dict(H.star_id[i] => i for i in eachindex(H.star_id))
crows = Dict{Int,Vector{Int}}()
for i in eachindex(C.star_id); push!(get!(crows, C.star_id[i], Int[]), i); end
function build_system(M, idx, plx)
    A = PO.Body(mass = M, name = :A)
    bodies = Any[A]; orbits = Any[]; inner = Any[A]
    for k in sort(unique(C.slot[i] for i in idx))
        cs = filter(i -> C.slot[i] == k, idx)
        o = only(filter(i -> C.sub[i] == 0, cs))
        if length(cs) == 1
            B = PO.Body(mass = C.mass[o], name = Symbol("c$(k)")); push!(bodies, B)
            push!(orbits, PO.Orbit(B, about = Tuple(inner); P = C.P_days[o], e = C.e[o], i = C.inc[o], ω = C.omega[o], Ω = C.Omega[o], tp = C.tp_mjd[o]))
            push!(inner, B)
        else
            c1 = only(filter(i -> C.sub[i] == 1, cs)); c2 = only(filter(i -> C.sub[i] == 2, cs))
            B1 = PO.Body(mass = C.mass[c1], name = Symbol("c$(k)a")); B2 = PO.Body(mass = C.mass[c2], name = Symbol("c$(k)b"))
            push!(bodies, B1, B2)
            push!(orbits, PO.Orbit(B2, about = B1; P = C.P_days[c1], e = C.e[c1], i = C.inc[c1], ω = C.omega[c1], Ω = C.Omega[c1], tp = C.tp_mjd[c1]))
            push!(orbits, PO.Orbit((B1, B2), about = Tuple(inner); P = C.P_days[o], e = C.e[o], i = C.inc[o], ω = C.omega[o], Ω = C.Omega[o], tp = C.tp_mjd[o]))
            push!(inner, B1, B2)
        end
    end
    return PO.System(Tuple(bodies), Tuple(orbits); plx = plx)
end
bname(i) = C.sub[i] == 0 ? "c$(C.slot[i])" : "c$(C.slot[i])$(C.sub[i] == 1 ? 'a' : 'b')"
out = (; teff_h = Float64[], logg_h = Float64[], teff_c = Float64[], logg_c = Float64[], A0 = Float64[], det = Int8[], loss = Int8[], sig_t = Float64[], n_img = Int[], star_id = Int[], t = Int[], epoch = Float64[], fov = Int8[], ral = Float64[], rac = Float64[], Gh = Float64[],
       Gc = Float64[], comp = String[], n_ccd_mp = Int8[], n_ccd = Int8[], ipd = Int8[], G_obs = Float64[])
nskip = 0
for r in eachindex(S.star_id)
    sid = S.star_id[r]; haskey(crows, sid) || continue
    h = hrow[sid]; plx = H.plx[h]; A0 = H.A0[h]
    idx = crows[sid]
    isparent(i) = C.sub[i] == 0 && count(j -> C.slot[j] == C.slot[i], idx) > 1
    lum = [i for i in idx if !isparent(i) && C.luminous[i]]
    isempty(lum) && continue
    names = v2 ? String[H.img_secondary[h]] : filter(!isempty, split(S.img_names[r], ";"))
    any(startswith("f"), names) && (global nskip += 1; continue)     # a field source in the image: not a pair
    ep = collect(Float64, S.epoch[r]); ψ = collect(Float64, S.scan_pos_angle[r]); T = length(ep)
    sψ, cψ = sin.(ψ), cos.(ψ)
    sys = build_system(H.mass[h], idx, plx)
    traj = PO.orbitsolve(sys, ep); bc = PO.barycentre(sys)
    Ea = [PO.raoff(traj[k], :A, bc) for k in 1:T]; Na = [PO.decoff(traj[k], :A, bc) for k in 1:T]
    Gh = apparent(H.MG[h], plx, A0, 0.85)
    best = 0; bG = Inf; geo = nothing
    for i in lum
        nm = Symbol(bname(i))
        dE = [PO.raoff(traj[k], nm, bc) for k in 1:T] .- Ea; dN = [PO.decoff(traj[k], nm, bc) for k in 1:T] .- Na
        ral = dE .* sψ .+ dN .* cψ; rac = dE .* cψ .- dN .* sψ
        Gc = apparent(C.MG[i], plx, A0, 0.85)
        (median(abs.(ral)) < 3000 && median(abs.(rac)) < 5000 && Gc < bG) && ((best, bG, geo) = (i, Gc, (ral, rac)))
    end
    best == 0 && continue
    (isempty(names) || bname(best) == names[1] || bname(best) in names) || (global nskip += 1; continue)
    nmp = collect(S.n_ccd_multipeak[r]); ipd = collect(S.ipd[r]); fv = collect(S.fov[r])
    for t in 1:T
        push!(out.teff_h, H.Teff[h]); push!(out.logg_h, H.logg[h]); push!(out.teff_c, C.Teff[best]); push!(out.logg_c, C.logg[best]); push!(out.A0, A0)
        push!(out.det, S.det[r][t]); push!(out.loss, S.loss[r][t]); push!(out.sig_t, S.centroid_pos_error_al[r][t]); push!(out.n_img, H.n_img_neighbours[h])
        push!(out.star_id, sid); push!(out.t, t); push!(out.epoch, ep[t]); push!(out.fov, fv[t]); push!(out.ral, geo[1][t])
        push!(out.rac, geo[2][t]); push!(out.Gh, Gh); push!(out.Gc, bG); push!(out.comp, bname(best)); push!(out.n_ccd_mp, nmp[t])
        push!(out.n_ccd, S.n_ccd[r]); push!(out.ipd, ipd[t]); push!(out.G_obs, S.G[r])
    end
end
Arrow.write(out_p, out)
println("wrote $out_p: $(length(unique(out.star_id))) stars, $(length(out.t)) transits; skipped $nskip (field source in the image / secondary mismatch)")
