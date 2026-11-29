# Truth of the test set: host parameters and every companion's orbit and physical state.
#
#   julia +1.12.6 --project=scripts/testset scripts/testset/make_truth.jl <hosts_dr3.arrow> <out dir> [seed=20261126]
#
# Writes <out>/truth_hosts.arrow and <out>/truth_companions.arrow (simulate.jl adds the observed outcomes:
# resolved / CPM candidate status, detections). Each host's draws use their own stream Xoshiro([seed, star_id, 1]).
include(joinpath(@__DIR__, "truth.jl"))

function main(args)
    hpath, out = args[1], args[2]
    seed = length(args) >= 3 ? parse(Int, args[3]) : 20261126
    mkpath(out)
    H = Arrow.Table(hpath)
    grid = load_isochrone_grid(PATHS.mist)
    bins = load_population()
    println("population bins (median host mass): ", join(["$(b.name) $(round(b.mass; digits=3))" for b in bins], ", "))
    atmo = load_atmo()
    P = load_physics(grid, atmo)          # v2 physics (truth.jl, end)
    HP = host_prior(grid, P.imf)          # the host IMF is GaiaTempest's HostMassPrior (truth.jl, "HOST IMF")
    rmod = GT.RemnantModel()
    hrows = NamedTuple[]; crows = NamedTuple[]
    n = length(H.star_id)
    for r in 1:n
        sid = Int(H.star_id[r])
        rng = Xoshiro(UInt64[seed, sid, 1])
        row = (; parallax = Float64(H.parallax[r]), G = Float64(H.phot_g_mean_mag[r]),
                 bp_rp = H.bp_rp[r] === missing ? NaN : Float64(H.bp_rp[r]))
        h = draw_host_v2(rng, row, grid, HP, atmo, P, seed, sid)
        hs = if h.class == "WD"                # v2: the model's photometry (Montreal sequence of the drawn WD)
            w = wd_state(P.wd, h.wd_atm, h.M, h.log_tcool)
            (; luminous = true, MG = w.G, MBP = w.BP, MRP = w.RP, MRVS = GT.grvs_from_gaia(w.G, w.RP), Teff = w.Teff, logg = w.logg)
        elseif h.redrawn                       # v2: the merged grid (ATMO / BHAC15 / blend / MIST)
            body_state(h.M < M_HBURN ? :BD : :star, h.M, h.log_age, h.feh, grid, atmo; P)
        else
            body_state(:star, h.M, h.log_age, h.feh, grid, atmo)
        end
        if h.class == "giant"
            hs = (; hs..., Teff = h.Teff, logg = h.logg)
        end
        # a WD companion's envelope: GaiaTempest's P(DA | mass, cooling age) (`wd_envelope`), on its own stream, at the
        # cooling age `body_state` reads it at (only a WD's is used)
        function watm(c)
            c.kind === :WD || return "H"
            mi, _ = GT._ifmr_inv(c.m)
            ltc = log10(10^h.log_age - 10^min(GT._lifetime_logage(grid, h.feh, mi), h.log_age - 1e-6))
            return wd_envelope(rand(Xoshiro(UInt64[seed, sid, 13, c.slot, c.sub])), c.m, ltc)
        end
        sys = nothing; nrej = 0; dropped = 0
        for attempt in 1:200
            sys = draw_system(rng, h, bins, grid; rmod)
            # WD hosts: companions inside 2 au at periastron did not survive the progenitor's AGB phase (removed);
            # an unresolved luminous companion (projected < 1″ at J2017.5) brighter in G than the host contradicts the
            # observed source, whose primary is the brightest unresolved star (GaiaTempest's labelling rule): redrawn.
            # Happens around WD/UCD hosts and for remnant (WD) companions of M dwarfs
            if h.class == "WD"
                keep = trues(length(sys.comps))
                for (k, c) in enumerate(sys.comps)
                    c.sub == 0 || continue
                    a = cbrt((c.P_days / DAY_YR)^2 * (h.M + c.m))
                    a * (1 - c.e) < 2.0 && (keep[findall(x -> x.slot == c.slot, sys.comps)] .= false)
                end
                dropped += count(!, keep)
                sys = (; sys..., comps = sys.comps[keep])
            end
            if !isempty(sys.comps)
                bad = false
                S = build_system(h, sys.comps, row.parallax)
                sol = PO.orbitsolve(S, REF_EPOCH_MJD)
                for c in sys.comps
                    (c.sub == 0 && count(x -> x.slot == c.slot, sys.comps) > 1) && continue    # a binary slot's row is not a body
                    st = body_state(c.kind, c.m, h.log_age, h.feh, grid, atmo; P, atm = watm(c))
                    st.luminous || continue
                    ρ = hypot(PO.raoff(sol, body_name(c), :A), PO.decoff(sol, body_name(c), :A))
                    (ρ < 1000 && st.MG < h.MG) && (bad = true)
                end
                bad && (nrej += 1; continue)
            end
            break
        end
        push!(hrows, (; star_id = sid, source_id = Int64(H.source_id[r]), host_class = h.class, mass = h.M, log_age = h.log_age,
            feh = h.feh, A0 = h.A0, MG = hs.MG, MBP = hs.MBP, MRP = hs.MRP, MRVS = hs.MRVS, Teff = hs.Teff, logg = hs.logg,
            plx = row.parallax, ra = Float64(H.ra[r]), dec = Float64(H.dec[r]),
            pmra = Float64(H.pmra[r]), pmdec = Float64(H.pmdec[r]),
            # systemic RV: DR3's where it has one (its scatter for binaries is small at the 100 pc sample's level),
            # else N(0, 35 km/s) (local-disc dispersion) on its own stream
            rv_sys = H.radial_velocity[r] === missing ? 35.0 * randn(Xoshiro(UInt64[seed, sid, 4])) : Float64(H.radial_velocity[r]),
            rv_sys_from_dr3 = H.radial_velocity[r] !== missing,
            G_dr3 = row.G, bp_rp_dr3 = row.bp_rp, pop_bin = sys.bin, pop_t_interp = sys.t_interp, pop_draw = sys.draw,
            pop_pool_draw = sys.pool_draw, pop_rate_total = sys.Lambda, pop_En_bin = sys.En,
            n_slots_drawn = sys.N, n_comps = length(sys.comps), n_stability_redraws = sys.n_redraw, n_label_redraws = nrej,
            n_dropped_agb = dropped, host_ess = h.ess,
            wd_atm = h.wd_atm, log_tcool = h.log_tcool, mass_init = h.mass_init, host_redrawn_v2 = h.redrawn))
        for c in sys.comps
            isbin = c.sub == 0 && count(x -> x.slot == c.slot, sys.comps) > 1
            st = isbin ? body_state(:planet, c.m, h.log_age, h.feh, grid, atmo) :
                 body_state(c.kind, c.m, h.log_age, h.feh, grid, atmo; P, atm = watm(c))
            # a slot that is a binary: its row is the outer orbit of the pair's barycentre (not a body); the bodies are
            # the sub = 1, 2 rows (inner orbit, sub 2 about sub 1)
            push!(crows, (; star_id = sid, body = isbin ? "c$(c.slot)ab" : String(body_name(c)), slot = c.slot, sub = c.sub,
                kind = isbin ? "binary" : String(c.kind),
                mass = c.m, q = c.m / h.M, P_days = c.P_days, e = c.e, inc = c.inc, omega = c.ω, Omega = c.Ω,
                tp_mjd = c.tp, cell_i = c.cell_i, cell_j = c.cell_j, luminous = st.luminous, MG = st.MG, MBP = st.MBP,
                MRP = st.MRP, MRVS = st.MRVS, Teff = st.Teff, logg = st.logg,
                wd_atm = c.kind === :WD && !isbin ? watm(c) : ""))
        end
        r % 200 == 0 && println("host $r / $n"); flush(stdout)
    end
    cols(rows) = (; (k => [getproperty(x, k) for x in rows] for k in keys(first(rows)))...)
    Arrow.write(joinpath(out, "truth_hosts.arrow"), cols(hrows))
    Arrow.write(joinpath(out, "truth_companions.arrow"), cols(crows))
    println("wrote $(length(hrows)) hosts and $(length(crows)) companion rows to $out")
end

main(ARGS)
