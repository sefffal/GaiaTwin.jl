# Real other-FoV sources in the pilot hosts' windows (DR3 span): per transit, the window scene from the fetched DR3
# patches (AF) and the RVS strip; how often a source reaches an AF window, how bright relative to the host, and the
# conflicts and multi-peak flags the image model then produces.
#   julia --project=scripts scripts/testset/ofov_pilot_stats.jl PREP_DIR TESTSET_DIR
using GaiaTwin, Arrow, Random, Statistics, Printf
const G = GaiaTwin
function main(prep, ts)
    sl = G.CommandedScanLaw()
    sc = Arrow.Table(joinpath(prep, "inputs", "scanlaw_v3_dr3span.arrow"))
    of = Arrow.Table(joinpath(prep, "inputs", "ofov_dr3span_pilot.arrow"))
    h = Arrow.Table(joinpath(ts, "inputs", "hosts_dr3.arrow"))
    hrow = Dict(Int(h.star_id[i]) => i for i in eachindex(h.star_id))
    ids = parse.(Int, split(read(joinpath(prep, "inputs", "pilot_ids.txt"), String)))
    m = G.rung2_wfe()
    tot = 0; naf = 0; nrvs = 0; nlost = 0; ntrunc = 0; nmp0 = 0; nmp1 = 0; nbright = 0; dc = Float64[]
    println(" star     G   transits  AF-src  ΔG<3   RVS-src(G<18)  lost-CCD  trunc-CCD  mp(no ofov→ofov)  max|Δc| mas")
    for sid in ids
        k = hrow[sid]
        rows = findall(==(sid), sc.star_id)
        Gh = h.phot_g_mean_mag[k]
        u = G.radec_vec(deg2rad(h.ra[k]), deg2rad(h.dec[k]))
        geom = [G.transit_geometry(sl, u, sc.fov[r], sc.t_gaia[r]) for r in rows]
        sel = findall(p -> p + 1 in rows, of.pid)          # pid is the 0-based row of the scan-law table
        uni = G.gaia_universe((; source_id = of.source_id[sel], ra = of.ra[sel], dec = of.dec[sel], pmra = of.pmra[sel],
                               pmdec = of.pmdec[sel], phot_g_mean_mag = of.phot_g_mean_mag[sel], bp_rp = of.bp_rp[sel],
                               phot_rp_mean_mag = of.phot_rp_mean_mag[sel], parallax = of.parallax[sel]))
        tgt = (; ra = h.ra[k], dec = h.dec[k], pmra = coalesce(h.pmra[k], 0.0), pmdec = coalesce(h.pmdec[k], 0.0), epoch = 2016.0)
        ws = G.window_scene(sl, uni, tgt, geom; G = Gh, rng = Xoshiro(sid), bright = nothing, exclude = (Int(h.source_id[k]),))
        rv = G.strip_scene(sl, uni, tgt, geom; columns = G.RVS_COLUMNS, reach = (66_000.0, 884.0 + 3000.0), G_max = 18.0,
                           exclude = (Int(h.source_id[k]),))
        T = length(geom)
        tr = G.Transits([G.barycentric_time(u, g.t0) + 2455197.5 for g in geom], [g.psi for g in geom],
                        [G.parallax_factor_al(u, g.psi, g.t0) for g in geom])
        sc0 = G.PairScene(Gh, 25.0, 0.0, 0.0; n = T, beta_m = 0.0)
        fv = [g.fov for g in geom]
        hit = findall(!isempty, ws.sources)
        a = count(!isempty, ws.sources); b = count(v -> any(s -> s.G < Gh + 3, v), ws.sources); c = count(!isempty, rv)
        lost = trunc = 0; mp0 = mp1 = 0.0; mx = 0.0
        if !isempty(hit)
            trh = G.Transits(tr.jd[hit], tr.psi[hit], tr.plx_factor[hit])
            s0 = G.simulate(m, trh, G.PairScene(Gh, 25.0, 0.0, 0.0; n = length(hit), beta_m = 0.0); seed = sid, fov = fv[hit])
            s1 = G.simulate(m, trh, G.PairScene(Gh, 25.0, 0.0, 0.0; n = length(hit), beta_m = 0.0); seed = sid, fov = fv[hit],
                            ccd_sources = G.ccd_sources(ws, Gh)[hit])
            lost = count(==(0x80), s1.ccd_acq_flags); trunc = count(==(0x10), s1.ccd_acq_flags)
            mp0 = sum(s0.p_mp) * 9; mp1 = sum(s1.p_mp) * 9
            d = filter(isfinite, s1.centroid .- s0.centroid); mx = isempty(d) ? 0.0 : maximum(abs.(d)); append!(dc, d)
        end
        @printf("%5d %6.2f %6d %8d %6d %10d %13d %9d %9.0f → %-6.0f %10.2f\n", sid, Gh, T, a, b, c, lost, trunc, mp0, mp1, mx)
        tot += T; naf += a; nrvs += c; nlost += lost; ntrunc += trunc; nmp0 += mp0; nmp1 += mp1; nbright += b
    end
    @printf("all: %d transits; AF window reached in %.2f %% (ΔG<3: %.2f %%); RVS window (G<18) in %.1f %%; lost CCDs %d, truncated %d; multi-peak windows %d → %d\n",
            tot, 100naf / tot, 100nbright / tot, 100nrvs / tot, nlost, ntrunc, nmp0, nmp1)
    isempty(dc) || @printf("transit-centroid change where a source reaches the window: |Δ| 50/90/max = %.3f / %.3f / %.2f mas\n",
                           quantile(abs.(dc), 0.5), quantile(abs.(dc), 0.9), maximum(abs.(dc)))
end
main(ARGS[1], ARGS[2])
