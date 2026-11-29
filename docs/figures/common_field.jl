# A real target for the scanning, crowding and attitude pages: Gaia DR3 2926033267402660224, a G = 14.8 M dwarf at
# b = −11°, its 103 transits from the DR3-span commanded scan law, and the real Gaia DR3 sources in the other field
# of view of each transit (fetched from the Gaia archive about
# the mapped direction: 20″ at all G, 80″ at G < 18).
using Arrow

const PREP = get(() -> joinpath(ENV["GAIATWIN_PROJECT"], "dr4/sim-testset-v3-prep/inputs"), ENV, "GAIATWIN_DOCS_FIELD")
const HOSTS = get(() -> joinpath(ENV["GAIATWIN_PROJECT"], "dr4/sim-testset-v2/inputs/hosts_dr3.arrow"), ENV, "GAIATWIN_DOCS_HOSTS")
const BRIGHT = get(() -> joinpath(ENV["GAIATWIN_PROJECT"], "dr4/universe/dr3_bright_g13.arrow"), ENV, "GAIATWIN_DOCS_BRIGHT")
const STAR = 765

function field_target()
    S = Arrow.Table(joinpath(PREP, "scanlaw_v3_dr3span.arrow"))
    rows = findall(==(STAR), S.star_id)
    H = Arrow.Table(HOSTS)
    h = findfirst(==(STAR), H.star_id)
    target = (; ra = H.ra[h], dec = H.dec[h], pmra = H.pmra[h], pmdec = H.pmdec[h], epoch = 2016.0)
    G = Float64(H.phot_g_mean_mag[h])
    o = sortperm(S.t_gaia[rows]); rows = rows[o]
    tr = Transits(S.epoch[rows] .+ 2400000.5, S.scan_pos_angle[rows], S.parallax_factor_al[rows])
    return (; target, G, bp_rp = Float64(H.bp_rp[h]), tr, t_gaia = Float64.(S.t_gaia[rows]), fov = Int.(S.fov[rows]),
            pids = rows .- 1, source_id = H.source_id[h])
end

function field_universe(pids)
    O = Arrow.Table(joinpath(PREP, "ofov_dr3span_pilot.arrow"))
    keep = Set(pids)
    rr = findall(p -> p in keep, O.pid)
    rr = rr[unique(i -> O.source_id[rr[i]], eachindex(rr))]
    return gaia_universe((; source_id = O.source_id[rr], ra = O.ra[rr], dec = O.dec[rr], pmra = O.pmra[rr],
                          pmdec = O.pmdec[rr], phot_g_mean_mag = O.phot_g_mean_mag[rr], bp_rp = O.bp_rp[rr],
                          phot_rp_mean_mag = O.phot_rp_mean_mag[rr], parallax = O.parallax[rr]))
end

bright_universe() = gaia_universe(Arrow.Table(BRIGHT))
