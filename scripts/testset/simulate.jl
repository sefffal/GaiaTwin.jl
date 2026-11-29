# GaiaTwin simulation of one test-set star and its cone, from the truth to DR4-like released products (v2).
# Included by run_chunk.jl.
#
# Every luminous source of the scene is a `Src`: the host, its luminous companions and every real DR3 field source of
# the cone, each with its apparent along-scan (`a`) and across-scan (`c`) coordinates at every transit (mas, scan frame
# of that transit, about the host's J2017.5 tangent point, all motion included; AC in GaiaTwin's convention
# r_AC = dE cos ψ − dN sin ψ). Per star (`simulate_star`):
#   1. bodies about the barycentre (PlanetOrbits, Jacobi hierarchy of the truth) and the barycentre's rigorous space
#      motion; field sources move linearly from their DR3 J2016.0 positions; the parallax displacement uses the scan
#      law's AL parallax factor and an AC factor from a solar ephemeris (observer at 1.01 au);
#   2. the host's windows with GaiaTwin's highest-fidelity rung-2 model (`twin_model`), with EVERY luminous source
#      whose light reaches them (GaiaTwin's image tables): the brightest in the window region as the pair secondary
#      (window priority, on-board step, template colour), all others imaged with their own spectra (`others`);
#   3. per-transit source creation for every luminous source (companions and field): GaiaTwin's on-ground detection
#      model (scripts/onground) against every brighter neighbour (for companions, the host always, as in v1), times
#      its own on-board (VPU) detection probability V(G) (GaiaTwin det2, the threshold once per source); a source detected in ≥ N_MIN transits is a catalogue source;
#   4. one AGIS realisation of the host (DR4 0/1 weights, calibration noise), its catalogue solution (5p if DR3's
#      acceptance: σ5d,max < 1.2 γ(G) and ≥ 9 visibility periods), the per-transit DR4 `multipeak` flag (any AF window
#      with a second peak, `ipd`), loss and detection flags; epoch and catalogue photometry;
#   5. the removal of real co-moving field sources (bound companions of the real host; every companion is simulated)
#      judged against the simulated catalogue solution, not the truth; the cone radius from observables only
#      (GaiaTempest's production parallax interim `plx_interim` of the host's abscissae with the pull of its catalogued
#      neighbours removed, those within the 10″ floor simulated first, step 7, and the radius the ingest fetches for it);
#   6. RVS (observed system G_RVS = grvs_from_gaia(G_cat, RP_cat) ≤ 14): every luminous source in the host's RVS window
#      (AC light from the rung-2 wavefront PSF at the RVS wavelengths; along scan the whole window, a neighbour's
#      spectrum displaced with its AL offset and cut by the RVS filter), per neighbour and transit its own fate
#      (own window: deblended or deblending failed; no window: removed as a known bright contaminant, or blended);
#      single-template CCF RVs; TodCor-like two-template fit and DR4 double-lined detectability;
#   7. catalogue entries: every catalogue source of the cone (resolved companions and field sources) simulated as a
#      target with GaiaTwin, every luminous neighbour in its windows, on its own detected transits, its own AGIS
#      solution and photometry.
#   8. test set v3 (TESTSET_V3_DIR, GAIATWIN_SCANLAW): every host's own transits from the attitude
#      (scanlaw_v3.jl); in every target's AF windows, sources of the other field of view CCD by CCD (real DR3 sources
#      fetched about each host transit's mapped direction, fetch_ofov.py, and elsewhere a synthetic sky seeded with
#      DR3 counts), window conflicts with their own windows, gates from bright stars on the same CCD (either field of
#      view), and the micro-clank attitude residual; in the host's RVS window, the other field of view's sources with
#      their own fates (replacing v2's random 10.5 % deblending label); DR4-like per-transit time at Gaia, CCD row and
#      across-scan field angle, per-CCD acquisition flags and other-FoV detection records in the products.
include(joinpath(@__DIR__, "truth.jl"))
using Base.Threads: @threads, nthreads

const T_REF_YR = 2017.5
const MAS_PER_RAD = 180 / π * 3.6e6
const KMS_AUYR = 4.740470463533348
const N_MIN = 5
const DUP_DR4 = 120.0                    # mas, DR4 duplicate radius
const DET_FIT = (e0 = -1.726858771552561, e1 = -0.4954449539640184, e2 = 0.6320786502193875, eps_gr = 0.09324407420928991)
const DET_P0 = 0.002                     # spurious per-transit detections near an isolated star (GaiaTempest DetectionFates p0)
const DET_RADIUS = 3000.0                # mas: a detection within this of the host sets the host's per-transit det flag
const RV_GRVS_MAX = 14.0
const SB2_GRVS_MAX = 12.0
const IMAGE_REGION = (3000.0, 5000.0)    # |ρ_AL|, |ρ_AC| (mas, median over transits): the pair secondary's region
const REACH = (2300.0, 5100.0)           # |ρ_AL|, |ρ_AC| (mas): beyond, a source puts no light in a window (tables 1.8″ × 3.6″
                                         # plus the window half-size and two pixels)
const OBS_RADIUS = 30_000.0              # mas: brighter neighbours that can veto a detection (v1's radius about the host)
const DSM_RADIUS = 8000.0                # mas: beyond, the sky-mapper resolves a pair with certainty (d_sm = 1, o = 1)
const RVS_AL_REACH = 66_000.0            # mas: a neighbour's dispersed spectrum (845-872 nm, ~1100 px) overlaps the window
const RVS_AC_REACH = 3000.0              # mas beyond the window edge (AC wings)
const RVS_CONT_BOX = (1250 * 58.9, 10 * 176.8)   # DR3/DR4 bright-contaminant area: 2500 × 20 px about the spectrum
const RVS_DEBLEND_MIN_AC = 530.0         # mas: deblending fails for windowed neighbours closer AC (GaiaTwin rvs_fates)
# Cone: GaiaTempest's production convention (branch plx-interim-cap). The parallax interim is GaiaTempest's
# `plx_interim` of the five-parameter fit of the host's abscissae with its catalogued neighbours' centroid pull removed
# (`plx_interim_fit`), computed on the products by the loader's own `testset_interim` (GaiaTempest
# driver/bench/testset_source.jl, included below: one definition for the generator and the loader's check):
# σ_int = max(min(10 σ_5p √max(χ²_red, 1), 0.5 ϖ_5p), 3 σ_5p, 0.1 mas). The cone must cover required_search_range of it,
# ρ_max = (1 + e_max) cbrt(P_max² M_max) (ϖ_5p + 5 σ_int) (ingest/geometry.py rho_max_mas), and the catalogue is complete
# to the radius ingest fetches, max(10″, 1.25 ρ_max) (cone_radius_arcsec; ingest/config.py "cone"). The radius is sized
# on the interim from the neighbours within the 10″ floor (their entries are simulated first; the field model of that
# sub-cone); the stored interim is that of the whole cone's catalogue, which the radius must cover.
const CONE = (plx_sigmas = 5.0, P_max_days = 1e5 * 365.25, e_max = 0.99, log_mass_grid_top = 0.71,
              M_pri_prior_top = 10^0.71, year_days = 365.25, safety = 1.25, min_radius_arcsec = 10.0)
include(joinpath(pkgdir(GT), "driver", "bench", "testset_source.jl"))

"ρ_max (mas) and the catalogue-complete cone radius (mas) of a parallax interim (μ, σ)."
function cone_of(interim)
    a_max = cbrt((CONE.P_max_days / CONE.year_days)^2 * (CONE.M_pri_prior_top + 10^CONE.log_mass_grid_top))
    plx_max = interim[1] + CONE.plx_sigmas * interim[2]
    ρ = plx_max > 0 ? (1 + CONE.e_max) * a_max * plx_max : NaN
    return (; rho_max_mas = ρ, cone_radius_mas = max(isfinite(ρ) ? CONE.safety * ρ : 0.0, CONE.min_radius_arcsec * 1000))
end

# column tables of a star row and of catalogue entries (the products' layout), as the loader indexes them
_startab(star) = (; (k => [v] for (k, v) in pairs(star))...)
_cattab(rows) = isempty(rows) ? (;) : (; (k => [getproperty(r, k) for r in rows] for k in keys(first(rows)))...)

twin_model() = rung2_wfe(ccd_coma = 0.6, row_coma = 0.4, n_rows = 3, time_defocus = 15.0,
                         template = GTw.DPACTemplate(lag = 0.1),
                         effects = GTw.CCDEffects(bf_al = 3e-7, bf_ac = 1e-7, cti_traps = 30.0, gvpu_sigma = 0.05, gvpu_sigma_sat = 0.3))

struct World
    m::Any; ref::Any; nobox::Any
    lib::Any; inst::Any; err::NamedTuple
    rvs_ac::Dict{Any,Any}; lk::ReentrantLock
    table::Any                           # GaiaTempest's response table (the neighbours' pull in the interim)
    v3::Any                              # test set v3 inputs (load_v3), or nothing
end

const OFOV_R_AF, OFOV_R_RVS, OFOV_G_RVS = 20.0, 80.0, 18.0   # arcsec, arcsec, mag: the fetched patches (fetch_ofov.py)

"""
Test set v3 inputs from TESTSET_V3_DIR (nothing when unset): the attitude (GAIATWIN_SCANLAW), the full-sky DR3
G < 13 universe for gates (bright_g13.arrow), the DR3 sources fetched in the other field of view of each host transit
(ofov.arrow; `pid` = 0-based row of scanlaw_v3.arrow), DR3 counts per HEALPix-6 pixel and 0.5-mag G bin for the
synthetic sky (counts_hp6_g05.arrow), and the micro-clank attitude-noise process (TESTSET_V3_CLANK_SEED).
"""
function load_v3()
    dir = get(ENV, "TESTSET_V3_DIR", "")
    isempty(dir) && return nothing
    sl = GTw.CommandedScanLaw()
    bright = GTw.gaia_universe(Arrow.Table(joinpath(dir, "bright_g13.arrow")))
    O = Arrow.Table(joinpath(dir, "ofov.arrow"))
    rows_of = Dict{Int,Vector{Int}}()
    for (i, p) in enumerate(O.pid); push!(get!(rows_of, Int(p), Int[]), i); end
    C = Arrow.Table(joinpath(dir, "counts_hp6_g05.arrow"))
    counts = GTw.GaiaCounts(C.hp6, C.g05, C.n)
    att = GTw.AttitudeNoise(GTw.MicroClanks(seed = parse(Int, get(ENV, "TESTSET_V3_CLANK_SEED", "20261129"))))
    return (; sl, bright, O, rows_of, counts, att)
end

function load_world()
    GTw.sed_library() === nothing && error("GaiaTwin found no PHOENIX SED library / passbands (set GAIATWIN_SPECLIB, GAIATWIN_PASSBANDS)")
    ref = rung2_ref()
    inner = ref.onboard.inner
    nobox = SMResolution(; Dict{Symbol,Any}(f => getfield(inner, f) for f in fieldnames(SMResolution))..., conflict_al = -1e6, conflict_ac = -1e6)
    lines = [l for l in readlines(joinpath(@__DIR__, "data", "g23h_error_terms.csv")) if !startswith(l, "#")]
    h = split(lines[1], ',')
    col(n) = [parse(Float64, split(l, ',')[findfirst(==(n), h)]) for l in lines[2:end]]
    err = (; G = col("G_mid"), sal = col("sig_AL"), satt = col("sig_att_radec"), scal = col("sig_cal"))
    return World(twin_model(), ref, nobox, GTw.RVSLibrary(), GTw.RVSInstrument(), err, Dict{Any,Any}(), ReentrantLock(),
                 GT.load_response_table(_TS_PATHS.response_table), load_v3())
end

"G23H noise terms at G (mas): per-CCD σ_AL, attitude σ_att and per-transit calibration σ_cal (v1)."
function noise_terms(W::World, G)
    e = W.err
    Gm = e.G[end]
    if G <= Gm
        return (; sal = _lin(G, e.G, e.sal), satt = _lin(G, e.G, e.satt), scal = _lin(G, e.G, e.scal))
    end
    s = e.sal[end] * 10^(0.2 * (G - Gm)) * sqrt(1 + 10^(0.4 * (G - 19))) / sqrt(1 + 10^(0.4 * (Gm - 19)))
    return (; sal = s, satt = e.satt[end], scal = e.scal[end])
end

# ------------------------------------------------------------------------------------------------------------------
# Kinematics
# ------------------------------------------------------------------------------------------------------------------
unitvec(ra, dec) = (cos(dec) * cos(ra), cos(dec) * sin(ra), sin(dec))
"Tangent-plane offsets (mas) of a star at (ra, dec) [rad] at T_REF_YR with parallax, proper motion and RV, about
(ra0, dec0): rigorous linear space motion (perspective acceleration included), parallax excluded (v1)."
function space_track(ra, dec, plx, pmra, pmdec, rv, ra0, dec0, t_yr)
    d = 1000 / plx
    u = collect(unitvec(ra, dec))
    eE = [-sin(ra), cos(ra), 0.0]; eN = [-sin(dec) * cos(ra), -sin(dec) * sin(ra), cos(dec)]
    AU_PC = 1 / 206264.806
    v = (pmra / plx .* eE .+ pmdec / plx .* eN) .* AU_PC .+ (rv / KMS_AUYR * AU_PC) .* u
    r0 = d .* u
    E0 = [-sin(ra0), cos(ra0), 0.0]; N0 = [-sin(dec0) * cos(ra0), -sin(dec0) * sin(ra0), cos(dec0)]
    u0 = collect(unitvec(ra0, dec0))
    ξ = similar(t_yr); η = similar(t_yr)
    for k in eachindex(t_yr)
        r = r0 .+ v .* (t_yr[k] - T_REF_YR)
        w = dot(r, u0)
        ξ[k] = dot(r, E0) / w * MAS_PER_RAD; η[k] = dot(r, N0) / w * MAS_PER_RAD
    end
    return ξ, η
end

"Gnomonic offsets (mas, east and north) of (ra, dec) [deg] about the tangent point (ra0, dec0) [rad]."
function gnomonic(ra, dec, ra0, dec0)
    a, d = deg2rad(ra), deg2rad(dec)
    D = sin(d) * sin(dec0) + cos(d) * cos(dec0) * cos(a - ra0)
    return cos(d) * sin(a - ra0) / D * MAS_PER_RAD, (sin(d) * cos(dec0) - cos(d) * sin(dec0) * cos(a - ra0)) / D * MAS_PER_RAD
end

"""
Parallax factors (east, north) at epochs `mjd` of a star at (ra, dec) [rad] for an observer at L2: 1.01 × the
Earth's barycentric position from the Astronomical Almanac's low-precision solar coordinates. Its AL projection
reproduces the scan law's `parallax_factor_al` to 0.004 rms (checked on 200 hosts); it supplies the AC factor,
which the scan law does not carry.
"""
function parallax_factors_EN(ra, dec, mjd)
    fE = similar(mjd, Float64); fN = similar(mjd, Float64)
    for (k, t) in enumerate(mjd)
        n = t + 2400000.5 - 2451545.0
        L = deg2rad(280.460 + 0.9856474n); g = deg2rad(357.528 + 0.9856003n)
        λ = L + deg2rad(1.915) * sin(g) + deg2rad(0.020) * sin(2g)
        R = 1.00014 - 0.01671cos(g) - 0.00014cos(2g); ε = deg2rad(23.439 - 4e-7n)
        X, Y, Z = R * cos(λ), R * cos(ε) * sin(λ), R * sin(ε) * sin(λ)       # the Sun, geocentric equatorial (au)
        fE[k] = 1.01 * (-X * sin(ra) + Y * cos(ra))
        fN[k] = 1.01 * (-X * sin(dec) * cos(ra) - Y * sin(dec) * sin(ra) + Z * cos(dec))
    end
    return fE, fN
end

"DR3's visibility periods: groups of transits separated from the others by gaps of at least 4 days."
vis_periods(ep) = isempty(ep) ? 0 : 1 + count(>(4.0), diff(sort(ep)))

# ------------------------------------------------------------------------------------------------------------------
# The scene
# ------------------------------------------------------------------------------------------------------------------
"""
A luminous source: magnitudes, SED parameters, apparent AL/AC coordinates per transit (`a`, `c`, mas), radial
velocity per transit, tangent-plane track without parallax (`E`, `N`), parallax, and bookkeeping.
"""
struct Src
    name::String; kind::Symbol; G::Float64; BP::Float64; RP::Float64; RVS::Float64; teff::Float64; logg::Float64
    a::Vector{Float64}; c::Vector{Float64}; vr::Vector{Float64}; E::Vector{Float64}; N::Vector{Float64}
    plx::Float64; pmra::Float64; pmdec::Float64; source_id::Int64; seed::Int64; borrowed::Bool; sig_plx::Float64
end

struct Geo
    ep::Vector{Float64}; ψ::Vector{Float64}; sψ::Vector{Float64}; cψ::Vector{Float64}; fal::Vector{Float64}; fac::Vector{Float64}
    fov::Vector{Int}; tyr::Vector{Float64}; tr::Any; A5::Matrix{Float64}; ra0::Float64; dec0::Float64
    v3::Any                              # (; geom, uni, tg): the host's transit geometry, the star's universe, times at Gaia
end
Geo(g::Geo, v3) = Geo(g.ep, g.ψ, g.sψ, g.cψ, g.fal, g.fac, g.fov, g.tyr, g.tr, g.A5, g.ra0, g.dec0, v3)

"Inverse gnomonic projection about (ra0, dec0) [rad] of tangent-plane offsets (mas): (ra, dec) in radians."
function ignomonic(E, N, ra0, dec0)
    ξ, η = E / MAS_PER_RAD, N / MAS_PER_RAD
    ρ = hypot(ξ, η)
    ρ == 0 && return ra0, dec0
    c = atan(ρ)
    dec = asin(cos(c) * sin(dec0) + η * sin(c) * cos(dec0) / ρ)
    ra = ra0 + atan(ξ * sin(c), ρ * cos(dec0) * cos(c) - η * sin(dec0) * sin(c))
    return ra, dec
end

"A source's catalogue position for GaiaTwin's window scene: its track at the reference transit, with its motion."
function src_target(x, g::Geo)
    k0 = argmin(abs.(g.tyr .- T_REF_YR))
    ra, dec = ignomonic(x.E[k0], x.N[k0], g.ra0, g.dec0)
    return (; ra = rad2deg(ra), dec = rad2deg(dec), pmra = isfinite(x.pmra) ? x.pmra : 0.0,
            pmdec = isfinite(x.pmdec) ? x.pmdec : 0.0, epoch = g.tyr[k0])
end

"""
The star's universe for v3: the real DR3 sources fetched about each host transit's other-FoV direction,
and a synthetic sky (DR3 counts) about every target's own other-FoV direction wherever no real source was fetched
(within 20″ of a patch centre at any G, within 80″ at G < 18).
"""
function v3_universe(W::World, g::Geo, targets, tg, pids, seed)
    V = W.v3; T = length(tg)
    uh = GTw.radec_vec(g.ra0, g.dec0)
    geom = [GTw.transit_geometry(V.sl, uh, g.fov[t], tg[t]) for t in 1:T]
    rr = reduce(vcat, [get(V.rows_of, p, Int[]) for p in pids]; init = Int[])
    rr = rr[unique(i -> V.O.source_id[rr[i]], eachindex(rr))]
    O = V.O
    real = GTw.gaia_universe((; source_id = O.source_id[rr], ra = O.ra[rr], dec = O.dec[rr], pmra = O.pmra[rr], pmdec = O.pmdec[rr],
                              phot_g_mean_mag = O.phot_g_mean_mag[rr], bp_rp = O.bp_rp[rr], phot_rp_mean_mag = O.phot_rp_mean_mag[rr],
                              parallax = O.parallax[rr]))
    vs = [q.v for q in geom]
    c20, c80 = cosd(OFOV_R_AF / 3600), cosd(OFOV_R_RVS / 3600)
    cover(d, Gs) = any(v -> (c = GTw._dot(d, v); c > c20 || (Gs < OFOV_G_RVS && c > c80)), vs)
    cent = NTuple{3,Float64}[]
    for x in targets
        tx = src_target(x, g)
        ux = GTw.radec_vec(deg2rad(tx.ra), deg2rad(tx.dec))
        for t in 1:T
            gx = try GTw.transit_geometry(V.sl, ux, g.fov[t], tg[t]; window = 0.005) catch; nothing end
            gx === nothing || push!(cent, gx.v)
        end
    end
    syn = GTw.synthetic_sky(V.counts, cent, deg2rad(16 / 3600); seed, real_cover = cover)
    return (; geom, uni = vcat(real, syn), tg, n_real = length(real), n_syn = length(syn))
end

alc(E, N, plx, g::Geo) = (E .* g.sψ .+ N .* g.cψ .+ plx .* g.fal, E .* g.cψ .- N .* g.sψ .+ plx .* g.fac)

"Relative (dE, dN) of `b` seen from `x` such that GaiaTwin's projection gives their scan-frame offsets."
function rel_EN(b::Src, x::Src, g::Geo)
    ral = b.a .- x.a; rac = b.c .- x.c
    return ral .* g.sψ .+ rac .* g.cψ, ral .* g.cψ .- rac .* g.sψ, ral, rac
end

function design5(ep_mjd, ψ, f)
    dt = (ep_mjd .- REF_EPOCH_MJD) ./ 365.25
    return hcat(f, sin.(ψ), cos.(ψ), dt .* sin.(ψ), dt .* cos.(ψ))
end

"Spatial hash of the sources' J2017.5 positions (cells of `h` mas) for neighbour searches."
function build_grid(srcs, g::Geo; h = 15_000.0)
    k0 = argmin(abs.(g.tyr .- T_REF_YR))
    grid = Dict{Tuple{Int,Int},Vector{Int}}()
    for (i, s) in enumerate(srcs)
        push!(get!(grid, (floor(Int, s.E[k0] / h), floor(Int, s.N[k0] / h)), Int[]), i)
    end
    return (; grid, h, k0, maxmove = maximum(3.6 * hypot(s.pmra, s.pmdec) + 2.2 * s.plx for s in srcs))
end
"Indices of sources whose J2017.5 position is within `r` (+ the motion over the mission) of source x."
function near(G, srcs, x::Src, r; self = 0)
    k0 = G.k0; h = G.h
    out = Int[]
    span = 3.6                                         # yr: J2014.5-J2020.1 about J2017.5, both ways
    ex, ny = x.E[k0], x.N[k0]
    m = r + span * hypot(x.pmra, x.pmdec) + 2.2 * x.plx
    mx = m + G.maxmove                                 # covers the fastest source's own motion
    lo = floor.(Int, ((ex - mx) / h, (ny - mx) / h)); hi = floor.(Int, ((ex + mx) / h, (ny + mx) / h))
    for ix in lo[1]:hi[1], iy in lo[2]:hi[2]
        for i in get(G.grid, (ix, iy), Int[])
            i == self && continue
            s = srcs[i]
            mm = m + span * hypot(s.pmra, s.pmdec) + 2.2 * s.plx
            hypot(s.E[k0] - ex, s.N[k0] - ny) < mm && push!(out, i)
        end
    end
    return out
end

# ------------------------------------------------------------------------------------------------------------------
# On-ground source creation (scripts/onground/model.jl)
# ------------------------------------------------------------------------------------------------------------------
_σ(x) = 1 / (1 + exp(-x))
"The source's own on-board (VPU) detection probability at its G (GaiaTwin VPUThreshold of rung2_ref; det2)."
onboard_det(W::World, G) = GTw.onboard_detect_prob(W.ref.onboard, G)
function box_out(W::World, a, c)
    inner = W.ref.onboard.inner
    oa = _σ((abs(a) - inner.conflict_al) / 20); oc = _σ((abs(c) - inner.conflict_ac) / 20)
    return 1 - (1 - oa) * (1 - oc)
end
"""
Per-transit probabilities, for a pair whose components have magnitudes Ga (the reference) and Gb (the source being
created), that the pair yields a detection matched to b's own source (`det`, v1's model without the own-threshold
factor: S · [1 − (1 − d_sm (o + (1 − o) ε_in)) (1 − ε_gr p_mp)], with the roles of the brighter and fainter swapped
when b is the brighter), and that b also got its own on-board window (`win` = S · d_sm · o). Zero inside the DR4
duplicate radius. d_sm is the rung2_ref sky-mapper test at the reference's SM sampling phases `phs`; pairs beyond
`DSM_RADIUS` are resolved on board with certainty.
"""
function pair_probs(W::World, Ga, Gb, ral, rac, phs, pmp)
    n = length(ral)
    bright, faint = min(Ga, Gb), max(Ga, Gb)
    dG = faint - bright
    far = minimum(hypot.(ral, rac)) > DSM_RADIUS
    # the RELATIVE sky-mapper test only: the absolute (VPU) threshold enters once per source (detect_probs)
    dsm = far ? ones(n) : GTw.sm_local_resolve_prob(W.nobox, W.ref.optics, W.ref.detector, bright, dG, ral, rac, phs...)
    ein = _σ(DET_FIT.e0 + DET_FIT.e1 * dG + DET_FIT.e2 * (bright - 9.0))
    det = zeros(n); win = zeros(n)
    for t in 1:n
        ρ = hypot(ral[t], rac[t])
        ρ < DUP_DR4 && continue
        S = GTw.veto_survival(W.ref.onboard, dG, ρ)
        o = far ? 1.0 : box_out(W, ral[t], rac[t])
        det[t] = S * (1 - (1 - dsm[t] * (o + (1 - o) * ein)) * (1 - DET_FIT.eps_gr * pmp[t]))
        win[t] = S * dsm[t] * o
    end
    return det, win
end

"""
Per-transit detection and own-window probabilities of source `x` (index `ix`): its own on-board (VPU) detection
probability V(G) (det2, GaiaTwin `onboard_detect_prob`) times the pair
factor against every brighter luminous neighbour within OBS_RADIUS (and, for a host companion, against the host
whatever its brightness, v1's rule). `host_pmp` is the multi-peak fraction of the host's windows (used in the pair
with the host when x is in the host's image).
"""
function detect_probs(W::World, srcs, x::Src, cand, host::Src, g::Geo, host_pmp, in_host_image::Bool)
    T = length(g.ep)
    pc = onboard_det(W, x.G)
    pd = fill(pc, T); pw = fill(pc, T)
    pairs = Src[]
    x.kind === :companion && push!(pairs, host)
    for i in cand
        y = srcs[i]
        y === x && continue
        (x.kind === :companion && y.kind === :host) && continue        # already in
        y.G < x.G || continue
        minimum(hypot.(y.a .- x.a, y.c .- x.c)) < OBS_RADIUS && push!(pairs, y)
    end
    for y in pairs
        ral = x.a .- y.a; rac = x.c .- y.c
        phs = GTw.sampling_phases(T, y.seed; sm = true)
        pmp = (y.kind === :host && in_host_image) ? host_pmp : zeros(T)
        d, w = pair_probs(W, y.G, x.G, ral, rac, phs, pmp)
        pd .*= d; pw .*= w
    end
    return pd, min.(pw, pd)
end

# ------------------------------------------------------------------------------------------------------------------
# AGIS: one realisation (GaiaTwin src/agis/robust.jl `_agis_update` with n_draws = 1, the DR4 0/1 weights) (v1)
# ------------------------------------------------------------------------------------------------------------------
function agis_realise(rng, X::AbstractMatrix, A5, G, nt, ep)
    K, T = size(X)
    ag = GTw.AGISRobust(binary = true)
    x = copy(X)
    for t in 1:T
        nc = nt.scal * randn(rng)
        for k in 1:K; x[k, t] += nc; end
    end
    lost = isnan.(x)
    glitch = (rand(rng, K, T) .< GTw.base_rate(ag, G)) .| lost
    xv = vec(ifelse.(lost, 0.0, x)); gv = vec(glitch)
    A = repeat(A5; inner = (K, 1))
    n = K * T
    s2 = nt.sal^2 + nt.satt^2
    good = .!gv; wv = ones(n); W = ifelse.(good, 1 / sqrt(s2), 0.0)
    R = zeros(n); ε = 0.0; β = zeros(5)
    count(good) > 5 || return nothing
    for _ in 1:ag.n_iter
        count(good) > 5 || break
        β = (A .* W) \ (W .* xv)
        R .= xv .- A * β
        ε = GTw._solve_eps(R, good, wv, s2, count(good) - 5)
        v = s2 + ε^2
        ng = count(i -> abs(R[i] / sqrt(v)) <= GTw.Z_EXCL && !gv[i], 1:n)
        ng > 5 || break
        for i in 1:n
            good[i] = abs(R[i] / sqrt(v)) <= GTw.Z_EXCL && !gv[i]
            W[i] = good[i] ? 1 / sqrt(v) : 0.0
        end
    end
    count(good) > 5 || return nothing
    M = A .* W
    C = inv(Symmetric(M' * M + 1e-12I))
    β = M \ (W .* xv)
    R .= xv .- A * β
    ng = count(good)
    χ2 = sum((R[i]^2 / s2 for i in 1:n if good[i]); init = 0.0)
    S = Diagonal([sin(π / 4), 1.0, 1.0, GTw.SIGMA5D_T / 2, GTw.SIGMA5D_T / 2])
    σ5 = sqrt(maximum(eigvals(Symmetric(S * C * S))))
    used = reshape(good, K, T)
    tused = vec(any(used; dims = 1))
    nvp = vis_periods(ep[tused])
    return (; x, used, lost, sol = β, cov = Matrix(C), epsilon = ε, chi2 = χ2, n_good = ng,
            n_obs = count(!, gv), uwe = sqrt(χ2 / max(ng - 5, 1)), sigma5d = σ5, n_transits = count(tused),
            vis_periods = nvp, five_param = σ5 < 1.2 * GTw.sigma5d_gamma(G) && nvp >= 9)
end

# ------------------------------------------------------------------------------------------------------------------
# GaiaTwin windows of a target with every luminous neighbour that reaches them
# ------------------------------------------------------------------------------------------------------------------
tsed(x) = isfinite(x) ? x : 5800.0
gsed(x) = isfinite(x) ? x : 4.5

"""
    twin_windows(W, srcs, x, cand, g; seed, a0) -> (; sim, sec, others)

GaiaTwin per-CCD windows of target `x`: the secondary is the brightest luminous neighbour whose median offset is in
IMAGE_REGION (window priority, on-board step and template colour see it); every other neighbour that comes within
REACH at any transit is added to the image with its own spectrum.
"""
function twin_windows(W::World, srcs, x::Src, cand, g::Geo; seed::Integer, a0 = 0.0)
    T = length(g.ep)
    reg = Int[]; reach = Int[]
    for i in cand
        y = srcs[i]; y === x && continue
        ral = y.a .- x.a; rac = y.c .- x.c
        any(t -> abs(ral[t]) < REACH[1] && abs(rac[t]) < REACH[2], 1:T) && push!(reach, i)
        (median(abs.(ral)) < IMAGE_REGION[1] && median(abs.(rac)) < IMAGE_REGION[2]) && push!(reg, i)
    end
    sort!(reg; by = i -> srcs[i].G)
    sec = isempty(reg) ? 0 : reg[1]
    others = [i for i in reach if i != sec]
    if sec == 0
        scene = GTw.PairScene(x.G, 25.0, zeros(T), zeros(T); beta_m = 0.0, teff = (tsed(x.teff), 5800.0), logg = (gsed(x.logg), 4.5), a0)
    else
        y = srcs[sec]
        dE, dN = rel_EN(y, x, g)
        scene = GTw.PairScene(x.G, y.G - x.G, dE, dN; beta_m = 0.0, teff = (tsed(x.teff), tsed(y.teff)),
                              logg = (gsed(x.logg), gsed(y.logg)), a0)
    end
    oth = map(others) do i
        y = srcs[i]; dE, dN = rel_EN(y, x, g)
        (; dG = y.G - x.G, dE, dN, teff = tsed(y.teff), logg = gsed(y.logg))
    end
    ws = nothing; xp = nothing; kw = (;)
    if g.v3 !== nothing                  # v3: other field of view, conflicts, gates, micro-clanks
        tx = src_target(x, g); ex = x.source_id > 0 ? (x.source_id,) : ()
        ws = GTw.window_scene(W.v3.sl, g.v3.uni, tx, g.v3.geom; G = x.G, rng = Xoshiro(UInt64[seed, 11]),
                              bright = W.v3.bright, onboard = W.ref.onboard, exclude = ex)
        # BP/RP windows (3.5″ × 2.1″, columns BP and RP): the other field of view's light in the transit photometry
        xp = GTw.strip_scene(W.v3.sl, g.v3.uni, tx, g.v3.geom; columns = 12:13, reach = (6000.0, 6000.0), G_max = x.G + 8,
                             exclude = ex)
        kw = (; ccd_sources = GTw.ccd_sources(ws, x.G), gate_lines = ws.gate_lines, attitude = W.v3.att,
              t_gaia = [q.t0 for q in ws.geom])
    end
    sim = GTw.simulate(W.m, g.tr, scene; seed, fov = g.fov, others = isempty(oth) ? nothing : oth, kw...)
    collect(Int, sim.fov) == g.fov || error("GaiaTwin used another field of view than the scan law's")
    return (; sim, sec, others, ws, xp)
end

apparent(Mabs, plx, A0, k) = Mabs + 5 * log10(100 / plx) + k * A0
const K_EXT = (G = 0.85, BP = 1.08, RP = 0.63)
fl(m, zp) = 10^(-0.4 * (m - zp))

"""
Epoch and catalogue photometry of a target from its simulated windows: per-CCD G from the IPD flux (0.002 relative
floor), per-transit BP/RP from the XP apertures over the target and every luminous neighbour within 12″ (v3: and the other
field of view's sources at the BP and RP CCDs, `ofov_xp`); catalogue
values are the means over `use` transits, σ_G the standard error of the transit fluxes.
"""
function photometry(rng, x::Src, srcs, cand, sim, g::Geo, use; ofov_xp = nothing)
    T = length(g.ep)
    F = sim.ccd_g_flux .* (1 .+ 0.002 .* randn(rng, size(sim.ccd_g_flux)))
    ftr = [all(isnan, F[:, t]) ? NaN : max(mean(filter(!isnan, F[:, t])), 1e-6) for t in 1:T]
    gtr = x.G .- 2.5 .* log10.(ftr)
    xp = GTw.XPWindows()
    bpf = fill(fl(x.BP, GTw.ZP_BP), T); rpf = fill(fl(x.RP, GTw.ZP_RP), T)
    for i in cand
        y = srcs[i]; y === x && continue
        ral = y.a .- x.a; rac = y.c .- x.c
        minimum(hypot.(ral, rac)) < 12_000 || continue
        fr = GTw.xp_fraction.(Ref(xp), ral .- sim.win_al, rac .- sim.win_ac)
        bpf .+= fl(y.BP, GTw.ZP_BP) .* fr; rpf .+= fl(y.RP, GTw.ZP_RP) .* fr
    end
    if ofov_xp !== nothing               # v3: other field of view (offsets at the BP and RP CCDs)
        for t in 1:T, y in ofov_xp[t]
            bpf[t] += fl(y.bp, GTw.ZP_BP) * GTw.xp_fraction(xp, y.r_al[1] - sim.win_al[t], y.r_ac[1] - sim.win_ac[t])
            rpf[t] += fl(y.rp, GTw.ZP_RP) * GTw.xp_fraction(xp, y.r_al[2] - sim.win_al[t], y.r_ac[2] - sim.win_ac[t])
        end
    end
    bptr = GTw.ZP_BP .- 2.5 .* log10.(bpf) .+ 0.005 .* randn(rng, T); rptr = GTw.ZP_RP .- 2.5 .* log10.(rpf) .+ 0.005 .* randn(rng, T)
    ok = [use[t] && isfinite(gtr[t]) for t in 1:T]
    any(ok) || (ok = isfinite.(gtr))
    f = 10 .^ (-0.4 .* gtr[ok])
    Gcat = -2.5 * log10(mean(f))
    sG = length(f) > 1 ? 1.0857 * std(f) / mean(f) / sqrt(length(f)) : 0.01
    u = findall(use)
    isempty(u) && (u = collect(1:T))
    BPcat = -2.5 * log10(mean(10 .^ (-0.4 .* bptr[u]))); RPcat = -2.5 * log10(mean(10 .^ (-0.4 .* rptr[u])))
    return (; F, gtr, bptr, rptr, G = Gcat, sigma_G = max(sG, 2e-4), BP = BPcat, RP = RPcat)
end

"""
A catalogue source simulated as a target: GaiaTwin windows with its neighbours, its own detected transits, its own
AGIS realisation (calibration noise; G23H noise terms at its observed G) and photometry. Returns nothing when AGIS
has too few observations.
"""
function target_entry(W::World, rng, srcs, x::Src, cand, det, g::Geo; seed, star_id, cand_id, a0 = 0.0)
    T = length(g.ep)
    tw = twin_windows(W, srcs, x, cand, g; seed, a0)
    sim = tw.sim
    X = sim.ccd_centroid .+ x.a'
    X[:, .!det] .= NaN                                 # only its matched transits
    G0 = x.G - 2.5 * log10(max(mean(filter(isfinite, vec(sim.ccd_g_flux[:, det]))), 1e-6))   # observed G (no floor)
    isfinite(G0) || (G0 = x.G)
    nt = noise_terms(W, G0)
    ag = agis_realise(rng, X, g.A5, G0, nt, g.ep)
    ag === nothing && return nothing, tw
    ph = photometry(rng, x, srcs, cand, sim, g, det; ofov_xp = tw.xp)
    fivep = ag.five_param
    p = [2, 3, 1, 4, 5]                                # AGIS order (ϖ, α*, δ, μα*, μδ) -> catalogue (α*, δ, ϖ, μα*, μδ)
    C = ag.cov[p, p]
    return (; star_id, cand_source_id = cand_id, offset_ra = ag.sol[2], offset_dec = ag.sol[3],
        plx = fivep ? ag.sol[1] : NaN, pmra = fivep ? ag.sol[4] : NaN, pmdec = fivep ? ag.sol[5] : NaN,
        cov = fivep ? vec(C) : vec(C[1:2, 1:2]), excess_noise = ag.epsilon, G = ph.G, sigma_G = ph.sigma_G,
        BP = ph.BP, RP = ph.RP, n_transits = ag.n_transits, uwe = ag.uwe), tw
end

# ------------------------------------------------------------------------------------------------------------------
# The star
# ------------------------------------------------------------------------------------------------------------------
function comps_of(crows)
    [Comp(r.slot, r.sub, Symbol(r.kind == "binary" ? "star" : r.kind), r.mass, r.P_days, r.e, r.inc, r.omega, r.Omega, r.tp_mjd,
          r.cell_i, r.cell_j) for r in crows]
end

teff_colour(bp, rp) = clamp(10^(3.999 - 0.654 * (bp - rp) + 0.709 * (bp - rp)^2 - 0.316 * (bp - rp)^3), 2800.0, 10000.0)

"""
    _nearest_by_G(Gfive) -> f

`f(G)` = `sortperm(abs.(Gfive .- G))[1:min(20, length(Gfive))]` (the 20 nearest in G, ordered by distance, ties by
position: sortperm is stable) in O(log n) per call from one sort of `Gfive`, instead of a sort of all of them per call
(which made the host pass quadratic in the fetched field: hours for a cone of 10⁶ sources).
"""
function _nearest_by_G(Gfive)
    n = length(Gfive)
    ord = sortperm(Gfive)
    Gs = Gfive[ord]
    m = min(20, n)
    return function (G)
        i = searchsortedfirst(Gs, G)
        lo, hi = i - 1, i
        cand = Int[]
        while length(cand) < m
            if lo >= 1 && (hi > n || G - Gs[lo] <= Gs[hi] - G)
                push!(cand, lo); lo -= 1
            else
                push!(cand, hi); hi += 1
            end
        end
        dmax = maximum(abs(Gs[c] - G) for c in cand)
        while lo >= 1 && G - Gs[lo] <= dmax; push!(cand, lo); lo -= 1; end     # every tie at the m-th distance
        while hi <= n && Gs[hi] - G <= dmax; push!(cand, hi); hi += 1; end
        idx = ord[cand]
        sort!(idx; by = j -> (abs(Gfive[j] - G), j))
        return idx[1:m]
    end
end

"""
    field_kinematics(field, host, seed) -> (; o, rank, use, borrowed, plx, pmra, pmdec)

Per row of the star's fetched DR3 cone, scalars only: its rank k by source_id among every fetched row (`o` the order),
whether it is a luminous field source of the model (`use`: a DR3 G, not the host's own row), and its truth parallax
and proper motion: DR3's, or for a DR3 2p source (no parallax) those of a 5p source of the same fetched cone drawn
among the 20 nearest in G (`borrowed`, stream Xoshiro([seed, star_id, 5, k])). The ranks and the donors are those of
the whole fetch whatever part of it `field_sources` builds into sources, so a source's streams and kinematics do not
depend on how far the field pass reaches.
"""
function field_kinematics(field, host, seed)
    n = length(field.source_id)
    o = sortperm(field.source_id)
    five = [k for k in o if isfinite(field.parallax[k]) && isfinite(field.pmra[k]) && isfinite(field.G[k])]
    Gfive = field.G[five]
    near20 = _nearest_by_G(Gfive)
    rank = zeros(Int, n); use = falses(n); borrowed = falses(n)
    plx = fill(NaN, n); pmra = fill(NaN, n); pmdec = fill(NaN, n)
    for (r, k) in enumerate(o)
        rank[k] = r
        G = field.G[k]; isfinite(G) || continue
        field.source_id[k] == host.source_id && continue        # the host's own DR3 row
        use[k] = true
        b = !(isfinite(field.parallax[k]) && isfinite(field.pmra[k]))
        borrowed[k] = b
        p, a, d = field.parallax[k], field.pmra[k], field.pmdec[k]
        if b
            rng = Xoshiro(UInt64[seed, host.star_id, 5, r])
            if isempty(five)
                p, a, d = 0.5, 0.0, 0.0
            else
                nn = near20(G)
                j = five[nn[rand(rng, 1:length(nn))]]
                p, a, d = field.parallax[j], field.pmra[j], field.pmdec[j]
            end
        end
        plx[k], pmra[k], pmdec[k] = p, a, d
    end
    return (; o, rank, use, borrowed, plx, pmra, pmdec)
end

"The largest motion term of `near` (3.6 yr × proper motion + 2.2 × parallax, mas) among the luminous fetched rows (≥ 0)."
field_motion(kin) = max(0.0, maximum((3.6 * hypot(kin.pmra[k], kin.pmdec[k]) + 2.2 * kin.plx[k] for k in eachindex(kin.use)
                                      if kin.use[k] && isfinite(kin.pmra[k] + kin.pmdec[k] + kin.plx[k])); init = 0.0))

"""
    field_within(field, kin, g, centres, r) -> BitVector

The luminous fetched rows whose J2017.5 tangent-plane position (the `E`, `N` a `Src` has at the reference transit)
is within `r` mas of any of `centres` ((E, N) pairs); rows with a non-finite position are kept (as before the pruning).
"""
function field_within(field, kin, g::Geo, centres, r)
    k0 = argmin(abs.(g.tyr .- T_REF_YR)); dt = g.tyr[k0] - 2016.0
    keep = falses(length(field.source_id))
    for k in eachindex(keep)
        kin.use[k] || continue
        E0, N0 = gnomonic(field.ra[k], field.dec[k], g.ra0, g.dec0)
        E = E0 + kin.pmra[k] * dt; N = N0 + kin.pmdec[k] * dt
        keep[k] = !isfinite(E + N) || any(c -> hypot(E - c[1], N - c[2]) < r, centres)
    end
    return keep
end

"""
Field sources of the cone as `Src`s (the rows `keep`, all luminous rows when `nothing`), in source_id order: DR3
positions (J2016.0), parallaxes and proper motions as truth, a 2p source's borrowed from `field_kinematics`. Sources
without a DR3 G are not luminous in the model and are left out, as is the host's own DR3 row. Index k (the image seed
and the streams): the source's rank by source_id in the star's fetched cone.
"""
function field_sources(field, host, g::Geo, kin; keep = nothing)
    out = Src[]
    for k in kin.o
        kin.use[k] || continue
        keep === nothing || keep[k] || continue
        G = field.G[k]; rank = kin.rank[k]; borrowed = kin.borrowed[k]
        plx, pmra, pmdec = kin.plx[k], kin.pmra[k], kin.pmdec[k]
        E0, N0 = gnomonic(field.ra[k], field.dec[k], g.ra0, g.dec0)
        E = E0 .+ pmra .* (g.tyr .- 2016.0); N = N0 .+ pmdec .* (g.tyr .- 2016.0)
        a, c = alc(E, N, plx, g)
        BP = isfinite(field.BP[k]) ? field.BP[k] : G + 0.5; RP = isfinite(field.RP[k]) ? field.RP[k] : G - 0.5
        push!(out, Src("f$(field.source_id[k])", :field, G, BP, RP, GT.grvs_from_gaia(G, RP), teff_colour(BP, RP), 4.5,
                       a, c, zeros(length(a)), E, N, plx, pmra, pmdec, Int64(field.source_id[k]),
                       Int64(1_000_000_000) + Int64(host.star_id) * 1_000_000 + rank, borrowed,
                       borrowed ? Inf : field.parallax_error[k]))
    end
    return out
end

"`comoving` of fetched row k (its truth kinematics from `field_kinematics`), without building the source."
comoving_row(field, kin, k, hc) = !kin.borrowed[k] &&
    abs(kin.plx[k] - hc.plx) < 3 * hypot(field.parallax_error[k], hc.sig) + 0.05 * hc.plx &&
    hypot(kin.pmra[k] - hc.pmra, kin.pmdec[k] - hc.pmdec) / max(hc.plx, 1e-3) * KMS_AUYR < 20

"""
Co-moving with the host's simulated catalogue solution (parallax within 3σ (both errors) + 5 %, tangential velocity
difference below 20 km/s): real bound companions of the real host, removed because every companion of the test set
is simulated. Judged on observables only (v1 used the true DR3 host).
"""
function comoving(f::Src, hc)
    f.borrowed && return false
    abs(f.plx - hc.plx) < 3 * hypot(f.sig_plx, hc.sig) + 0.05 * hc.plx &&
        hypot(f.pmra - hc.pmra, f.pmdec - hc.pmdec) / max(hc.plx, 1e-3) * KMS_AUYR < 20
end

"""
    star_cone(W, host, crows, scan, field; seed) -> NamedTuple

Steps 1-5 of a star (see `simulate_star`): the host pass (with the co-moving removal), the catalogue entries within
the 10″ floor (and every resolved companion), and the cone radius `R` sized on their interim (`ic1`).
"""
function star_cone(W::World, host, crows, scan, field; seed::Integer)
    t0 = time()
    o = sortperm(scan.epoch)
    ep = Float64.(scan.epoch[o]); ψ = Float64.(scan.scan_pos_angle[o]); fal = Float64.(scan.parallax_factor_al[o])
    fov = Int.(scan.fov[o]) .+ 1
    T = length(ep)
    tyr = 2000.0 .+ (ep .- 51544.5) ./ 365.25
    sψ, cψ = sin.(ψ), cos.(ψ)
    plx = host.plx
    ra0 = deg2rad(host.ra) + deg2rad(host.pmra / 3.6e6 / cosd(host.dec) * (T_REF_YR - 2016.0))
    dec0 = deg2rad(host.dec) + deg2rad(host.pmdec / 3.6e6 * (T_REF_YR - 2016.0))
    fE, fN = parallax_factors_EN(ra0, dec0, ep)
    fac = fE .* cψ .- fN .* sψ                          # AC parallax factor (GaiaTwin AC convention)
    g = Geo(ep, ψ, sψ, cψ, fal, fac, fov, tyr, GTw.Transits(ep .+ 2400000.5, ψ, fal), design5(ep, ψ, fal), ra0, dec0, nothing)
    v3 = W.v3 !== nothing && hasproperty(scan, :t_gaia)
    (W.v3 !== nothing) == v3 || error("star $(host.star_id): TESTSET_V3_DIR and the scan law disagree (v3 needs scanlaw_v3.arrow)")
    # --- 1. bodies about the barycentre and the barycentre's track
    comps = comps_of(crows)
    isparent(c) = c.sub == 0 && count(x -> x.slot == c.slot, comps) > 1
    bodies = [c for c in comps if !isparent(c)]
    pos = Dict{Symbol,Tuple{Vector{Float64},Vector{Float64},Vector{Float64}}}()
    if isempty(comps)
        pos[:A] = (zeros(T), zeros(T), zeros(T))
    else
        S = build_system((; M = host.mass), comps, plx)
        traj = PO.orbitsolve(S, ep)
        bc = PO.barycentre(S)
        for nm in vcat(:A, [body_name(c) for c in bodies])
            pos[nm] = ([PO.raoff(traj[k], nm, bc) for k in 1:T], [PO.decoff(traj[k], nm, bc) for k in 1:T],
                       [PO.radvel(traj[k], nm, bc) / 1000 for k in 1:T])
        end
    end
    rv = isfinite(host.rv_sys) ? host.rv_sys : 0.0
    ξ, η = space_track(ra0, dec0, plx, host.pmra, host.pmdec, rv, ra0, dec0, tyr)
    Gh = apparent(host.MG, plx, host.A0, K_EXT.G)
    BPh = apparent(host.MBP, plx, host.A0, K_EXT.BP); RPh = apparent(host.MRP, plx, host.A0, K_EXT.RP)
    Eh = ξ .+ pos[:A][1]; Nh = η .+ pos[:A][2]
    ah, ch = alc(Eh, Nh, plx, g)
    hsrc = Src("A", :host, Gh, BPh, RPh, GT.grvs_from_gaia(Gh, RPh), tsed(host.Teff), gsed(host.logg), ah, ch,
               pos[:A][3] .+ rv, Eh, Nh, plx, host.pmra, host.pmdec, Int64(host.source_id), Int64(host.star_id), false, NaN)
    # luminous companions (v1 order: their index k keys GaiaTwin's image seed 100 star_id + k)
    csrc = Src[]; cidx = Int[]
    for (c, r) in zip(comps, crows)
        isparent(c) && continue
        r.luminous || continue
        nm = body_name(c)
        E = ξ .+ pos[nm][1]; N = η .+ pos[nm][2]
        a, cc = alc(E, N, plx, g)
        push!(csrc, Src(String(nm), :companion, apparent(r.MG, plx, host.A0, K_EXT.G), apparent(r.MBP, plx, host.A0, K_EXT.BP),
                        apparent(r.MRP, plx, host.A0, K_EXT.RP), apparent(r.MRVS, plx, host.A0, 0.55), r.Teff, r.logg,
                        a, cc, pos[nm][3] .+ rv, E, N, plx, host.pmra, host.pmdec, Int64(-1), Int64(host.star_id * 100 + length(csrc) + 1), false, NaN))
    end
    # --- the field pass in two reaches (memory: a fetched cone can hold millions of sources, of which the host pass
    # needs those within ~2′ and the catalogue those within R + 30″). Ranks, donors and the co-moving count are the
    # whole fetch's (`field_kinematics`, scalars); `Src`s are built for the rows within the reach of each step, which
    # covers every neighbour search (`near`: r + the motion of both sources) the step makes, so the results are those
    # of the whole fetch. Reach 1 (host pass, co-moving test, the entries within the 10″ floor and the resolved
    # companions): about the host and every luminous companion, the host's RVS strip and its sources' 30″ neighbours,
    # 80″ of co-moving test, with the host's motion and three times the fastest source's. Reach 2 (the rest of the cone):
    # R + 30″ + twice the fastest source's motion about the host.
    kin = field_kinematics(field, host, seed)
    k0 = argmin(abs.(tyr .- T_REF_YR))
    Mmot = field_motion(kin)
    reach1 = max(RVS_AL_REACH + 10_000.0, 80_000.0, CONE.min_radius_arcsec * 1000) + OBS_RADIUS +
             3.6 * hypot(host.pmra, host.pmdec) + 2.2 * plx + 3 * Mmot + 1000.0
    centres = vcat([(Eh[k0], Nh[k0])], [(x.E[k0], x.N[k0]) for x in csrc])
    keep1 = field_within(field, kin, g, centres, reach1)
    fsrc_all = field_sources(field, host, g, kin; keep = keep1)
    # v3: the star's universe (other-FoV sources about every reach-1 target's other-FoV transits); reach 2 extends it
    g0 = g
    if v3
        g = Geo(g0, v3_universe(W, g0, vcat(csrc, fsrc_all, [hsrc]), Float64.(scan.t_gaia[o]), Int.(scan.pid[o]), seed))
    end
    # --- host pass, repeated without the co-moving field sources judged on its own solution (step 5)
    removed = Set{Int64}()
    local hp, hc
    for iter in 1:4
        fsrc = [f for f in fsrc_all if !(f.source_id in removed)]
        hp = host_pass(W, host, hsrc, csrc, fsrc, g, pos, seed)
        hc = (; plx = hp.ag.sol[1], sig = sqrt(hp.ag.cov[1, 1]), pmra = hp.ag.sol[4], pmdec = hp.ag.sol[5])
        newrem = Set(f.source_id for f in fsrc_all if comoving(f, hc))
        # only co-moving sources that can touch the host pass (windows, detections, RVS strip) force a repeat
        touch = Set(f.source_id for f in fsrc_all if hypot(f.E[k0] - Eh[k0], f.N[k0] - Nh[k0]) < 80_000)
        if intersect(newrem, touch) == intersect(removed, touch)
            removed = newrem
            break
        end
        removed = newrem
        iter == 4 && @warn "star $(host.star_id): co-moving set did not settle"
    end
    # co-moving sources of the whole fetch (truth bookkeeping), on the final solution as `removed`
    n_comoving = length(Set(field.source_id[k] for k in eachindex(kin.use) if kin.use[k] && comoving_row(field, kin, k, hc)))
    fsrc = [f for f in fsrc_all if !(f.source_id in removed)]
    t_host = time() - t0
    # --- 7. catalogue: resolved companions and the field sources of the cone, as targets
    srcs = vcat(csrc, fsrc, [hsrc])
    ρref(i) = hypot(srcs[i].E[k0] - Eh[k0], srcs[i].N[k0] - Nh[k0])
    S1 = catalogue_state(srcs, g)
    catalogue!(S, idx) = @threads :dynamic for i in idx
        srcs = S.srcs; cands = S.cands; ctruth = S.ctruth; fout = S.fout; nimg = S.nimg
        x = srcs[i]
        cand = near(S.G, srcs, x, OBS_RADIUS; self = i)
        if x.kind === :companion
            ci = i
            det = hp.cdet[ci]
            hp.cres[ci] || continue
            rng = Xoshiro(UInt64[seed, host.star_id, 8, ci])
            ent, tw = target_entry(W, rng, srcs, x, cand, det, g; seed = x.seed, star_id = host.star_id,
                                   cand_id = Int64(-(host.star_id * 100 + ci)), a0 = host.A0)
            ent === nothing && continue
            nimg[i] = length(tw.others) + (tw.sec > 0)
            cands[i] = ent
            ctruth[i] = (; star_id = host.star_id, cand_source_id = ent.cand_source_id, origin = "companion", body = x.name,
                         true_rho_mas = hypot(x.E[k0] - Eh[k0], x.N[k0] - Nh[k0]), true_plx = x.plx, true_pmra = NaN,
                         true_pmdec = NaN, borrowed = false)
        else
            pd, _ = detect_probs(W, srcs, x, cand, hsrc, g, hp.sim.p_mp, x.seed in hp.img_seeds)
            u = rand(Xoshiro(UInt64[seed, host.star_id, 6, x.seed % 1_000_000]), T)
            det = u .< pd
            nd = count(det)
            ent = nothing
            if nd >= N_MIN
                rng = Xoshiro(UInt64[seed, host.star_id, 7, x.seed % 1_000_000])
                ent, tw = target_entry(W, rng, srcs, x, cand, det, g; seed = x.seed, star_id = host.star_id, cand_id = x.source_id)
                nimg[i] = length(tw.others) + (tw.sec > 0)
            end
            cands[i] = ent
            ent === nothing || (ctruth[i] = (; star_id = host.star_id, cand_source_id = x.source_id, origin = "field", body = "",
                true_rho_mas = hypot(x.E[k0] - Eh[k0], x.N[k0] - Nh[k0]), true_plx = x.plx, true_pmra = x.pmra, true_pmdec = x.pmdec,
                borrowed = x.borrowed))
            fout[i] = (; star_id = host.star_id, source_id = x.source_id, G = x.G, rho_mas = hypot(x.E[k0] - Eh[k0], x.N[k0] - Nh[k0]),
                       borrowed = x.borrowed, n_det = nd, in_catalogue = ent !== nothing,
                       five_param = ent === nothing ? false : isfinite(ent.plx), n_img = nimg[i])
        end
    end
    # --- 5. the cone: the entries within the 10″ floor first (every resolved companion too), the parallax interim with
    # their pull removed sizes the radius (CONE), then the rest of the cone
    Rmin = CONE.min_radius_arcsec * 1000
    near_i = [i for i in 1:length(srcs) - 1 if srcs[i].kind === :companion || ρref(i) <= Rmin]
    catalogue!(S1, near_i)
    st = _startab(hp.star)
    nl_ = [c for c in S1.cands[near_i] if c !== nothing]
    ic1 = testset_interim(st, 1, _cattab(nl_), eachindex(nl_), Rmin, W.table)
    R = cone_of(ic1.interim).cone_radius_mas
    # reach 2: the sources of the rest of the cone and their neighbours (rebuilt from the fetch when reach 1 does not
    # cover it; the entries of reach 1 carried over by their key, `seed`)
    reach2 = R + OBS_RADIUS + 2 * Mmot + 1000.0
    S = S1; near2 = near_i
    if reach2 > reach1
        keep2 = keep1 .| field_within(field, kin, g, [(Eh[k0], Nh[k0])], reach2)
        f2 = [f for f in field_sources(field, host, g, kin; keep = keep2) if !comoving(f, hc)]
        all(f -> !(f.source_id in removed) || comoving(f, hc), fsrc_all) || error("star $(host.star_id): co-moving sets differ")
        if v3      # the universe about the reach-2 targets (per-cell synthetic sky: the reach-1 targets' cells unchanged)
            g = Geo(g0, v3_universe(W, g0, vcat(csrc, f2, [hsrc]), Float64.(scan.t_gaia[o]), Int.(scan.pid[o]), seed))
        end
        S = catalogue_state(vcat(csrc, f2, [hsrc]), g)
        j_of = Dict(x.seed => j for (j, x) in enumerate(S.srcs))
        near2 = [j_of[srcs[i].seed] for i in near_i]
        for (i, j) in zip(near_i, near2)
            S.cands[j] = S1.cands[i]; S.ctruth[j] = S1.ctruth[i]; S.fout[j] = S1.fout[i]; S.nimg[j] = S1.nimg[i]
        end
        S1 = nothing; srcs = nothing; fsrc_all = nothing; fsrc = nothing
    end
    ρ2(i) = hypot(S.srcs[i].E[k0] - Eh[k0], S.srcs[i].N[k0] - Nh[k0])
    return (; t0, comps, isparent, csrc, hsrc, Gh, Eh, Nh, hp, removed, n_comoving, t_host, srcs = S.srcs, k0, ρref = ρ2,
            cands = S.cands, ctruth = S.ctruth, fout = S.fout, S, catalogue!, Rmin, near_i = near2, st, ic1, R, g,
            reach = (; reach1, reach2, n1 = count(keep1), n_fetched = length(field.source_id)))
end

"The sources of a catalogue step (host last) with their neighbour grid and the per-source outputs of `catalogue!`."
function catalogue_state(srcs, g::Geo)
    n = length(srcs)
    return (; srcs, G = build_grid(srcs, g), cands = Vector{Any}(nothing, n), ctruth = Vector{Any}(nothing, n),
            fout = Vector{Any}(nothing, n), nimg = zeros(Int, n))
end

"""
    simulate_star(W, host, crows, scan, field; seed) -> (; star, cands, cand_truth, comp_out, field_out, timing)

`host` a row of truth_hosts (with the G23H noise terms where known), `crows` its truth_companions rows, `scan` its
transits, `field` its DR3 cone (vectors): [`star_cone`](@ref), then the rest of the cone's catalogue and the stored
interim.
"""
function simulate_star(W::World, host, crows, scan, field; seed::Integer)
    (; t0, comps, isparent, csrc, hsrc, Gh, Eh, Nh, hp, removed, n_comoving, t_host, srcs, k0, ρref, cands, ctruth, fout,
       S, catalogue!, Rmin, near_i, st, R) = star_cone(W, host, crows, scan, field; seed)
    rest_i = [i for i in 1:length(srcs) - 1 if srcs[i].kind !== :companion && Rmin < ρref(i) <= R]
    catalogue!(S, rest_i)
    todo = vcat(near_i, rest_i)
    cl = [c for c in cands if c !== nothing]; tl = [c for c in ctruth if c !== nothing]; fl_ = [c for c in fout if c !== nothing]
    # companion outcomes (luminous and dark)
    comp_out = NamedTuple[]
    for (ci, x) in enumerate(csrc)
        push!(comp_out, (; star_id = host.star_id, body = x.name, G = x.G, dG = x.G - Gh,
            rho_ref_mas = hypot(x.E[k0] - Eh[k0], x.N[k0] - Nh[k0]), n_det = count(hp.cdet[ci]), p_det_mean = mean(hp.cpd[ci]),
            resolved = hp.cres[ci], in_image = ci in hp.img_cidx, catalogue_5p = cands[ci] === nothing ? false : isfinite(cands[ci].plx)))
    end
    for (c, r) in zip(comps, crows)
        isparent(c) && continue
        r.luminous && continue
        push!(comp_out, (; star_id = host.star_id, body = String(body_name(c)), G = Inf, dG = Inf, rho_ref_mas = NaN, n_det = 0,
            p_det_mean = 0.0, resolved = false, in_image = false, catalogue_5p = false))
    end
    # the stored interim: the loader's own on the star's products (the whole cone's catalogue), which R must cover
    ic = testset_interim(st, 1, _cattab(cl), eachindex(cl), R, W.table)
    cf = cone_of(ic.interim)
    cf.rho_max_mas <= R || error("star $(host.star_id): the cone ($(R / 1000)″) sized on the interim of the neighbours " *
        "within 10″ does not cover the whole cone's interim $(ic.interim) (ρ_max $(cf.rho_max_mas / 1000)″)")
    star = merge(hp.star, (; plx_5p = ic.fit.plx, plx_err_5p = ic.fit.plx_err, chi2red_5p = ic.fit.chi2red,
        plx_interim = ic.interim[1], plx_interim_sigma = ic.interim[2], rho_max_mas = cf.rho_max_mas, cone_radius_mas = R,
        n_cat = length(cl), t_host_s = t_host, t_total_s = time() - t0))
    htruth = merge(hp.htruth, (; n_field_comoving_removed = n_comoving, n_field_in_cone = count(i -> srcs[i].kind === :field, todo),
                               n_field_borrowed = count(i -> srcs[i].kind === :field && srcs[i].borrowed, todo)))
    return (; star, cands = cl, cand_truth = tl, comp_out, field_out = fl_, htruth, timing = (; host = t_host, total = time() - t0))
end


"""
The host: its GaiaTwin windows with every luminous neighbour, detections of every companion (and the field sources
near it, for the per-transit det flag), AGIS, flags, photometry and RVS (the cone radius is simulate_star's).
"""
function host_pass(W::World, host, hsrc::Src, csrc, fsrc, g::Geo, pos, seed)
    T = length(g.ep)
    rng = Xoshiro(UInt64[seed, host.star_id, 2])
    srcs = vcat(csrc, fsrc, [hsrc])
    nc = length(csrc)
    G = build_grid(srcs, g)
    near_h = near(G, srcs, hsrc, RVS_AL_REACH + 10_000; self = length(srcs))
    t0 = time()
    tw = twin_windows(W, srcs, hsrc, near_h, g; seed = host.star_id, a0 = host.A0)
    sim = tw.sim
    t_img = time() - t0
    img = vcat(tw.sec > 0 ? [tw.sec] : Int[], tw.others)
    img_cidx = Set(i for i in img if i <= nc)                     # companion indices (stable)
    img_seeds = Set(srcs[i].seed for i in img)                    # image membership of field sources, by key
    # --- 3. detections: companions first, on the main stream in v1's order; field sources on their own streams
    cdet = BitVector[]; cpd = Vector{Float64}[]; cres = Bool[]; cwin = BitVector[]
    det_any = falses(T)
    for (ci, x) in enumerate(csrc)
        cand = near(G, srcs, x, OBS_RADIUS; self = ci)
        pd, pw = detect_probs(W, srcs, x, cand, hsrc, g, sim.p_mp, ci in img_cidx)
        u = rand(rng, T)                               # v1's draws; own window where u < P(own window) ≤ P(detected)
        d = u .< pd
        push!(cdet, d); push!(cpd, pd); push!(cres, count(d) >= N_MIN); push!(cwin, u .< pw)
        det_any .|= d .& (hypot.(x.a .- hsrc.a, x.c .- hsrc.c) .< DET_RADIUS)
    end
    # field sources in the host's RVS strip or near it: detections (own stream, the same draws as their catalogue pass)
    fdet = Dict{Int,Tuple{BitVector,BitVector,Bool}}()
    for i in near_h
        i > nc || continue
        x = srcs[i]
        cand = near(G, srcs, x, OBS_RADIUS; self = i)
        pd, pw = detect_probs(W, srcs, x, cand, hsrc, g, sim.p_mp, x.seed in img_seeds)
        u = rand(Xoshiro(UInt64[seed, host.star_id, 6, x.seed % 1_000_000]), T)
        d = u .< pd
        fdet[i] = (d, u .< pw, count(d) >= N_MIN)
        det_any .|= d .& (hypot.(x.a .- hsrc.a, x.c .- hsrc.c) .< DET_RADIUS)
    end
    det_flag = det_any .| (rand(rng, T) .< DET_P0)
    # --- 4. AGIS
    # a faint host's own windows: a transit is windowed only if the host passes the on-board (VPU) threshold at the
    # G of the light in its window (det2; independent draws, own stream); only windowed transits are in its epoch data
    gwin = [all(isnan, sim.ccd_g_flux[:, t]) ? hsrc.G : hsrc.G - 2.5 * log10(max(mean(filter(isfinite, sim.ccd_g_flux[:, t])), 1e-6)) for t in 1:T]
    hwin = rand(Xoshiro(UInt64[seed, host.star_id, 9]), T) .< onboard_det.(Ref(W), gwin)
    X = sim.ccd_centroid .+ hsrc.a'
    X[:, .!hwin] .= NaN
    G0 = hsrc.G - 2.5 * log10(max(mean(filter(isfinite, vec(sim.ccd_g_flux))), 1e-6))     # observed G (IPD flux)
    nt = noise_terms(W, G0)
    if hasproperty(host, :sig_AL) && isfinite(host.sig_AL)
        nt = (; sal = host.sig_AL, satt = host.sig_att, scal = host.sig_cal)
    end
    ag = agis_realise(rng, X, g.A5, G0, nt, g.ep)
    ag === nothing && error("star $(host.star_id): host AGIS failed (finite CCD centroids $(count(isfinite, X)) of $(length(X)); ",
                            "secondary $(tw.sec > 0 ? (srcs[tw.sec].name, srcs[tw.sec].G - hsrc.G) : "none"), $(length(tw.others)) others)")
    K = size(X, 1)
    nused = vec(sum(ag.used; dims = 1))
    y = [nused[t] > 0 ? sum(ag.x[k, t] for k in 1:K if ag.used[k, t]) / nused[t] : 0.0 for t in 1:T]
    σt = [nused[t] > 0 ? sqrt((nt.sal^2 + nt.satt^2) / nused[t] + nt.scal^2) : sqrt(nt.sal^2 + nt.satt^2 + nt.scal^2) for t in 1:T]
    loss = Int8.(nused .== 0)
    nmp = round.(Int, sim.p_mp .* K)
    # DR4 `multipeak`: the transit has more than one source in its CCD windows, i.e. at least one AF window with a
    # second peak (transit_proc_flags IPD strategy 1-3, ccd_proc_flags bit 14); −1 where no window has an IPD result
    ipd = Int8[all(isnan, sim.ccd_centroid[:, t]) ? -1 : nmp[t] > 0 ? 1 : 0 for t in 1:T]
    # --- photometry
    ph = photometry(rng, hsrc, srcs, near_h, sim, g, hwin; ofov_xp = tw.xp)
    # --- 6. RVS
    grvs_obs = GT.grvs_from_gaia(ph.G, ph.RP)
    ofov = (g.v3 === nothing || !(isfinite(grvs_obs) && grvs_obs <= RV_GRVS_MAX)) ? nothing :
        GTw.strip_scene(W.v3.sl, g.v3.uni, src_target(hsrc, g), g.v3.geom; columns = GTw.RVS_COLUMNS,
                        reach = (RVS_AL_REACH, W.inst.ac_halfwidth + RVS_AC_REACH), G_max = OFOV_G_RVS + 1,
                        exclude = (hsrc.source_id,))
    rvs = simulate_rvs(W, rng, host, hsrc, srcs, near_h, nc, cres, cwin, cdet, fdet, sim, g, grvs_obs; ofov)
    w = findall(hwin)                                  # the transits in the host's epoch data
    wc = vec([k + K * (t - 1) for k in 1:K, t in w])   # their CCD entries (transit-major)
    star = (; star_id = host.star_id, source_id = host.source_id, ra0 = rad2deg(g.ra0), dec0 = rad2deg(g.dec0),
        G = ph.G, BP = ph.BP, RP = ph.RP, grvs = grvs_obs, n_transits = length(w), n_transits_scanlaw = T,
        plx_cat = ag.sol[1], ra_off_cat = ag.sol[2], dec_off_cat = ag.sol[3], pmra_cat = ag.sol[4], pmdec_cat = ag.sol[5],
        cov_cat = vec(ag.cov), excess_noise = ag.epsilon, chi2_al = ag.chi2, n_good_obs = ag.n_good, n_obs = ag.n_obs,
        uwe = ag.uwe, sigma5d = ag.sigma5d, five_param = ag.five_param, visibility_periods = ag.vis_periods,
        sig_al = nt.sal, sig_att = nt.satt, sig_cal = nt.scal,
        # the interim and the cone: set in simulate_star (step 5, after the near catalogue entries)
        plx_5p = NaN, plx_err_5p = NaN, chi2red_5p = NaN, plx_interim = NaN,
        plx_interim_sigma = NaN, rho_max_mas = NaN, cone_radius_mas = NaN,
        epoch = g.ep[w], scan_pos_angle = g.ψ[w], parallax_factor_al = g.fal[w], fov = Int8.(g.fov[w]), centroid_pos_al = y[w],
        centroid_pos_error_al = σt[w], loss = loss[w], ipd = ipd[w], n_ccd_multipeak = Int8.(nmp[w]), det = Int8.(det_flag[w]),
        n_ccd_used = Int8.(nused[w]), win_al = sim.win_al[w], win_ac = sim.win_ac[w], g_transit = ph.gtr[w], bp_transit = ph.bptr[w],
        rp_transit = ph.rptr[w], ccd_centroid_al = vec(ag.x)[wc], ccd_used = vec(ag.used)[wc], ccd_g = vec(ph.F)[wc], n_ccd = K,
        rvs.cols..., t_image_s = t_img)
    htruth = (; star_id = host.star_id, G_true = hsrc.G, n_transits_unwindowed = T - length(w), grvs_true = rvs.grvs_true, n_img_neighbours = length(img),
              img_names = join([srcs[i].name for i in img], ";"), img_secondary = tw.sec > 0 ? srcs[tw.sec].name : "",
              rvs_names = rvs.names)
    if g.v3 !== nothing
        c3, t3 = v3_columns(tw.ws, sim, w, wc, g)
        star = merge(star, c3); htruth = merge(htruth, t3)
    end
    return (; star, htruth, sim, ag, cdet, cpd, cres, img_cidx, img_seeds)
end

"""
v3 product columns of the host (DR4-like) and its truth bookkeeping. Per transit: the time at Gaia of the AF7
crossing (`t_gaia`, scan-law days: TCB at Gaia − JD 2455197.5), the CCD row and across-scan field angle (`zeta`, rad;
DR4's transit_id carries the row and AF1 AC pixel), the number of other-FoV sources with their own on-board window
whose AF1 position lies within 20 AC pixels and 20 ms of the host's (`n_ofov_det`, DR4: onboard_detection records
differing in the FoV bit); per CCD the acquisition flags (`ccd_acq_flags`: 0x80 window missing, 0x10 samples
eliminated, 0x04 gated by another star); and those detections (`ofov_transit` index into the transit arrays,
`ofov_G`, `ofov_al`, `ofov_ac` at AF1, mas). Truth: every other-FoV source within reach (`ofov_ids`, per transit
`n_ofov_light`), the per-CCD attitude residual (`ccd_attitude`, mas) and the gating star (`gate_ids`).
"""
function v3_columns(ws, sim, w, wc, g::Geo)
    geo = ws.geom
    nd = zeros(Int16, length(w)); ot = Int16[]; oG = Float64[]; oal = Float64[]; oac = Float64[]
    for (j, t) in enumerate(w), s in ws.sources[t]
        s.window || continue
        (abs(s.r_ac[1]) < 20 * GTw.PIX_AC && abs(s.r_al[1]) < 0.020 * 60_000) || continue
        nd[j] += 1; push!(ot, j); push!(oG, s.G); push!(oal, s.r_al[1]); push!(oac, s.r_ac[1])
    end
    cols = (; t_gaia = [geo[t].t0 for t in w], ccd_row = Int8[geo[t].row for t in w], zeta = [geo[t].zeta for t in w],
            n_ofov_det = nd, ccd_acq_flags = vec(sim.ccd_acq_flags)[wc], ofov_transit = ot, ofov_G = oG, ofov_al = oal, ofov_ac = oac)
    truth = (; n_ofov_light = Int16[length(ws.sources[t]) for t in w],
             ofov_ids = join(unique([string(s.id) for t in w for s in ws.sources[t]]), ";"),
             ccd_attitude = vec(sim.ccd_attitude)[wc], gate_ids = vec(ws.gate_ids)[wc],
             n_universe_real = g.v3.n_real, n_universe_synthetic = g.v3.n_syn)
    return cols, truth
end

# ------------------------------------------------------------------------------------------------------------------
# RVS
# ------------------------------------------------------------------------------------------------------------------
"Total per-transit RV scatter at G_RVS (km/s): validation/scene.jl's DR3-like 0.55 exp(0.77 (G_RVS − 9)), ≥ 0.55."
rv_sigma_total(g) = 0.55 * exp(0.77 * max(g - 9.0, 0.0))
const MJD_2015_06 = 57174.0                # RVS faint limit varies with straylight from June 2015 (Cropper+2018)

"AC light profile of the RVS window for a transit (cached per field of view and wavefront time term)."
function rvs_ac(W::World, fov, jd)
    tw = GTw.time_wfe(W.m.optics, jd)
    key = (fov, tw)
    lock(W.lk) do
        get!(() -> GTw.rvs_ac_cum(W.m.optics; fov, extra = tw), W.rvs_ac, key)
    end
end

"Composite pixel spectrum: component spectra Doppler-shifted (orbit + window coupling), each cut by the RVS filter
(845-872 nm in its own rest frame: a neighbour displaced along scan is dispersed onto other pixels)."
function rvs_composite(lib, inst, specs, v, w)
    lnλ = GTw.pixel_grid(inst)
    npx = length(lnλ)
    obs = zeros(npx)
    for i in eachindex(specs)
        w[i] > 0 || continue
        s = GTw.sample_shifted(lib, specs[i], v[i], lnλ)
        sh = log1p(v[i] / GTw.C_KMS)
        for k in 1:npx
            λr = exp(lnλ[k] - sh)
            (8450.0 <= λr <= 8720.0) || (s[k] = 0.0)
        end
        obs .+= (w[i] / npx) .* s
    end
    return obs
end

"Noisy CCF RV of a composite and its photon-noise σ (GaiaTwin rvs_epochs, one transit)."
function rvs_ccf(lib, inst, obs0, tm, rng)
    npx = length(obs0)
    obs = obs0 .+ sqrt.(max.(obs0, 0.0) .+ inst.ron^2) .* randn(rng, npx)
    r = GTw.ccf_rv(obs, tm, inst)
    q = 0.0
    for k in 2:npx-1
        dF = (obs0[k+1] - obs0[k-1]) / (2inst.dv_pix)
        q += dF^2 / (max(obs0[k], 0.0) + inst.ron^2)
    end
    return r, 1 / sqrt(max(q, 1e-30)), obs
end

"""
RVS epochs of the host. Components: the host and every luminous source whose light reaches its RVS window (AC within
the window ± RVS_AC_REACH, AL within RVS_AL_REACH). Per transit: missing at random (p_mar 0.546); then each neighbour's
fate: with its own RVS window (on-board window and G_RVS below the faint limit) overlapping AC, deblended (light
removed) or, closer than 3 px AC, deblending failed (transit lost); without a window, a catalogue source brighter
than G_RVS + 3 in the 2500 × 20 px area removes the spectrum (bright contamination), anything else stays blended.
The other-FoV deblending rate (iso_rate 0.105, GaiaTwin rvs_transit_fates) labels transits `rv_deblended`.
"""
function simulate_rvs(W::World, rng, host, hsrc::Src, srcs, near_h, nc, cres, cwin, cdet, fdet, sim, g::Geo, grvs_obs;
                      ofov = nothing)
    T = length(g.ep)
    empty = (; epoch = Float64[], fate = String[], v1 = Float64[], v2 = Float64[], s1 = Float64[], s2 = Float64[],
             scan_s = Float64[], scan_c = Float64[], win_ac = Float64[], rv = Float64[], rv_err = Float64[], rv_epoch = Float64[])
    inst = W.inst; lib = W.lib; h = inst.ac_halfwidth
    comps = Int[]
    for i in near_h
        y = srcs[i]
        ral = y.a .- hsrc.a; rac = y.c .- hsrc.c
        any(t -> abs(ral[t]) < RVS_AL_REACH && abs(rac[t] - sim.win_ac[t]) < h + RVS_AC_REACH, 1:T) && push!(comps, i)
    end
    # the true system G_RVS in the window (truth bookkeeping): host + unresolved companions within 2.5″
    gt = -2.5 * log10(10^(-0.4 * hsrc.RVS) + sum((10^(-0.4 * srcs[i].RVS) for i in comps if i <= nc && !cres[i] &&
                      median(hypot.(srcs[i].a .- hsrc.a, srcs[i].c .- hsrc.c)) < 2500); init = 0.0))
    names = join([srcs[i].name for i in comps], ";")
    (isfinite(grvs_obs) && grvs_obs <= RV_GRVS_MAX) ||
        return (; grvs_true = gt, names, cols = (; (Symbol("rvs_", k) => v for (k, v) in pairs(empty))...))
    known(i) = i <= nc ? cres[i] : (haskey(fdet, i) && fdet[i][3])
    windowed(i, t) = i <= nc ? cwin[i][t] : (haskey(fdet, i) && fdet[i][2][t])
    # the AGIS reference track: the smooth 5p fit to the host's centroid track (window-centre / wavelength coupling)
    hal = hsrc.a
    track = hal .+ sim.centroid
    ok = .!isnan.(track)
    cref = g.A5 * (g.A5[ok, :] \ track[ok])
    σtot = rv_sigma_total(grvs_obs)
    clampT(t) = clamp(tsed(t), lib.teffs[1], lib.teffs[end]); clampg(x) = clamp(gsed(x), lib.loggs[1], lib.loggs[end])
    spec0 = GTw.library_spectrum(lib, clampT(hsrc.teff), clampg(hsrc.logg))
    tm = GTw.sample_shifted(lib, spec0, 0.0, GTw.pixel_grid(inst))
    specs = vcat([spec0], [GTw.library_spectrum(lib, clampT(srcs[i].teff), clampg(srcs[i].logg)) for i in comps])
    vf = [srcs[i].kind === :field ? (isfinite(host.rv_sys) ? host.rv_sys : 0.0) + 30 * randn(rng) : NaN for i in comps]
    out = (; epoch = Float64[], fate = String[], v1 = Float64[], v2 = Float64[], s1 = Float64[], s2 = Float64[],
           scan_s = Float64[], scan_c = Float64[], win_ac = Float64[], rv = Float64[], rv_err = Float64[], rv_epoch = Float64[])
    for t in 1:T
        rand(rng) < 0.546 && continue                                   # missing at random (no RVS epoch)
        lim = g.ep[t] < MJD_2015_06 ? 16.2 : 15.3 + 0.9 * rand(rng)      # on-board RVS faint limit this transit
        yc = sim.win_ac[t]
        cum = rvs_ac(W, g.fov[t], g.ep[t] + 2400000.5)
        N0 = inst.t_exp * 10^(-0.4 * (hsrc.RVS - GTw.ZP_GRVS))
        w = zeros(length(comps) + 1); v = zeros(length(comps) + 1)
        w[1] = N0 * (cum(yc + h) - cum(yc - h))
        v[1] = hsrc.vr[t] + GTw.RV_PER_MAS * (hal[t] - cref[t])
        fate = :rv; deb = false
        for (j, i) in enumerate(comps)
            y = srcs[i]
            ral = y.a[t] - hsrc.a[t]; rac = y.c[t] - hsrc.c[t]
            own = windowed(i, t) && y.RVS <= lim
            if own && abs(rac - yc) < 2h
                if abs(rac) >= RVS_DEBLEND_MIN_AC
                    deb = true; continue                                # deblended: modelled out
                else
                    fate = :deblend_failed; break
                end
            elseif !own && known(i) && y.RVS < grvs_obs + 3 && abs(ral) < RVS_CONT_BOX[1] && abs(rac - yc) < RVS_CONT_BOX[2]
                fate = :contaminated; break
            end
            w[j+1] = inst.t_exp * 10^(-0.4 * (y.RVS - GTw.ZP_GRVS)) * (cum(yc + h - rac) - cum(yc - h - rac))
            v[j+1] = (y.kind === :field ? vf[j] : y.vr[t]) + GTw.RV_PER_MAS * (hal[t] + ral - cref[t])
        end
        # v3: the other field of view's sources in the window (offsets per RVS CCD, through their own telescope); same
        # fate rules: own window → deblended (or failed closer than 3 px AC), a catalogued bright one → contaminated
        wt, vt_, st = w, v, specs
        if ofov !== nothing && fate === :rv
            wt = copy(w); vt_ = copy(v); st = copy(specs)
            for y in ofov[t]
                ral = y.r_al[2]; rac = sum(y.r_ac) / length(y.r_ac)
                own = rand(rng) < onboard_det(W, y.G) && y.grvs <= lim
                if own && abs(rac - yc) < 2h
                    if abs(rac) >= RVS_DEBLEND_MIN_AC
                        deb = true; continue
                    else
                        fate = :deblend_failed; break
                    end
                elseif !own && y.origin === :catalogue && y.grvs < grvs_obs + 3 && abs(ral) < RVS_CONT_BOX[1] &&
                       abs(rac - yc) < RVS_CONT_BOX[2]
                    fate = :contaminated; break
                end
                cy = rvs_ac(W, y.fov, g.ep[t] + 2400000.5)
                frac = sum(cy(yc + h - c) - cy(yc - h - c) for c in y.r_ac) / length(y.r_ac)
                frac > 1e-5 || continue
                push!(wt, inst.t_exp * 10^(-0.4 * (y.grvs - GTw.ZP_GRVS)) * frac)
                push!(vt_, 40 * randn(Xoshiro(hash((y.id, :ofov_rv)))) + GTw.RV_PER_MAS * (hal[t] + ral - cref[t]))
                push!(st, GTw.library_spectrum(lib, clampT(y.teff), clampg(y.logg)))
            end
        end
        v1 = v2 = s1 = s2 = NaN
        if fate === :rv
            ofov === nothing && rand(rng) < 0.105 && (deb = true)       # v2: other-FoV deblending at DR3's iso_rate
            deb && (fate = :rv_deblended)
            w, v, specs_t = wt, vt_, st
            obs0 = rvs_composite(lib, inst, specs_t, v, w)
            r1, σp, obs = rvs_ccf(lib, inst, obs0, tm, rng)
            s0 = sqrt(max(σtot^2 - σp^2, 0.0))
            vt = r1 + s0 * randn(rng)
            dbl = false
            if grvs_obs <= SB2_GRVS_MAX && length(w) > 1
                i2 = argmax(w[2:end]) + 1
                if w[i2] > 0.01 * w[1]
                    fit = GTw.sb2_fit(obs, specs_t[1], specs_t[i2], lib, inst)
                    if GTw.sb2_detected(fit, grvs_obs)
                        dbl = true
                        e1 = sqrt(fit.cov[1, 1] + s0^2); e2 = sqrt(fit.cov[2, 2] + s0^2)
                        v1, v2 = fit.v1 + s0 * randn(rng), fit.v2 + s0 * randn(rng)
                        s1 = isfinite(e1) ? e1 : σtot; s2 = isfinite(e2) ? e2 : σtot
                        fate = :double
                    end
                end
            end
            if !dbl
                push!(out.rv, vt); push!(out.rv_err, σtot); push!(out.rv_epoch, g.ep[t])
            end
        end
        push!(out.epoch, g.ep[t]); push!(out.fate, String(fate)); push!(out.v1, v1); push!(out.v2, v2); push!(out.s1, s1)
        push!(out.s2, s2); push!(out.scan_s, g.sψ[t]); push!(out.scan_c, g.cψ[t]); push!(out.win_ac, sim.win_ac[t])
    end
    return (; grvs_true = gt, names, cols = (; (Symbol("rvs_", k) => v for (k, v) in pairs(out))...))
end
