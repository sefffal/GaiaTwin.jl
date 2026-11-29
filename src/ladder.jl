# Composition of the layers: rung presets, the per-transit simulation, the
# per-source aggregation and the noisy observation.

"""
    rung0(; release = DR3)

Epochalypse: centroid = photocentre, no image, no multi-peak flags, no
separate detections, plain 5p least squares. Noise is added by [`observe`](@ref).
"""
rung0(; release = DR3) = TwinModel(PointSourceOptics(), GateCapDetector(), AFWindows(), IdealOnboard(),
                                   Photocentre(), NoMultipeak(), PlainWLS(), release)

"""
    rung1(; optics, detector, windows, onboard, ipd, multipeak, agis, release)

The `gaiawin.py` port with its own defaults. For the DR3-calibrated v1
parameters use [`rung1_v1`](@ref).
"""
rung1(; optics = SeparablePSF(), detector = GateCapDetector(), windows = AFWindows(),
      onboard = SMResolution(), ipd = SinglePSFBlend(), multipeak = ProminenceMultipeak(),
      agis = PlainWLS(), release = DR3) =
    TwinModel(optics, detector, windows, onboard, ipd, multipeak, agis, release)

"""
    simulate(model, tr, scene; seed = 0, phases = nothing, phases_sm = nothing)

Per-transit response of a pair. Offsets are AL, in mas, in the barycentre
frame. Returns a NamedTuple with
- `r_al`, `r_ac`: secondary − primary offset projected on the scan;
- `centroid`: the IPD centroid; `photocentre`; `bias` = centroid − photocentre;
- `p_mp`: per-window multi-peak probability;
- `p_sm`: per-transit on-board resolution probability.

`seed` keys the sub-pixel sampling phases (AF and SM streams separately);
`phases`/`phases_sm` = (ph_al, ph_ac) override them (parity tests).
`fov` (rung-2 optics): the field of view (1 or 2) of every transit. When not given it is derived from
the transit times ([`fov_from_times`](@ref)) and drawn from the seed only where the times cannot tell;
it is returned as `fov`.
`third` (rung-2 optics): a third star, `(; dG, dE, dN[, teff, logg])` with contrast and offsets (mas, scalars
or one per transit) relative to the primary; it is added to the image and to `photocentre`.
`others` (rung-2 optics): any number of further stars in the same form (a vector of such NamedTuples); each is
imaged with its own spectrum. `third` and `others` cannot both be given. Like the third star they are in the image
and the photocentre, not in the template, the window priority or the on-board step (the secondary of `s` is).
`ccd_sources`, `gate_lines` (rung-2 optics): light, window conflicts and gates from sources of the universe
(another field of view, field stars), from a [`window_scene`](@ref) via [`ccd_sources`](@ref) and its
`gate_lines`; they are not part of the system, so not in `photocentre`. The result then has `ccd_acq_flags`
(n_ccd × T, DR4 `ccd_acq_flags` bits: 0x80 window missing, 0x10 samples eliminated, 0x04 gated by another star). A
transit's centroid averages the CCDs that kept their window; `excluded` marks transits that lost all of them.
`attitude` (an [`AttitudeNoise`](@ref), `WatershedIPD` models): the micro-clank attitude residual averaged over
each CCD's integration is added to the per-CCD centroids (and so to `centroid` and `bias`) and returned as
`ccd_attitude`. It is keyed on the time at Gaia, `t_gaia` (scan-law days of each AF7 crossing, e.g.
`[g.t0 for g in geom]`), so co-temporal sources share it; without `t_gaia` the barycentric `tr.jd` stands in
(minutes off, which only matters for sharing it with a source elsewhere on the sky).
`centring = OnboardCentring()` places the windows (AF here; XP and RVS read
`win_al`, `win_ac`) at the simulated on-board detection instead of on the
primary (`WatershedIPD` models only).
"""
function simulate(m::TwinModel, tr::Transits, s::PairScene; seed::Integer = 0,
                  phases = nothing, phases_sm = nothing, centring = nothing, fov = nothing, third = nothing,
                  others = nothing, ccd_sources = nothing, gate_lines = nothing, attitude = nothing, t_gaia = nothing)
    n = length(tr)
    length(s.dE) == n || throw(DimensionMismatch("scene has $(length(s.dE)) offsets for $n transits"))
    r = project_al.(s.dE, s.dN, tr.psi)
    r_al, r_ac = first.(r), last.(r)
    ph = phases === nothing ? sampling_phases(n, seed) : phases
    phs = phases_sm === nothing ? sampling_phases(n, seed; sm = true) : phases_sm
    prim = -s.beta_m .* r_al
    photo = prim .+ beta_f(s) .* r_al
    (third !== nothing && others !== nothing) && throw(ArgumentError("give `third` or `others`, not both"))
    extra = third !== nothing ? [third] : others === nothing ? [] : collect(others)
    others = NamedTuple[]
    if !isempty(extra)                       # further stars: (; dG, dE, dN[, teff, logg]) relative to the primary
        m.optics isa WFEOptics || throw(ArgumentError("a third component needs the rung-2 optics"))
        f2 = flux_ratio(s)
        num = f2 .* r_al; den = 1 + f2
        for x in extra
            f3 = 10^(-0.4 * x.dG)
            e3 = x.dE isa Number ? fill(Float64(x.dE), n) : collect(Float64, x.dE)
            n3 = x.dN isa Number ? fill(Float64(x.dN), n) : collect(Float64, x.dN)
            r3 = project_al.(e3, n3, tr.psi)
            push!(others, (; f = f3, r_al = first.(r3), r_ac = last.(r3), teff = Float64(get(x, :teff, 5800.0)),
                           logg = Float64(get(x, :logg, 4.5))))
            num = num .+ f3 .* first.(r3); den += f3
        end
        photo = prim .+ num ./ den                                             # photocentre of all components
    end
    # field of view of every transit (rung-2 optics): given, or drawn from its own stream. It is part
    # of the output because the DR4 epoch astrometry carries it.
    # given, or from the transit times (the scan law fixes it), with a random draw only where the times cannot tell
    fv = zeros(Int, n)
    if m.optics isa WFEOptics
        fv = fov === nothing ? fov_from_times(tr) : collect(Int, fov)
        rf = keyed_rng(seed, :fov)
        for t in 1:n
            fv[t] == 0 && (fv[t] = rand(rf, 1:2))
        end
    end
    p_sm = m.optics isa WFEOptics && m.optics.sm_mode !== :separable ?
        resolve_prob(m.onboard, m.optics, m.detector, s.G, s.dG, r_al, r_ac, phs...; fov = fv, teff = s.teff, logg = s.logg) :
        resolve_prob(m.onboard, m.optics, m.detector, s.G, s.dG, r_al, r_ac, phs...)
    if m.ipd isa WatershedIPD
        # window centres: the primary (default) or the on-board detection (centring)
        cen = centring === nothing ? m.ipd.centring : centring
        centres = cen === nothing ? nothing :
            window_centres(cen, s.G, s.dG, r_al, r_ac, p_sm, keyed_rng(seed, :window_centre))
        # What the on-board magnitude (gate) and the calibration see of the secondary: all of it on a transit where
        # the VPU saw one object, none where it saw two (the centring's own rule). What the catalogue colour (the
        # template's) holds: the secondary's light in the BP/RP windows, mean over the transits (the test set's
        # photometry, `xp_fraction` about the window centre).
        f2 = flux_ratio(s)
        f_onboard = centres === nothing ? nothing : [mg ? f2 : 0.0 for mg in centres[3]]
        xw = XPWindows()
        f_colour = centres === nothing ? f2 :
            f2 * sum(xp_fraction(xw, r_al[t] - centres[1][t], r_ac[t] - centres[2][t]) for t in 1:n) / n
        # per-CCD noisy windows: the multi-peak flag comes from the same segmentation
        (ccd_sources === nothing && gate_lines === nothing) || m.optics isa WFEOptics ||
            throw(ArgumentError("universe sources need the rung-2 optics"))
        acq = zeros(UInt8, m.ipd.n_ccd, n)
        cc, flags, gf = ccd_observations(m.ipd, m.optics, m.detector, m.windows, s.G, s.dG, r_al, r_ac; seed,
                                         return_flux = true, centres, _scene_kw(m.optics, s)...,
                                         (m.optics isa WFEOptics ? (; fov = fv, jd = tr.jd, others, ccd_sources, gate_lines,
                                                                     acq_flags = acq, f_onboard, f_colour) : (;))...)
        ccd_centroid = cc .+ prim'
        ccd_att = zeros(size(cc))
        if attitude !== nothing
            tg = t_gaia === nothing ? tr.jd .- 2455197.5 : collect(Float64, t_gaia)
            ccd_att = ccd_attitude_residuals(attitude, tg, s.G - 2.5 * log10(1 + flux_ratio(s)); detector = m.detector,
                                             columns = AF_COLUMNS[1:size(cc, 1)])
            ccd_centroid = ccd_centroid .+ ccd_att
        end
        centroid = [_nanmean(view(ccd_centroid, :, t)) for t in 1:n]
        p_mp = vec(sum(flags; dims = 1)) ./ size(cc, 1)
        g_flux = [_nanmean(view(gf, :, t)) for t in 1:n]
        xc, yc = centres === nothing ? (zeros(n), zeros(n)) : (centres[1], centres[2])
        excluded = vec(all(isnan, cc; dims = 1))       # every window lost (to a brighter neighbour)
        return (; r_al, r_ac, centroid, photocentre = photo, bias = centroid .- photo, p_mp, p_sm, ccd_centroid, g_flux,
                ccd_g_flux = gf, win_al = xc, win_ac = yc, excluded, fov = fv, chroma = _chroma(m.optics, fv, size(cc, 1)),
                ccd_acq_flags = acq, ccd_attitude = ccd_att)
    end
    c_rel = centroid_offset(m.ipd, m.optics, m.detector, m.windows, s.G, s.dG, r_al, r_ac, ph...)
    centroid = prim .+ c_rel
    p_mp = multipeak_prob(m.multipeak, m.optics, m.detector, m.windows, s.G, s.dG, r_al, r_ac, ph...)
    return (; r_al, r_ac, centroid, photocentre = photo, bias = centroid .- photo, p_mp, p_sm)
end

"""
    aggregate(model, tr, sim; N, NF, sigma_tot = nothing, noise = nothing, G = NaN, seed = 0)

DR3-style summaries of one source:
- `ipd_frac_multi_peak`: expected percentage of windows flagged;
- `p_resolved`: P(secondary detected on board in ≥ n_min transits);
- `ueva_excess`: the model's UEVA minus the G23H single-star expectation (mas²).
`N` = astrometric_n_good_obs_al, `NF` = astrometric_matched_transits.

With [`AGISRobust`](@ref), `noise = (sigma_al, sigma_att, sigma_cal)` (the G23H
per-source noise terms) and `G` are required. The result then also has
`ueva`, `n_good`, `n_bad`, `n_obs`, `epsilon` and the per-transit AGIS fate
probability `p_excluded`.
"""
function aggregate(m::TwinModel, tr::Transits, sim; N, NF, sigma_tot = nothing, noise = nothing,
                   G = NaN, seed::Integer = 0)
    base = (; ipd_frac_multi_peak = 100 * sum(sim.p_mp) / length(sim.p_mp),
            p_resolved = p_resolved(m.onboard, sim.p_sm), n_transits = length(tr))
    if m.agis isa AGISRobust
        noise === nothing && throw(ArgumentError("AGISRobust needs noise = (sigma_al, sigma_att, sigma_cal)"))
        sal, satt, scal = noise
        a = hasproperty(sim, :ccd_centroid) ?
            agis_update(m.agis, tr, sim.ccd_centroid; G, sigma_al = sal, sigma_att = satt, sigma_cal = scal, seed,
                        chroma = hasproperty(sim, :chroma) ? sim.chroma : nothing) :
            agis_update(m.agis, tr, sim.centroid; G, n_ccd = max(1, round(Int, N / NF)), sigma_al = sal,
                        sigma_att = satt, sigma_cal = scal, seed)
        μ, _ = ueva_single(N, NF, sal, satt, scal)
        return merge(base, a, (; ueva_excess = a.ueva - μ))
    end
    return merge(base, (; ueva_excess = ueva_excess(m, tr, sim.centroid; N, NF, sigma_tot)))
end

"""
    transit_fates(model, sim, agg)

Per-transit fate probabilities, the first-class output for a transit-fate
likelihood: P(IPD flags the window multi-peak), P(the secondary
is detected on board in this transit), and, with `AGISRobust`, P(an AF CCD
observation of this transit is excluded by AGIS).
"""
function transit_fates(m::TwinModel, sim, agg)
    pex = hasproperty(agg, :p_excluded) ? agg.p_excluded : zeros(length(sim.p_mp))
    return [(; p_multipeak = sim.p_mp[t], p_onboard_resolved = sim.p_sm[t], p_agis_excluded = pex[t])
            for t in eachindex(sim.p_mp)]
end

"""
    observe(sim, sigma; rng)

Noisy per-transit AL abscissae (barycentre frame, before the 5p motion):
centroid + N(0, σ_t²). `sigma` is a scalar or a per-transit vector, e.g. the
G23H σ_UEVA per transit (rung-0 noise, DR4-prerelease matched).
"""
observe(sim, sigma; rng = Random.default_rng()) = sim.centroid .+ sigma .* randn(rng, length(sim.centroid))

"""
    rung1p5(; optics, multipeak, onboard, release = DR3)

E1 "hygiene": rung 1 with the flight AF window table
([`FlightAFWindows`](@ref)), the gate table with saturation
([`GateTableDetector`](@ref)) and the full sky-mapper field
(`SMResolution(field = :full)`). Physics parameters default to v1. Use
[`rung1p5_e1`](@ref) for the E1 refit. Run it on transits cut to the
astrometric span (`filter(DR3, tr)`), which starts 2014-08-22.
"""
function rung1p5(; optics = nothing, multipeak = nothing, onboard = nothing, release = DR3)
    v1 = rung1_v1()
    on = onboard === nothing ? SMResolution(v1.onboard.kappa_sm, v1.onboard.eta_sm, v1.onboard.n_min,
                                            v1.onboard.conflict_al, v1.onboard.conflict_ac, v1.onboard.sm_hw_al,
                                            v1.onboard.sm_hw_ac, v1.onboard.halo, :full, 8.0, 4.0, true, VPUThreshold()) : onboard
    return TwinModel(optics === nothing ? v1.optics : optics, GateTableDetector(), FlightAFWindows(), on,
                     SinglePSFBlend(), multipeak === nothing ? v1.multipeak : multipeak, PlainWLS(), release)
end

function _nanmean(x)
    s = 0.0; k = 0
    for v in x
        isnan(v) || (s += v; k += 1)
    end
    return k == 0 ? NaN : s / k
end

# what the optics layer needs from the scene beyond G and ΔG: the component spectra on rung-2 optics
_scene_kw(::AbstractOptics, s::PairScene) = (;)
_scene_kw(::WFEOptics, s::PairScene) = (; teff = s.teff, logg = s.logg, a0 = s.a0)

# Six-parameter sources: a source fitted with the default-colour template (DPACTemplate(colour = :default)) gets
# the chromatic coefficient of every observation, so that `aggregate` solves for the pseudocolour as AGIS does.
_chroma(::AbstractOptics, fv, K) = nothing
function _chroma(o::WFEOptics, fv, K)
    (o.template !== nothing && o.template.colour === :default) || return nothing
    χ = [chromatic_coeff(o; fov = f, ccd = k) for k in 1:K, f in 1:2]
    return [χ[k, fv[t]] for k in 1:K, t in eachindex(fv)]
end
