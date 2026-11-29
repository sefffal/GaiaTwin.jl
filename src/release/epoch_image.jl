# Simulated epoch images: the per-CCD AF windows the IPD saw, in the
# layout of DR4 `epoch_image` (`DR4Window` in src/release/dr4.jl on the DR4-design
# branch): samples in e⁻ with the background included, and the local-plane AL (w)
# and AC (z) coordinates of every sample centre in mas. Here (w, z) are relative to
# the pair's barycentre, which stands in for DR4's source reference position
# (ra0, dec0). Simulator output only: pixel-level fitting stays deferred. SM windows, truncation and gates are not modelled yet.

"""
    epoch_images(m, tr, s::PairScene; seed = 0) -> Vector{NamedTuple}

One entry per AF CCD window and transit, (; transit, ccd, samples, w, z,
background, gate, truncated), for a `WatershedIPD` model. The windows are exactly
the ones `simulate(m, tr, s; seed)` fits (same noise, phases and centring).
"""
function epoch_images(m::TwinModel, tr::Transits, s::PairScene; seed::Integer = 0)
    m.ipd isa WatershedIPD || throw(ArgumentError("epoch_images needs a WatershedIPD model"))
    r = project_al.(s.dE, s.dN, tr.psi)
    r_al, r_ac = first.(r), last.(r)
    centres = nothing
    if m.ipd.centring !== nothing
        phs = sampling_phases(length(tr), seed; sm = true)
        p_sm = resolve_prob(m.onboard, m.optics, m.detector, s.G, s.dG, r_al, r_ac, phs...)
        centres = window_centres(m.ipd.centring, s.G, s.dG, r_al, r_ac, p_sm, keyed_rng(seed, :window_centre))
    end
    raw = NamedTuple[]
    ccd_observations(m.ipd, m.optics, m.detector, m.windows, s.G, s.dG, r_al, r_ac; seed, centres, images = raw)
    out = NamedTuple[]
    for im in raw
        pa, pc = -s.beta_m * r_al[im.t], -s.beta_m * r_ac[im.t]     # primary relative to the barycentre
        W = [x + pa for x in im.al, _ in im.ac]
        Z = [y + pc for _ in im.al, y in im.ac]
        push!(out, (; transit = im.t, ccd = im.k, samples = Float32.(im.samples), w = W, z = Z,
                    background = im.background, gate = Int8(0), truncated = false))
    end
    return out
end
