# On-board / ground veto, rung 1.5: the per-transit loss of a
# companion that N14 measured in DR3. It depends on contrast and separation and
# is nearly independent of the primary's G:
#     S(ΔG, ρ) = floor + (1 − floor) Φ((log10 ρ″ − (ΔG − c)/a) / w),
# the probability that a companion detected on board in a transit also survives
# the veto (ground filter / detection against the primary's wing) and is matched
# to its own source. It multiplies the inner on-board probability per transit;
# the source-level rule (n_min) is the inner model's.

"""
    VetoOnboard(inner; c, a, w, floor)

Wraps an on-board model with the N14 contrast veto. The fit to N14 (scripts/fit_e4.py,
`data/calib/e4/veto_fit.json`) puts the 50 % survival separation at about 0.67″,
1.2″, 2.0″, 3.4″ and 5.9″ for ΔG = 2, 4, 6, 8 and 10.
"""
Base.@kwdef struct VetoOnboard{O<:AbstractOnboard} <: AbstractOnboard
    inner::O
    c::Float64
    a::Float64
    w::Float64
    floor::Float64
    g_slope::Float64 = 0.0      # extra effective contrast (mag) per magnitude the primary is brighter than `g_ref`
    g_ref::Float64 = 8.0
end

veto_survival(v::VetoOnboard, dG, ρ_mas) =
    v.floor + (1 - v.floor) * ndtr((log10(max(ρ_mas, 1e-3) / 1e3) - (dG - v.c) / v.a) / v.w)
"""With the primary's magnitude: brighter primaries veto further out (`g_slope`, `g_ref`)."""
veto_survival(v::VetoOnboard, dG, ρ_mas, G) = veto_survival(v, dG + v.g_slope * max(v.g_ref - G, 0.0), ρ_mas)

function resolve_prob(v::VetoOnboard, optics, det, G, dG, r_al, r_ac, ph_al, ph_ac; kw...)
    p = resolve_prob(v.inner, optics, det, G, dG, r_al, r_ac, ph_al, ph_ac; kw...)
    return p .* veto_survival.(Ref(v), dG, hypot.(r_al, r_ac), G)
end

p_resolved(v::VetoOnboard, p_sm) = p_resolved(v.inner, p_sm)
onboard_detect_prob(v::VetoOnboard, G) = onboard_detect_prob(v.inner, G)
"""The veto-wrapped relative test without the threshold: `sm_local_resolve_prob(inner) × S`."""
function sm_local_resolve_prob(v::VetoOnboard, optics, det, G, dG, r_al, r_ac, ph_al, ph_ac; kw...)
    p = sm_local_resolve_prob(v.inner, optics, det, G, dG, r_al, r_ac, ph_al, ph_ac; kw...)
    return p .* veto_survival.(Ref(v), dG, hypot.(r_al, r_ac), G)
end
