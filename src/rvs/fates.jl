# RVS transit fates of a pair.
# Rules from Katz+2023 (arXiv:2206.05902) §3.1, §3.3.1, §3.6:
#   - Every source with G_RVS ≤ 16.2 gets an RVS window if resources allow. Windows
#     of two close sources overlap and are truncated AC (L-shapes). DR3's
#     Deblending module reconstructs each spectrum from the truncated windows using
#     the AC LSF; it fails "when the separation between the sources is very small
#     and the spectra are almost co-located", and failed spectra are removed.
#   - A neighbour with NO window that is brighter than G_RVS(target) + 3 inside a
#     2500 px AL × 20 px AC area around the spectrum gets the spectrum removed
#     ("significantly contaminated"). The pipeline knows only catalogue sources.
# Per FoV transit the secondary's light therefore has one of these fates:
#   deblended    — it has its own window in this transit (detected on board: p_sm),
#                  the windows overlap AC (|ρ_AC| < 2 × ac_halfwidth) and deblending
#                  succeeds (|ρ_AC| ≥ `deblend_min_ac` = 3 px, fitted to the DR3 surviving-transit ratio);
#   removed      — windowed but co-located (deblending fails), or windowless,
#                  catalogue-known (`p_cat`), within ±10 px AC and bright enough;
#   blended      — otherwise, inside the target's window (±5 px AC). Its light stays
#                  in the spectrum unmodelled: every unresolved pair, since DPAC
#                  does not know the neighbour exists.
#   double-lined — a blended transit whose two line sets are separated enough to be
#                  flagged double-line: |Δv| ≥ `dv_min` = 25 km s⁻¹ (fitted to DR3 RV
#                  availability of unresolved pairs; DR4 quotes 15 km s⁻¹ for
#                  detectability; orbital velocity difference
#                  plus the window coupling −0.146 km s⁻¹ mas⁻¹ × ρ_AL, which alone
#                  reaches 25 km s⁻¹ at ρ_AL ≈ 170 mas), flux ratio ≤ `ratio_max`,
#                  G_RVS ≤ 12 (DR4 detectability, design doc §A).
# Source level (Katz+2023 §3.6.4): DR3 discards the combined RV of sources with 10 %
# or more transits flagged double-line (`rv_published_prob`).
# Neighbours fainter than G_RVS + 3 are assumed ignored by both rules. `iso_rate`
# is the deblended fraction isolated stars show from unrelated neighbours and the
# other FoV (≈ 0.1 in DR3), added to every source.

"""
    rvs_fates(sim, grvs1, grvs2; p_cat, inst = RVSInstrument(), iso_rate = 0.0, deblend_min_ac = 530.0,
              v_orb = nothing, dv_min = 25.0, ratio_max = 5.0, grvs_sb2 = 12.0)

Per-transit probabilities (; p_deblended, p_removed, p_blended, p_double) for a pair
simulation (`simulate`), the components' G_RVS and the probability `p_cat` that
the secondary is a catalogue source (e.g. `aggregate(...).p_resolved`).
"""
function rvs_fates(sim, grvs1, grvs2; p_cat::Real, inst::RVSInstrument = RVSInstrument(), iso_rate::Real = 0.0,
                   deblend_min_ac::Real = 530.0, v_orb = nothing, dv_min::Real = 25.0, ratio_max::Real = 5.0,
                   grvs_sb2::Real = 12.0)
    h = inst.ac_halfwidth
    yc = hasproperty(sim, :win_ac) ? sim.win_ac : zeros(length(sim.r_ac))
    ac = abs.(sim.r_ac)
    in_window = abs.(sim.r_ac .- yc) .< h               # inside the target's window AC
    area = ac .< 2h                                     # inside the ±10 px monitored area / windows overlap
    bright = grvs2 < grvs1 + 3
    psm = clamp.(sim.p_sm, 0, 1)
    win = psm .* area .* bright                         # windowed and overlapping
    pdb = win .* (ac .>= deblend_min_ac)
    prm = win .* (ac .< deblend_min_ac) .+ (1 .- psm) .* (p_cat * bright) .* area
    pdb = iso_rate .+ (1 - iso_rate) .* pdb
    prm = (1 - iso_rate) .* prm
    pbl = max.(1 .- pdb .- prm, 0) .* in_window
    # double-lined: component velocity difference = orbital + window coupling
    dvo = v_orb === nothing ? zeros(length(sim.r_al)) : v_orb[:, 2] .- v_orb[:, 1]
    dv = abs.(dvo .+ RV_PER_MAS .* sim.r_al)
    ratio_ok = 10^(-0.4 * abs(grvs2 - grvs1)) >= 1 / ratio_max
    pdl = pbl .* (dv .>= dv_min) .* (ratio_ok && min(grvs1, grvs2) <= grvs_sb2)
    return (; p_deblended = pdb, p_removed = prm, p_blended = pbl, p_double = pdl)
end

"""
    rv_published_prob(f; n_epochs, n_min = 2, sb2_frac = 0.1, ndraw = 400, seed = 0)

P(DR3 publishes an RV) for the fates `f` of `rvs_fates`: at least `n_min` of the
first `n_epochs` RVS transits survive removal, and fewer than `sb2_frac` of the
survivors are flagged double-line (Katz+2023 §3.6.4). Monte Carlo over the
per-transit fates. A plain vector is read as per-transit removal probabilities
(no double-line rule).
"""
function rv_published_prob(f; n_epochs::Integer = length(f.p_removed), n_min::Integer = 2, sb2_frac::Real = 0.1,
                           ndraw::Integer = 400, seed::Integer = 0)
    n = min(n_epochs, length(f.p_removed))
    rng = Xoshiro(seed)
    ok = 0
    for _ in 1:ndraw
        nk = 0; nd = 0
        for t in 1:n
            u = rand(rng)
            u < f.p_removed[t] && continue
            nk += 1
            pd = f.p_double[t] / max(1 - f.p_removed[t], 1e-12)       # P(double | kept)
            rand(rng) < pd && (nd += 1)
        end
        ok += (nk >= n_min && nd < sb2_frac * nk)
    end
    return ok / ndraw
end
rv_published_prob(p_removed::AbstractVector; kw...) =
    rv_published_prob((; p_removed, p_double = zeros(length(p_removed))); kw...)

"""
Per-transit RVS fate causes (every
transit without an RV must carry P(no RV | scene), with the companion-driven
causes separable from the ones missing at random). For each cause: whether the
transit yields an RV, whether the cause can depend on the companion (`false` ⇒
not ignorable for orbit inference), and the DR4 `rvs_transit_description` flag it
corresponds to (`ccd_status` bit or `ccd_invalid_reason` code).
"""
const RVS_FATE_CAUSES = (
    clean          = (rv = true,  companion = false, dr4 = "no flag"),
    blended        = (rv = true,  companion = true,  dr4 = "no flag (neighbour unknown to DPAC)"),
    deblended      = (rv = true,  companion = true,  dr4 = "ccd_status bit 0 (deblended)"),
    deblended_field = (rv = true, companion = false, dr4 = "ccd_status bit 0, unrelated neighbour / other FoV"),
    deblend_failed = (rv = false, companion = true,  dr4 = "ccd_invalid_reason 29 / 91"),
    bright_contamination = (rv = false, companion = true, dr4 = "ccd_invalid_reason 78"),
    double_lined   = (rv = false, companion = true,  dr4 = "ccd_invalid_reason 76 (transit flagged double-line)"),
    mar            = (rv = false, companion = false, dr4 = "not in the RVS field, or instrumental (1, 3, 24, 25, 27, 28, 31, 46, 50, …)"),
)

"""
    rvs_transit_fates(sim, grvs1, grvs2; p_mar = 0.546, iso_rate = 0.105, kw...)

Per-transit probabilities of every cause in [`RVS_FATE_CAUSES`](@ref), summing to
one for each scan-law transit. `p_mar` is the probability that a transit yields no
RVS epoch for reasons independent of the companion (the field-of-view geometry of
the RVS strip plus instrumental losses), calibrated on isolated stars as
1 − (rv_nb_transits / scan-law transits) = 1 − 0.454 in DR3. `iso_rate` is the
deblended fraction from unrelated neighbours. Other keywords go to
[`rvs_fates`](@ref) (with `iso_rate = 0` there, so the companion-driven
probabilities are not mixed with the field term).

Note that `double_lined` here is the per-transit flag. DR3 also discards a source's
whole combined RV when ≥ 10 % of its transits are double-lined
([`rv_published_prob`](@ref)): a companion-driven, source-level fate.
"""
function rvs_transit_fates(sim, grvs1, grvs2; p_mar::Real = 0.546, iso_rate::Real = 0.105, kw...)
    f = rvs_fates(sim, grvs1, grvs2; iso_rate = 0.0, kw...)
    T = length(f.p_removed)
    keep = 1 - p_mar
    pdb = f.p_deblended
    ff = rvs_fates(sim, grvs1, grvs2; iso_rate = 0.0, kw..., p_cat = 0.0)   # windowed share only
    pfail = ff.p_removed                                 # windowed but co-located: deblending failed
    pcont = f.p_removed .- pfail                         # windowless catalogue neighbour
    rest = 1 .- pdb .- f.p_removed                       # the companion's light was neither modelled out nor removed
    pfield = iso_rate .* rest                            # unrelated neighbour deblended (field term)
    pdl = (1 - iso_rate) .* f.p_double
    pbl = (1 - iso_rate) .* (f.p_blended .- f.p_double)
    pclean = max.((1 - iso_rate) .* (rest .- f.p_blended), 0.0)
    s(x) = keep .* x
    return (; clean = s(pclean), blended = s(pbl), deblended = s(pdb), deblended_field = s(pfield),
            deblend_failed = s(pfail), bright_contamination = s(pcont), double_lined = s(pdl), mar = fill(p_mar, T))
end
