# The response of one table cell on the test set's "allon" model, by GaiaTwin's own per-transit simulation.
# Included by export_response_allon.jl and by the validation scripts.
#
# The model is scripts/testset/simulate.jl `twin_model()` verbatim (the GaiaTwin test set v2, sim-testset 63c57f1 /
# 41255ff; src/ is identical between the two and on this branch): rung2_wfe with the field-dependent wavefront
# (ccd_coma 0.6, row_coma 0.4, 3 CCD rows), the time-dependent defocus (15 nm), a template lagging it by 10 %, and
# the CCD effects (brighter-fatter 3e-7 / 1e-7, CTI 30 traps, G_VPU scatter 0.05 / 0.3 mag; blooming / charge spill
# off, CCDEffects defaults). Every other setting is rung2_wfe's default at this commit (10 nm coma, AC core + wing,
# 5 % halo, kappa 30, window priority / truncation, ON-BOARD WINDOW CENTRING, veto G slope, SM conflict 515 mas).
#
# A cell (G, dG, rho_al, rho_ac) and field of view is NT transits of `GaiaTwin.simulate` (the test set's call) on a
# PairScene with the secondary at (rho_al, rho_ac) in every transit (scan angle 0, so dN = rho_al, dE = rho_ac),
# component spectra 5800 K / log g 4.5 (the table's colour convention), no extinction. The transits' Julian dates are
# drawn uniformly over the DR4 astrometric span (the time-dependent defocus and template lag), from the cell's seed.
# The same seed with the secondary removed (dG = 30) gives the single star with the same sub-pixel phases, noise,
# CCD rows, G_VPU draws and window-centring draws, which is subtracted transit by transit (noise cancellation, cv).
using GaiaTwin, Statistics, Random
const GT = GaiaTwin

twin_model() = rung2_wfe(ccd_coma = 0.6, row_coma = 0.4, n_rows = 3, time_defocus = 15.0,
                         template = GT.DPACTemplate(lag = 0.1),
                         effects = GT.CCDEffects(bf_al = 3e-7, bf_ac = 1e-7, cti_traps = 30.0, gvpu_sigma = 0.05, gvpu_sigma_sat = 0.3))

const DR4_JD = (2456863.5, 2458868.5)          # 2014-07-25 .. 2020-01-20, the DR4 astrometric span
const TEFF = (5800.0, 5800.0); const LOGG = (4.5, 4.5)
const DG_SINGLE = 30.0

"Julian dates of the NT transits of a cell's seed (uniform over the DR4 span)."
cell_jd(seed, NT) = (r = GT.keyed_rng(seed, :table_jd); DR4_JD[1] .+ (DR4_JD[2] - DR4_JD[1]) .* rand(r, NT))

"""
    cell_sim(m, G, dG, ral, rac, fv, seed, NT; jd = cell_jd(seed, NT)) -> NamedTuple

NT transits of one cell in field of view `fv` (scalar or per transit): per transit the centroid (mean of the CCD
centroids, mas from the primary), the same-seed single-star centroid, the number of AF windows flagged multi-peak
(of K), the on-board resolution probability, and K. `ral`, `rac` scalars or per-transit vectors.
"""
function cell_sim(m, G, dG, ral, rac, fv, seed, NT; jd = cell_jd(seed, NT), teff = TEFF, logg = LOGG, a0 = 0.0)
    tr = Transits(jd, zeros(NT), zeros(NT))
    dN = ral isa Number ? fill(Float64(ral), NT) : collect(Float64, ral)
    dE = rac isa Number ? fill(Float64(rac), NT) : collect(Float64, rac)
    fov = fv isa Number ? fill(Int(fv), NT) : collect(Int, fv)
    sp = GT.simulate(m, tr, PairScene(G, dG, dE, dN, 0.0, teff, logg, a0); seed, fov)
    ss = GT.simulate(m, tr, PairScene(G, DG_SINGLE, dE, dN, 0.0, teff, logg, a0); seed, fov)
    K = size(sp.ccd_centroid, 1)
    return (; c = sp.centroid, c0 = ss.centroid, nmp = round.(Int, sp.p_mp .* K), p_sm = sp.p_sm, K,
            win_ac = sp.win_ac, lost = sp.excluded, gf = sp.g_flux, gf0 = ss.g_flux)
end
