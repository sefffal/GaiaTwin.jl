# Profile one isolated-source GaiaTwin simulation with the test set's model (tables warm).
using GaiaTwin, Profile, Random, Statistics
const GTw = GaiaTwin
GTw.PSF2D_MAX[] = 18000
m = rung2_wfe(ccd_coma = 0.6, row_coma = 0.4, n_rows = 3, time_defocus = 15.0, template = GTw.DPACTemplate(lag = 0.1),
              effects = GTw.CCDEffects(bf_al = 3e-7, bf_ac = 1e-7, cti_traps = 30.0, gvpu_sigma = 0.05, gvpu_sigma_sat = 0.3))
T = 75
rng = Xoshiro(1)
ep = sort(57000 .+ 1900 .* rand(rng, T)); ψ = 2π .* rand(rng, T); fal = randn(rng, T) .* 0.6
tr = GTw.Transits(ep .+ 2400000.5, ψ, fal); fov = rand(rng, 1:2, T)
sc(G) = GTw.PairScene(G, 25.0, zeros(T), zeros(T); beta_m = 0.0, teff = (5000.0, 5800.0), logg = (4.5, 4.5), a0 = 0.0)
for G in (19.0, 15.0, 11.0)
    t1 = @elapsed GTw.simulate(m, tr, sc(G); seed = 1, fov)
    t2 = @elapsed GTw.simulate(m, tr, sc(G); seed = 2, fov)
    println("G $G: first $(round(t1; digits = 1)) s, again $(round(t2; digits = 2)) s, tables $(length(GTw._PSF2D_CACHE))"); flush(stdout)
end
Profile.init(n = 10^7, delay = 0.005)
@profile GTw.simulate(m, tr, sc(19.0); seed = 3, fov)
Profile.print(format = :flat, sortedby = :count, mincount = 40, maxdepth = 40)
