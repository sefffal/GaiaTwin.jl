#!/usr/bin/env python3
"""Build the rung-1 parity fixture from the Python reference (gaiawin.py).

Usage: python3 make_fixture.py /path/to/GaiaTempest/fwdmodel > rung1_fixture.json

The sampling phases are drawn here and passed to both implementations, so the
comparison is exact (numpy's RNG stream is not reproduced in Julia). Runs the
v1-calibrated parameters and the gaiawin defaults.
"""
import json, sys
import numpy as np

sys.path.insert(0, sys.argv[1])
import gaiawin as gw  # noqa: E402

rng = np.random.default_rng(20261101)
PH = {}
gw._phases = lambda n, seed: PH[seed]   # explicit phases, keyed by seed


def load_v1():
    ipd = json.load(open(f"{sys.argv[1]}/calib/ipd_fit.json"))["params"]
    sm = json.load(open(f"{sys.argv[1]}/calib/sm_fit.json"))
    x = sm["x"]
    return gw.Params(sigma_al=ipd["sigma_al"], sigma_ac=ipd["sigma_ac"], kappa=ipd["kappa"], eta=ipd["eta"],
                     window_hw_al=ipd["window_hw_al"], window_hw_ac=ipd["window_hw_ac"],
                     kappa_sm=float(np.exp(np.clip(x[0], -3, 5))), eta_sm=float(np.exp(np.clip(x[1], -8, 3))),
                     n_min=float(np.clip(x[2], 1, 40)), conflict_al=float(np.clip(x[3], 0, 1500)),
                     conflict_ac=float(np.clip(x[4], 0, 3000)))


PARAMS = {"v1": load_v1(), "default": gw.Params()}
cases = []
seed = 100
for pname, p in PARAMS.items():
    for G in (4.5, 10.0, 12.5, 14.0, 17.0):
        for dG in (0.0, 0.6, 2.0, 5.0, 8.0):
            n = 30
            rho = np.concatenate([rng.uniform(0, 300, 10), rng.uniform(300, 1500, 10), rng.uniform(1500, 3500, 10)])
            pa = rng.uniform(0, 2 * np.pi, n)
            r_al, r_ac = rho * np.cos(pa), rho * np.sin(pa)
            ph = (rng.uniform(-0.5, 0.5, n), rng.uniform(-0.5, 0.5, n))
            phs = (rng.uniform(-0.5, 0.5, n), rng.uniform(-0.5, 0.5, n))
            PH[seed], PH[seed + 7] = ph, phs
            c = gw.centroid_offset(G, dG, r_al, r_ac, p, seed=seed)
            mp = gw.multipeak_prob(G, dG, r_al, r_ac, p, seed=seed)
            sm = gw.multipeak_prob(G, dG, r_al, r_ac, p, sm=True, seed=seed)
            cases.append(dict(params=pname, G=G, dG=dG, r_al=r_al.tolist(), r_ac=r_ac.tolist(),
                              ph_al=ph[0].tolist(), ph_ac=ph[1].tolist(),
                              phs_al=phs[0].tolist(), phs_ac=phs[1].tolist(),
                              centroid=c.tolist(), p_mp=mp.tolist(), p_sm=sm.tolist()))
            seed += 10

# PSF table spot values (v1 blur, AF and SM sampling)
p = PARAMS["v1"]
xs = np.linspace(-2500, 2500, 101)
psf_af = gw.PSF(p.sigma_al, p.sigma_ac)
psf_sm = gw.PSF(p.sigma_al, p.sigma_ac, al_pix=2 * gw.PIX_AL, ac_pix=2 * gw.PIX_AC, halo=1e-3)
psf = dict(x=xs.tolist(), af_al=psf_af.al(xs).tolist(), af_dal=psf_af.dal(xs).tolist(), af_ac=psf_af.ac(xs).tolist(),
           af_enc=[float(psf_af.ac_enclosed(-a, a)) for a in np.abs(xs)],
           sm_al=psf_sm.al(xs).tolist(), sm_ac=psf_sm.ac(xs).tolist())

# A full source: an orbit on a synthetic scan law, through simulate + aggregate
n = 45
jd = np.sort(rng.uniform(*gw.DR3_JD, n))
tr = gw.Transits(jd=jd, psi=rng.uniform(0, 2 * np.pi, n), plx_factor=rng.uniform(-1, 1, n))
dE, dN = gw.relative_position(tr.t_yr, 3.7, 180.0, 0.4, 62.0, 115.0, 40.0, 2015.3)
ph = (rng.uniform(-0.5, 0.5, n), rng.uniform(-0.5, 0.5, n)); phs = (rng.uniform(-0.5, 0.5, n), rng.uniform(-0.5, 0.5, n))
PH[0], PH[7] = ph, phs
sim = gw.simulate_source(tr, 9.3, 1.4, dE, dN, p)
agg = gw.aggregate_dr3(tr, sim, 410.0, 46.0, p)
src = dict(jd=jd.tolist(), psi=tr.psi.tolist(), plx=tr.plx_factor.tolist(), G=9.3, dG=1.4,
           orbit=[3.7, 180.0, 0.4, 62.0, 115.0, 40.0, 2015.3], dE=dE.tolist(), dN=dN.tolist(),
           ph_al=ph[0].tolist(), ph_ac=ph[1].tolist(), phs_al=phs[0].tolist(), phs_ac=phs[1].tolist(),
           N=410.0, NF=46.0, sim={k: np.asarray(v).tolist() for k, v in sim.items()}, agg=agg,
           dw=gw.downweighted_sumsq(gw.residuals5(tr, sim["centroid"]), 0.35),
           ueva_single=list(gw.ueva_single(410.0, 46.0, 0.12, 0.05, 0.08)),
           ueva_observed=gw.ueva_observed(520.0, 410.0, 0.12, 0.05))

json.dump(dict(cases=cases, psf=psf, source=src), sys.stdout)
