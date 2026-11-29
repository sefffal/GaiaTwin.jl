#!/usr/bin/env python3
"""Per-transit on-board detection efficiency of an isolated source vs its own G (the VPU magnitude threshold).

    python3 scripts/onground/fit_vpu_threshold.py <random300k dir> <out.json>

Data: a random 300,000-row subset of DR3 gaia_source (random_index < 3e5; gaia/dr3-prefetch/tap/nmin/random300k,
TAP 2026-11-24). For each source K = matched_transits. The number of field-of-view transits that could have
yielded a matched transit is taken from the bright sources (15 < G < 18.5, efficiency 1 relative to which theta is
defined) in the same HEALPix nside-16 pixel (>= 3 of them): K ~ Binomial(N, q theta(G)), N drawn from that pixel's
bright-source K, truncated at DR3's N_min = 5 (every gaia_source row has matched_transits >= 5). |b| > 30 deg keeps
crowding (VPU resource limits, Cantat-Gaudin+2023 M_10) out of it. Moment fit: per 0.125-mag bin (n >= 20) the mean
of K / <K_ref> against the model's E[K | K >= 5] / <K_ref>, chi2 with the bins' standard errors, 17 < G < G_max.

Model (adopted, 'mix'): the VPU's magnitude estimate is G_VPU = G + e, e a two-Gaussian mixture (core sigma_core,
fraction 1 - f_wide; wide sigma_wide, fraction f_wide); a transit is detected when G_VPU <= g_lim:
    theta(G) = (1 - f_wide) Phi((g_lim - G)/sigma_core) + f_wide Phi((g_lim - G)/sigma_wide).
Alternatives fitted for the record: one Gaussian ('gauss'), one Gaussian with SM photon noise added ('phys'),
logistic ('logis'). Robustness of 'mix' to |b| and G_max is recorded too.
"""
import sys, glob, json
import numpy as np, pandas as pd, healpy as hp
from scipy.stats import binom, norm
from scipy.optimize import minimize
from astropy.coordinates import SkyCoord
import astropy.units as u

SRC, OUT = sys.argv[1], sys.argv[2]
D0 = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(SRC + '/*.parquet'))])
D0 = D0[np.isfinite(D0.phot_g_mean_mag)].copy()
len(D0) > 290000 or sys.exit(f'{SRC}: only {len(D0)} rows with G')
D0['b'] = SkyCoord(D0.ra.values * u.deg, D0.dec.values * u.deg).galactic.b.deg
D0['pix'] = hp.ang2pix(16, D0.ra.values, D0.dec.values, lonlat=True)
ZP, LINES, LS = 25.6874, 2900, 0.9828e-3     # GaiaTwin ZP_G (Riello+2021), SM gate-12 lines, TDI line period


def theta(model, G, x):
    if model == 'mix':
        fw = 1 / (1 + np.exp(-x[3]))
        return (1 - fw) * norm.cdf((x[0] - G) / abs(x[1])) + fw * norm.cdf((x[0] - G) / abs(x[2]))
    if model == 'gauss':
        return norm.cdf((x[0] - G) / abs(x[1]))
    if model == 'phys':
        N = 10 ** (0.4 * (ZP - G)) * LINES * LS
        return norm.cdf((x[0] - G) / np.sqrt(x[1] ** 2 + (1.0857 * np.sqrt(N + abs(x[2])) / N) ** 2))
    if model == 'logis':
        return 1 / (1 + np.exp(-(x[0] - G) / abs(x[1])))
    raise ValueError(model)


X0 = {'mix': [20.7, 0.25, 0.8, -1.0], 'gauss': [20.7, 0.3], 'phys': [20.7, 0.3, 1000.0], 'logis': [20.7, 0.3]}


def fit(bcut, gmax, model):
    d = D0[np.abs(D0.b) > bcut]
    bright = d[(d.phot_g_mean_mag > 15) & (d.phot_g_mean_mag < 18.5)]
    refs = {p: g.matched_transits.values for p, g in bright.groupby('pix') if len(g) >= 3}
    f = d[(d.phot_g_mean_mag > 17.0) & (d.phot_g_mean_mag < gmax) & d.pix.isin(refs.keys())]
    G = f.phot_g_mean_mag.values; K = f.matched_transits.values.astype(float); P = f.pix.values
    kref = np.array([np.mean(refs[p]) for p in P]); r = K / kref
    bins = np.arange(17.0, gmax + 1e-9, 0.125); c = np.digitize(G, bins)
    tg = np.linspace(0.0005, 1.0, 400)
    ek = np.zeros((len(G), len(tg)))
    for p in set(P):
        i = np.where(P == p)[0]; Nj = refs[p]; k = np.arange(5)
        pm = binom.pmf(k[:, None, None], Nj[None, :, None], tg[None, None, :])
        num = (Nj[:, None] * tg[None, :] - (pm * k[:, None, None]).sum(0)).mean(0)
        sel = 1 - pm.sum(0).mean(0)
        ek[i] = (num / np.maximum(sel, 1e-300))[None, :] / np.mean(Nj)
    ar = np.arange(len(G))
    def model_r(x):
        th = np.clip(x[-1] * theta(model, G, x[:-1]), tg[0], 1.0)
        j = np.clip(np.searchsorted(tg, th) - 1, 0, len(tg) - 2); w = (th - tg[j]) / (tg[j + 1] - tg[j])
        return (1 - w) * ek[ar, j] + w * ek[ar, j + 1]
    B = [j for j in range(1, len(bins)) if (c == j).sum() >= 20]
    obs = np.array([r[c == j].mean() for j in B]); se = np.array([r[c == j].std() / np.sqrt((c == j).sum()) for j in B])
    def chi2(x):
        m = model_r(x)
        return sum(((obs[k] - m[c == j].mean()) / se[k]) ** 2 for k, j in enumerate(B))
    res = minimize(chi2, X0[model] + [1.0], method='Nelder-Mead', options=dict(xatol=1e-5, fatol=1e-4, maxiter=8000))
    m = model_r(res.x)
    rows = [dict(G=float(0.5 * (bins[j - 1] + bins[j])), n=int((c == j).sum()), obs=float(obs[k]), se=float(se[k]),
                 model=float(m[c == j].mean()), theta=float(theta(model, 0.5 * (bins[j - 1] + bins[j]), res.x[:-1])))
            for k, j in enumerate(B)]
    return dict(bcut=bcut, gmax=gmax, model=model, x=[float(v) for v in res.x], chi2=float(res.fun), nbins=len(B),
                nsrc=int(len(G)), npix=len(refs), bins=rows)


out = {}
main = fit(30.0, 21.0, 'mix')
x = main['x']
out['adopted'] = dict(g_lim=x[0], sigma_core=abs(x[1]), sigma_wide=abs(x[2]), f_wide=1 / (1 + np.exp(-x[3])), q=x[4],
                      chi2=main['chi2'], nbins=main['nbins'], nsrc=main['nsrc'], bcut=30.0, gmax=21.0,
                      form='theta(G) = (1 - f_wide) Phi((g_lim - G)/sigma_core) + f_wide Phi((g_lim - G)/sigma_wide)')
out['adopted_bins'] = main['bins']
out['alternatives'] = {m: {k: v for k, v in fit(30.0, 21.0, m).items() if k != 'bins'} for m in ('gauss', 'phys', 'logis')}
out['robustness_mix'] = [{k: v for k, v in fit(b, g, 'mix').items() if k != 'bins'} for b, g in ((50, 21.0), (15, 21.0), (30, 21.25), (30, 20.875))]
out['data'] = SRC
json.dump(out, open(OUT, 'w'), indent=1)
a = out['adopted']
print(f"adopted: g_lim {a['g_lim']:.4f}, sigma_core {a['sigma_core']:.4f}, sigma_wide {a['sigma_wide']:.4f}, f_wide {a['f_wide']:.4f}, q {a['q']:.4f}, chi2 {a['chi2']:.1f} / {a['nbins']} bins")
for m, v in out['alternatives'].items():
    print(f"  {m}: x {np.round(v['x'], 4).tolist()}, chi2 {v['chi2']:.1f}")
for v in out['robustness_mix']:
    print(f"  mix |b|>{v['bcut']} G<{v['gmax']}: x {np.round(v['x'], 4).tolist()}, chi2 {v['chi2']:.1f}")
