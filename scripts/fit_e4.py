#!/usr/bin/env python3
"""E4: fit the per-transit contrast veto to N14.

Per-transit survival of a companion at total separation rho (arcsec) and contrast dG:
    S(dG, rho) = floor + (1 - floor) * Phi((log10 rho - (dG - c)/a) / w)
i.e. a companion survives when log10 rho exceeds a threshold rising linearly in dG
(slope 1/a dex per mag), with a log-normal transition width w; `floor` is the
survival far inside the threshold. The model's matched fraction for a pair is
<p_sm> x S, with <p_sm> from the rung-1.5 on-board model (scripts/n14/model.jl);
the data are the N14 normalised survivals. Least squares over the 11.7k pairs.
Paper II is held out.

Usage: python3 fit_e4.py <GaiaTempest fwdmodel dir> <n14 dir> [inner tag, default rung1p5_e1]
The fit alternates with the ORB6 on-board refit: model.jl e4inner -> fit_e4.py e4inner
-> fit_e1.jl sm (GAIATWIN_VETO=1), until the parameters settle.
Writes data/calib/e4/veto_fit.json.
"""
import json, os, sys
import numpy as np, pandas as pd
from scipy.optimize import least_squares
from scipy.special import ndtr

FW, N14 = sys.argv[1:3]
INNER = sys.argv[3] if len(sys.argv) > 3 else "rung1p5_e1"
d = pd.read_parquet(os.path.join(FW, "data", "dr3pair_sample.parquet"))
d = d[d.kind == "pair"].drop_duplicates("hip").copy(); d["hip"] = d.hip.astype(int)
ids = pd.read_csv(os.path.join(N14, "pair_ids.csv"), dtype={"neighbor_source_id": str})
nb = pd.read_parquet(os.path.join(N14, "neighbours_dr3.parquet"))
nb["neighbor_source_id"] = nb.source_id.astype("int64").astype(str)
x = d.merge(ids[["target_hip", "neighbor_source_id"]], left_on="hip", right_on="target_hip", suffixes=("_f", ""))
x = x.merge(nb.drop(columns="source_id"), on="neighbor_source_id")
x["s"] = x.astrometric_matched_transits / x.astrometric_matched_transits_dr3
c = pd.read_csv(os.path.join(N14, "control_field.csv"))
ce = np.array([12, 14, 16, 17, 18, 19, 20, 20.5, 21])
cb = c.groupby(pd.cut(c.neighbor_gmag, ce), observed=False).s.mean().values
x["base"] = cb[np.clip(np.searchsorted(ce, x.phot_g_mean_mag, side="right") - 1, 0, len(cb) - 1)]
x.loc[x.phot_g_mean_mag < 12, "base"] = 1.0
x["sn"] = x.s / x.base
x = x.merge(pd.read_csv(os.path.join(N14, f"n14_model_{INNER}.csv")), on="hip")
x = x[np.isfinite(x.sn) & np.isfinite(x.psm_mean)].copy()
lr, dg, y, pm = np.log10(x.separation_arcsec.values), x.dG.values, np.clip(x.sn.values, 0, 1.5), x.psm_mean.values


def S(p, dg, lr):
    c_, a, w, fl = p
    return fl + (1 - fl) * ndtr((lr - (dg - c_) / a) / w)


if os.environ.get("E4_TRUNCATED", "") == "1":
    # E4b: truncation-aware fit. DR3 publishes a source only when it has >= 5
    # matched transits (the N14 secondaries' minimum is exactly 5 in every dG
    # bin), so N14 sees survivors only and a least-squares fit to their mean
    # survival over-estimates the per-transit survival of the population.
    # K_sec ~ Binomial(N_prim, p) conditioned on K_sec >= 5, with
    # p = <p_sm> * S * baseline(G2).
    from scipy.stats import binom
    from scipy.optimize import minimize
    K = x.astrometric_matched_transits.values.astype(int)
    N = x.astrometric_matched_transits_dr3.values.astype(int)
    b = x.base.values
    def nll(p):
        pp = np.clip(pm * S(p, dg, lr) * b, 1e-6, 1 - 1e-6)
        Kc = np.minimum(K, N)
        return -np.sum(binom.logpmf(Kc, N, pp) - np.log(np.clip(binom.sf(4, N, pp), 1e-300, None)))
    from types import SimpleNamespace
    o = minimize(nll, [3.5, 8.4, 0.32, 0.1], method="Nelder-Mead", options=dict(maxiter=2000, xatol=1e-3, fatol=0.1))
    p = np.array([o.x[0], max(o.x[1], 1.0), abs(o.x[2]), min(max(o.x[3], 0.0), 0.5)])
    r = SimpleNamespace(x=p, fun=y - pm * S(p, dg, lr))
    print("truncated-binomial fit:", np.round(p, 3), "nll", round(o.fun, 1))
else:
    r = least_squares(lambda p: y - pm * S(p, dg, lr), [2.0, 12.0, 0.2, 0.05],
                      bounds=([-10, 1, 0.01, 0], [15, 100, 2, 0.5]))
x["fit"] = pm * S(r.x, dg, lr)
g = x.groupby([pd.cut(x.dG, [-0.1, 2, 4, 6, 8, 10, 15]), pd.cut(x.separation_arcsec, [0.5, 1, 1.5, 2, 2.5, 3, 4])],
              observed=True).agg(n=("sn", "size"), dr3=("sn", "mean"), before=("psm_mean", "mean"), after=("fit", "mean"))
pd.set_option("display.width", 200)
print(g[g.n >= 8].round(2).to_string())
out = dict(inner=INNER, truncated=os.environ.get("E4_TRUNCATED", "") == "1", c=r.x[0], a=r.x[1], w=r.x[2], floor=r.x[3], rms=float(np.sqrt(np.mean(r.fun ** 2))), n=int(len(x)),
           rho50_arcsec={str(k): float(10 ** ((k - r.x[0]) / r.x[1])) for k in (0, 2, 4, 6, 8, 10, 12)})
here = os.path.dirname(os.path.abspath(__file__))
json.dump(out, open(os.path.join(here, "..", "data", "calib", "e4", "veto_fit.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
