#!/usr/bin/env python3
"""Fit the colour parameters of the response table from the colour sweeps (colour_sweep.jl) and write them into the
table's metadata (GaiaTempest src/response-table.jl reads them).

For every sweep node (G, dG, BP-RP of the primary c1, of the secondary c2) and quantity, the base table (both stars
5800 K) mapped onto the sweep's cells by scales and amplitudes, least squares over the cells (the base read with the
reader's own four-linear interpolation, so the fit minimises the reader's error at that colour):
  centroid  shift(rho) = a * S_base(rho_al / s, rho_ac / sac),  S_base = c_frac * rho_al   (weights 1 / sigma_iso(G)^2)
  multipeak p_mp_transit(G, dG, rho) = p_base(G, dG + d_mp, rho)   (a broader PSF lowers the secondary's peak like a
            fainter secondary; a separation scale is not used: it would stretch the window edges, which stay put)
  on-board  p_sm(G, dG, rho) = p_base(G, dG + d_sm, rho)
            (dG + d held at 0 from below: an equal pair's value)
  IPD flux  g_frac(rho) = a_g * g_base(rho_al / s_g, rho_ac / sac_g)
with a weak pull to 1 (1e-4 per unit squared deviation, relative to the loss at 1) so that a quantity flat over the
cells (no multi-peak flags at a large contrast, say) keeps 1. Bounds: scales in [0.8, 1.3] (AL) and [0.85, 1.2] (AC),
amplitudes in [0.6, 1.4]; a fit at a bound is reported. The (5800 K, 5800 K)-equivalent node is a check.

Usage: merge_colour.py <base table.arrow> <sweep dir> <out.arrow> [fit report.csv]"""
import sys, glob, json, numpy as np, pyarrow as pa, pyarrow.ipc as ipc
from scipy.optimize import minimize

base_p, sweep_d, out_p = sys.argv[1:4]
rep_p = sys.argv[4] if len(sys.argv) > 4 else out_p.replace(".arrow", "_colourfit.csv")
t = ipc.open_file(base_p).read_all()
meta = {k.decode(): v.decode() for k, v in t.schema.metadata.items()}
G_AX = np.unique(t["G"].to_numpy()); DG_AX = np.unique(t["dG"].to_numpy())
RAL = np.unique(t["rho_al"].to_numpy().astype(float)); RAC = np.unique(t["rho_ac"].to_numpy().astype(float))
sh = (len(G_AX), len(DG_AX), len(RAL), len(RAC))
A = {c: t[c].to_numpy().astype(float).reshape(sh) for c in ("c_frac", "p_mp_transit", "p_sm", "g_frac", "c_var_iso")}

def interp_dg(col, gi, dg, ral, rac):
    """the base column at the node G (index gi), contrast dg (linear between dG nodes, held at the axis ends), cells"""
    j, w = br(DG_AX, np.array(max(dg, 0.0)))
    return (1 - w) * interp(col, gi, int(j), ral, rac) + w * interp(col, gi, int(j) + 1, ral, rac)

def br(ax, x):
    x = np.clip(x, ax[0], ax[-1]); i = np.clip(np.searchsorted(ax, x, side="right") - 1, 0, len(ax) - 2)
    return i, (x - ax[i]) / (ax[i + 1] - ax[i])

def interp(col, gi, di, ral, rac):
    """four-linear in (rho_al, rho_ac) at the node (gi, di) of the base grid (the sweep's G, dG are base nodes)"""
    M = A[col][gi, di]; i2, w2 = br(RAL, np.abs(ral)); i1, w1 = br(RAC, np.abs(rac))
    return ((1 - w2) * ((1 - w1) * M[i2, i1] + w1 * M[i2, i1 + 1]) + w2 * ((1 - w1) * M[i2 + 1, i1] + w1 * M[i2 + 1, i1 + 1]))

def fit(loss, x0s, lo, hi):
    best = None
    for x0 in x0s:
        r = minimize(loss, x0, method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-9, maxiter=2000))
        if best is None or r.fun < best.fun: best = r
    x = best.x
    return x, any(abs(x[k] - lo[k]) < 1e-3 or abs(x[k] - hi[k]) < 1e-3 for k in range(len(x)))

def bounded(f, lo, hi):
    def g(x):
        if any(x[k] < lo[k] or x[k] > hi[k] for k in range(len(x))): return 1e300
        return f(x)
    return g

files = sorted(glob.glob(sweep_d + "/colour_*.arrow"))
if not files: sys.exit("no sweeps")
def fit_file(f):
    rows = []
    s = ipc.open_file(f).read_all()
    sm = {k.decode(): v.decode() for k, v in s.schema.metadata.items()}
    if sm.get("colour_axis") != "bprp": sys.exit(f"{f}: not a BP-RP sweep")
    d = s.to_pandas()
    for (G, dG), g in d.groupby(["G", "dG"]):
        gi = int(np.searchsorted(G_AX, G)); di = int(np.searchsorted(DG_AX, dG))
        if G_AX[gi] != G or DG_AX[di] != dG: sys.exit(f"sweep node G {G}, dG {dG} is not a base table node")
        ral = g.rho_al.values; rac = g.rho_ac.values
        c1, c2 = float(g.bprp1.iloc[0]), float(g.bprp2.iloc[0])
        siso = np.sqrt(A["c_var_iso"][gi, di, 0, 0])
        y = g["shift"].values; pm = g.p_mp_transit.values; ps = g.p_sm.values; gf = g.g_frac.values
        # centroid: (a, s, sac)
        lo, hi = [0.6, 0.8, 0.85], [1.4, 1.3, 1.2]
        L0c = np.sum((y - interp("c_frac", gi, di, ral, rac) * ral) ** 2) / siso**2
        def lc(x):
            a, s_, sa = x
            r = y - a * interp("c_frac", gi, di, ral / s_, rac / sa) * ral / s_
            return np.sum(r**2) / siso**2 + 1e-4 * (L0c + 1) * ((a - 1)**2 + (s_ - 1)**2 + (sa - 1)**2)
        xc, bc = fit(bounded(lc, lo, hi), [[1, s0, 1] for s0 in (0.95, 1.0, 1.05, 1.1, 1.15)], lo, hi)
        # probabilities: a contrast offset d
        from scipy.optimize import minimize_scalar
        def fitd(col, obs):
            L0 = np.sum((obs - interp(col, gi, di, ral, rac)) ** 2)
            f_ = lambda dd: np.sum((obs - interp_dg(col, gi, dG + dd, ral, rac)) ** 2) + 1e-4 * (L0 + 1e-6) * dd * dd
            r = minimize_scalar(f_, bounds=(-1.5, 1.5), method="bounded", options=dict(xatol=1e-4))
            return r.x, abs(abs(r.x) - 1.5) < 1e-3, L0, np.sum((obs - interp_dg(col, gi, dG + r.x, ral, rac)) ** 2)
        dm, bm, Lm0, Lm = fitd("p_mp_transit", pm)
        ds, bs, Ls0, Ls = fitd("p_sm", ps)
        # IPD flux: (a_g, s_g, sac_g)
        L0g = np.sum((gf - interp("g_frac", gi, di, ral, rac)) ** 2)
        def lg(x):
            r = gf - x[0] * interp("g_frac", gi, di, ral / x[1], rac / x[2])
            return np.sum(r**2) + 1e-4 * (L0g + 1e-6) * ((x[0] - 1)**2 + (x[1] - 1)**2 + (x[2] - 1)**2)
        xg, bg = fit(bounded(lg, lo, hi), [[1, s0, 1] for s0 in (0.95, 1.0, 1.05, 1.1)], lo, hi)
        Lc = np.sum((y - xc[0] * interp("c_frac", gi, di, ral / xc[1], rac / xc[2]) * ral / xc[1]) ** 2) / siso**2
        Lg = np.sum((gf - xg[0] * interp("g_frac", gi, di, ral / xg[1], rac / xg[2])) ** 2)
        rows.append(dict(G=G, dG=dG, c1=c1, c2=c2, a=xc[0], s=xc[1], sac=xc[2], d_mp=dm, d_sm=ds,
                         a_g=xg[0], s_g=xg[1], sac_g=xg[2], chi2_c0=L0c / len(y), chi2_c=Lc / len(y), ss_mp0=Lm0, ss_mp=Lm, ss_sm0=Ls0, ss_sm=Ls,
                         ss_g0=L0g, ss_g=Lg, at_bound=int(bc) + 2 * int(bm) + 4 * int(bs) + 8 * int(bg)))
    print(f"fitted {f}", flush=True)
    return rows, sm

import multiprocessing as mp
with mp.get_context("fork").Pool(int(__import__("os").environ.get("MERGE_PROCS", "8"))) as pool:
    res = pool.map(fit_file, files)
rows = [r for rs, _ in res for r in rs]; sm = res[-1][1]
cols = {r["c1"] for r in rows} | {r["c2"] for r in rows}; Gs = {r["G"] for r in rows}; dGs = {r["dG"] for r in rows}

import pandas as pd
R = pd.DataFrame(rows); R.to_csv(rep_p, index=False)
CG = sorted(Gs); CD = sorted(dGs); CC = sorted(cols)
names = ["a", "s", "sac", "d_mp", "d_sm", "a_g", "s_g", "sac_g"]
vals = np.full((len(CG), len(CD), len(CC), len(CC), len(names)), np.nan)
for _, r in R.iterrows():
    vals[CG.index(r.G), CD.index(r.dG), CC.index(r.c1), CC.index(r.c2)] = [r[k] for k in names]
if np.isnan(vals).any():
    sys.exit(f"{np.isnan(vals).any(axis=-1).sum()} colour nodes missing a sweep")
print(f"colour grid: G {CG}, dG {CD}, BP-RP {CC}; {int((R.at_bound > 0).sum())} of {len(R)} node fits at a bound")
print("centroid chi2/cell (sweep vs base, sweep vs colour-mapped base): median %.3f -> %.3f, 95%% %.3f -> %.3f" %
      (np.median(R.chi2_c0), np.median(R.chi2_c), np.percentile(R.chi2_c0, 95), np.percentile(R.chi2_c, 95)))
j = lambda x: "[" + ", ".join(repr(float(v)) for v in x) + "]"
meta.update({"colour_G": j(CG), "colour_dG": j(CD), "colour_bprp": j(CC), "colour_params": ",".join(names),
             "colour_values": j(vals.reshape(-1)),
             "colour_model": "the base (5800 K / 5800 K) response mapped to the pair's colours: c = (a/s) c_base(rho_al/s, rho_ac/sac); "
                             "p_mp = p_mp_base(G, max(dG + d_mp, 0), rho); p_sm = p_sm_base(G, max(dG + d_sm, 0), rho); "
                             "g = a_g g_base(rho_al/s_g, rho_ac/sac_g); parameters four-linear in (G, dG, BP-RP of the primary, of the "
                             "secondary), fitted to GaiaTwin's simulated response at those colours (scripts/rung2/fir_response/colour/; "
                             "each colour the PHOENIX spectrum of the MIST main-sequence star of that BP-RP); g_frac_rev and p_det are the base colour's",
             "colour_sweeps": f"{len(files)} sweeps, {sm.get('ntransit_per_fov')} transits per field of view, export {sm.get('export_commit')}",
             "table_version": meta["table_version"] + "/col1"})
out = t.replace_schema_metadata(meta)
with ipc.new_file(out_p, out.schema, options=ipc.IpcWriteOptions(compression="zstd")) as w:
    w.write_table(out)
print(f"wrote {out_p}: version {meta['table_version']}; fit report {rep_p}")
