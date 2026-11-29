#!/usr/bin/env python3
"""F1: captured fraction of the companion's flux, (F/F_base - 1)/f with F_base the 15th percentile of the star's
transit fluxes and f = 10^(-0.4 dG), binned in (|rho_AL|, |rho_AC|); DR3 epoch photometry against model files.
Usage: flux_capture_compare.py <dr3 per_transit parquet> <model csv> [...]"""
import sys, pandas as pd, numpy as np
AL = [0, 100, 200, 300, 450, 700, 1100, 3000]; AC = [0, 200, 400, 700, 1100, 1600, 3000]
def cap(d):
    d = d[(d.dG < 3) & (d.dG > 0.05)].copy(); d["f"] = 10 ** (-0.4 * d.dG)
    d["cap"] = (np.exp(d.lnf - d.sid.map(d.groupby("sid").lnf.quantile(0.15))) - 1) / d.f
    d["al"] = pd.cut(d.ral, AL); d["ac"] = pd.cut(d.rac, AC); return d
o = cap(pd.read_parquet(sys.argv[1])); to = o.pivot_table(index="al", columns="ac", values="cap", aggfunc="median", observed=True); n = o.pivot_table(index="al", columns="ac", values="cap", aggfunc="size", observed=True)
print("DR3 (median captured fraction; cells with >= 12 transits)"); print(to.where(n >= 12).round(2).to_string())
for f in sys.argv[2:]:
    m = cap(pd.read_csv(f)); m = m[m.sid.isin(o.sid)]; tm = m.pivot_table(index="al", columns="ac", values="cap", aggfunc="median", observed=True)
    d = (tm - to).where(n >= 12); print(f"\n{f}: model"); print(tm.where(n >= 12).round(2).to_string())
    print(f"  mean |model - DR3| over {int((n >= 12).sum().sum())} cells: {np.nanmean(np.abs(d.values)):.3f}; cells within 0.1: {int((np.abs(d.values) < 0.1).sum())}")
