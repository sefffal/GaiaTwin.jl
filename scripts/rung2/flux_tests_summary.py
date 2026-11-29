#!/usr/bin/env python3
"""Summarise flux_tests.jl outputs: bins within 0.1 dex and sum |dex|/0.1 for P1-robust and H1, per file."""
import sys, pandas as pd, numpy as np
gb = [0, 5, 6, 7, 8, 9, 10, 11, 25]; lg = lambda x: np.nanmedian(np.log10(x))
for f in sys.argv[1:]:
    d = pd.read_csv(f)
    for c in d.columns:
        if c != "kind": d[c] = pd.to_numeric(d[c], errors="coerce")
    iso = d[d.kind == "isolated"].copy(); iso["g"] = pd.cut(iso.G, gb)
    fl = iso.groupby("g", observed=True)[["obs_rel", "mod_mad"]].median(); fl = np.sqrt(np.clip(fl.obs_rel**2 - fl.mod_mad**2, 0, None))
    flA = float(np.sqrt(max(iso.obs_A.median()**2 - iso.mod_A.median()**2, 0)))
    p = d[(d.kind != "isolated") & d.rho.notna()].copy(); p["g"] = pd.cut(p.G, gb)
    p["rob"] = np.hypot(p.mod_mad, p.g.map(fl).astype(float)); p["A"] = np.hypot(p.mod_A, flA)
    p["rb"] = pd.cut(p.rho, [0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.6, 0.8, 1.2, 2, 4]); p["db"] = pd.cut(p.dG.abs(), [0, 1, 2.5, 5, 12])
    g = p.groupby(["db", "rb"], observed=True).agg(n=("obs_rel", "size"), p1_dr3=("obs_rel", lg), p1=("rob", lg), h1_dr3=("obs_A", lg), h1=("A", lg)); g = g[g.n >= 10]
    g["dP1"] = g.p1 - g.p1_dr3; g["dH1"] = g.h1 - g.h1_dr3
    print(f"{f}: iso model mad {iso.mod_mad.median():.5f} (DR3 {iso.obs_rel.median():.4f}); P1-robust {int((g.dP1.abs() < .1).sum())}/{len(g)} sum {g.dP1.abs().sum() / .1:.1f}; H1 {int((g.dH1.abs() < .1).sum())}/{len(g)} sum {g.dH1.abs().sum() / .1:.1f}")
    if "-v" in sys.argv: print(g[["n", "dP1", "dH1"]].round(2).to_string())
