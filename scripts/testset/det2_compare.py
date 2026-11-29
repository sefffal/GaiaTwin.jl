#!/usr/bin/env python3
"""det1 (completeness logistic 20.8/0.15 × absolute-free SM test) against det2 (GaiaTwin's VPU threshold once per
source) for the same stars: companions' detections and resolution, field sources' catalogue outcome by G, faint hosts'
windowed transits.

    python -I det2_compare.py <det1 chunks dir> <det2 chunks dir>
"""
import sys, glob
import numpy as np, pandas as pd, pyarrow.feather as feather

def load(d, pre):
    fs = sorted(glob.glob(f"{d}/{pre}_*.arrow"))
    return pd.concat([feather.read_table(f).to_pandas() for f in fs], ignore_index=True) if fs else pd.DataFrame()

a, b = sys.argv[1], sys.argv[2]
s2 = load(b, "stars"); ids = set(s2.star_id)
o1 = load(a, "outcomes"); o1 = o1[o1.star_id.isin(ids)]; o2 = load(b, "outcomes")
m = o1.merge(o2, on=["star_id", "body"], suffixes=("_det1", "_det2"))
m = m[np.isfinite(m.G_det2)]
pd.set_option("display.width", 200)
print("luminous companions of the pilot stars: detections and resolution, det1 vs det2")
print(m[["star_id", "body", "G_det2", "dG_det2", "rho_ref_mas_det2", "n_det_det1", "n_det_det2", "p_det_mean_det1",
         "p_det_mean_det2", "resolved_det1", "resolved_det2"]].round(3).sort_values("G_det2").to_string(index=False))
f1 = load(a, "fieldout"); f1 = f1[f1.star_id.isin(ids)]; f2 = load(b, "fieldout")
for nm, f in (("det1", f1), ("det2", f2)):
    f = f.copy(); f["Gb"] = pd.cut(f.G, [0, 19, 20, 20.5, 20.7, 21, 21.5, 22, 25])
    print(f"\nfield sources ({nm}; det1 cones are the earlier, smaller ones) by G: n, catalogued, fraction")
    g = f.groupby("Gb", observed=True).agg(n=("source_id", "size"), cat=("in_catalogue", "sum"))
    g["frac"] = (g.cat / g.n).round(3)
    print(g.to_string())
s1 = load(a, "stars"); s1 = s1[s1.star_id.isin(ids)].set_index("star_id"); s2 = s2.set_index("star_id")
print("\nhost transits (det1: every scan-law transit; det2: windowed by the host's VPU probability)")
for sid in sorted(ids):
    if sid in s1.index:
        print(f"  star {sid}: G {s2.loc[sid].G:.2f}  transits {int(s1.loc[sid].n_transits)} -> {int(s2.loc[sid].n_transits)}"
              f"  plx_cat {s1.loc[sid].plx_cat:.3f} -> {s2.loc[sid].plx_cat:.3f}")
