#!/usr/bin/env python3
"""N14: transit survival of DR3-resolved secondaries.

For every Hipparcos primary in the DR3-pair sample with exactly one neighbour
within 4", the survival of the secondary is
    s = astrometric_matched_transits(secondary) / astrometric_matched_transits(primary).
Both sources share a scan law, so s < 1 measures FoV transits in which the
secondary was lost: not detected or vetoed on board, not windowed, or assigned
to the wrong source in the cross-match. The question N14 asks is whether a loss
that depends on the primary's G exists at fixed (rho, dG). That would be the
signature of the bright-source veto (mechanism 3) or of gate inheritance (6).

Usage: python3 analyse.py <GaiaTempest fwdmodel dir> <n14 dir> <out dir>
Writes <out>/n14_survival.csv (binned) and prints the G1 contrast.
"""
import os, sys
import numpy as np, pandas as pd

FW, N14, OUT = sys.argv[1:4]
d = pd.read_parquet(os.path.join(FW, "data", "dr3pair_sample.parquet"))
d = d[d.kind == "pair"].drop_duplicates("hip").copy()
d["hip"] = d.hip.astype(int)
ids = pd.read_csv(os.path.join(N14, "pair_ids.csv"), dtype={"neighbor_source_id": str})
nb = pd.read_parquet(os.path.join(N14, "neighbours_dr3.parquet"))
nb["neighbor_source_id"] = nb.source_id.astype("int64").astype(str)
x = d.merge(ids[["target_hip", "neighbor_source_id"]], left_on="hip", right_on="target_hip", suffixes=("_f", ""))
x = x.merge(nb.drop(columns="source_id"), on="neighbor_source_id", how="inner")
x["s"] = x.astrometric_matched_transits / x.astrometric_matched_transits_dr3
x["G1"] = x.phot_g_mean_mag_dr3
# Faint-end baseline: field stars 15-30" away on the same scan law (query_control.py)
c = pd.read_csv(os.path.join(N14, "control_field.csv"))
ce = np.array([12, 14, 16, 17, 18, 19, 20, 20.5, 21])
cb = c.groupby(pd.cut(c.neighbor_gmag, ce), observed=False).s.mean().values
x["base"] = cb[np.clip(np.searchsorted(ce, x.phot_g_mean_mag, side="right") - 1, 0, len(cb) - 1)]
x.loc[x.phot_g_mean_mag < 12, "base"] = 1.0
x["s_norm"] = x.s / x.base
mp = os.path.join(N14, "n14_model_rung1p5_e1.csv")       # scripts/n14/model.jl
if os.path.exists(mp):
    x = x.merge(pd.read_csv(mp), on="hip", how="left")
else:
    x["psm_mean"] = np.nan
print(f"pairs with exact secondary ids: {len(x)} of {len(d)}")

RB = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0]
DB = [-0.1, 2, 4, 6, 8, 10, 15]
GB = [0, 6, 8, 10, 13]
x["rb"] = pd.cut(x.separation_arcsec, RB)
x["db"] = pd.cut(x.dG, DB)
x["gb"] = pd.cut(x.G1, GB)
g = x.groupby(["db", "rb", "gb"], observed=True)
t = g.agg(n=("s", "size"), s_med=("s", "median"), s_mean=("s", "mean"),
          f_lost20=("s", lambda v: float((v < 0.8).mean())),
          two_param=("astrometric_params_solved", lambda v: float((v == 3).mean())),
          s_norm=("s_norm", "mean"), model=("psm_mean", "mean")).reset_index()
t = t[t.n >= 8]
os.makedirs(OUT, exist_ok=True)
t.to_csv(os.path.join(OUT, "n14_survival.csv"), index=False, float_format="%.4g")

pd.set_option("display.width", 220)
print("\nmedian survival s by (dG, rho) [rows] and G1 bin [columns], n >= 8:")
print(t.pivot_table(index=["db", "rb"], columns="gb", values="s_med", observed=True).round(2).to_string())
print("\nmean survival, DR3 vs rung-1.5 model <p_sm> (all G1), by (dG, rho):")
a = x.groupby(["db", "rb"], observed=True).agg(n=("s", "size"), dr3=("s", "mean"), dr3_norm=("s_norm", "mean"),
                                                 G2=("phot_g_mean_mag", "median"), model=("psm_mean", "mean"))
a = a.reset_index()
for col, lo, hi in (("db", "dG_lo", "dG_hi"), ("rb", "rho_lo", "rho_hi")):   # numeric bounds, no quoted intervals
    a[lo] = a[col].apply(lambda i: i.left); a[hi] = a[col].apply(lambda i: i.right)
a.drop(columns=["db", "rb"]).to_csv(os.path.join(OUT, "n14_vs_model.csv"), index=False, float_format="%.4g")
a = a.set_index(["db", "rb"])
print(a[a.n >= 8].round(2).to_string())
# G1 contrast at fixed (dG, rho): the decisive number
w = t.pivot_table(index=["db", "rb"], columns="gb", values="s_norm", observed=True)
print("\nmean normalised survival by (dG, rho) and G1:")
print(w.round(2).to_string())
cols = list(w.columns)
if len(cols) >= 2:
    diff = (w[cols[0]] - w[cols[-1]]).dropna()
    print(f"\nmean s(G1 {cols[0]}) - s(G1 {cols[-1]}) over {len(diff)} (dG, rho) cells: "
          f"median {diff.median():+.3f}, cells with < -0.1: {(diff < -0.1).sum()}")
