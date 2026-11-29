#!/usr/bin/env python3
"""Faint companions of bright stars, with their observed DR3 UEVA (target W1).

Usage: python3 build_faint_sample.py <GAIATWIN_DATA dir> <G23H joint catalogue .arrow>

For every bright regression-sample primary (ipd_sample / ueva_sample / pairs_n14),
every G23H source within 10" that is FAINTER is a faint target: its UEVA excess
(G23H ueva_observed − ueva_single, mas²) is the observable, against the separation,
ΔG = G_bright − G_faint (< 0) and the bright star's G. A random set of G23H sources
with no neighbour brighter than G_faint within 10" serves as the isolated control at
the same G. Writes <dir>/faint_sample.arrow and <dir>/faint_controls.arrow.
"""
import os, sys
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.ipc as ipc, pyarrow.feather as feather
from scipy.spatial import cKDTree

D, CAT = sys.argv[1], sys.argv[2]
cols = ["gaia_source_id", "ra", "dec", "phot_g_mean_mag_dr3", "astrometric_chi2_al_dr3",
        "astrometric_n_good_obs_al_dr3", "astrometric_matched_transits_dr3", "sig_AL", "sig_att_radec", "sig_cal",
        "ruwe_dr3", "astrometric_params_solved_dr3"]
t = ipc.open_file(pa.memory_map(CAT, "r")).read_all().select(cols).to_pandas()   # mmap: only these columns are paged in
t = t[np.isfinite(t.ra) & np.isfinite(t.dec) & np.isfinite(t.phot_g_mean_mag_dr3)].reset_index(drop=True)
print(len(t), "catalogue rows")

def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]

ids = set()
for f in ("ipd_sample.arrow", "ueva_sample.arrow", "pairs_n14.arrow"):
    ids |= set(feather.read_table(os.path.join(D, f), columns=["gaia_source_id"]).column(0).to_pylist())
P = t[t.gaia_source_id.isin(ids)].reset_index(drop=True)
print(len(P), "bright primaries found in the catalogue")
X = unit(t.ra.values, t.dec.values)
tree = cKDTree(X)
r10 = 2 * np.sin(np.radians(10 / 3600) / 2)
nb = tree.query_ball_point(unit(P.ra.values, P.dec.values), r10)

def ueva(d):
    N, NF = d.astrometric_n_good_obs_al_dr3.astype(float), d.astrometric_matched_transits_dr3.astype(float)
    sAL, satt, scal = d.sig_AL.astype(float), d.sig_att_radec.astype(float), d.sig_cal.astype(float)
    obs = d.astrometric_chi2_al_dr3 / (N - 5) * (satt ** 2 + sAL ** 2)
    mu = N / NF / (N - 5) * ((NF - 5) * scal ** 2 + NF * sAL ** 2)
    return obs, mu

# Source ids are read from the int64 columns, never from a row: `t.iloc[j]` makes a float64 Series of a
# mixed-type frame, which rounds 19-digit ids to the nearest float64 (the bug in the first build, 2026-11).
tid = t.gaia_source_id.to_numpy(np.int64)
pid = P.gaia_source_id.to_numpy(np.int64)
rows = []
for k, lst in enumerate(nb):
    p = P.iloc[k]
    for j in lst:
        s = t.iloc[j]
        if tid[j] == pid[k] or s.phot_g_mean_mag_dr3 <= p.phot_g_mean_mag_dr3:
            continue
        cosd = np.cos(np.radians(p.dec))
        dE = (s.ra - p.ra) * cosd * 3.6e6; dN = (s.dec - p.dec) * 3.6e6      # faint relative to bright, mas
        rows.append(dict(gaia_source_id=int(tid[j]), bright_source_id=int(pid[k]),
                         G=s.phot_g_mean_mag_dr3, G_bright=p.phot_g_mean_mag_dr3,
                         dG=p.phot_g_mean_mag_dr3 - s.phot_g_mean_mag_dr3,
                         rho=np.hypot(dE, dN) / 1e3, dE_nb_mas=-dE, dN_nb_mas=-dN,   # bright relative to faint
                         **{c: s[c] for c in cols[4:]}))
F = pd.DataFrame(rows)
F["ueva_obs"], F["mu_single"] = ueva(F)
F["gaia_source_id"] = F.gaia_source_id.astype("int64"); F["bright_source_id"] = F.bright_source_id.astype("int64")
feather.write_feather(pa.Table.from_pandas(F, preserve_index=False), os.path.join(D, "faint_sample.arrow"),
                      compression="uncompressed")
print(len(F), "faint targets;", F.rho.describe().to_string())
# isolated controls at matching G: random catalogue sources with no brighter neighbour within 10"
rng = np.random.default_rng(1)
cand = rng.choice(len(t), 400000, replace=False)
G = t.phot_g_mean_mag_dr3.values
keep = []
for j, lst in zip(cand, tree.query_ball_point(X[cand], r10)):
    if all(G[i] > G[j] for i in lst if i != j):
        keep.append(j)
C = t.iloc[keep].copy()
C = C[(C.phot_g_mean_mag_dr3 >= F.G.min() - 0.5) & (C.phot_g_mean_mag_dr3 <= F.G.max() + 0.5)]
C["ueva_obs"], C["mu_single"] = ueva(C)
C["gaia_source_id"] = C.gaia_source_id.astype("int64")
feather.write_feather(pa.Table.from_pandas(C.reset_index(drop=True), preserve_index=False),
                      os.path.join(D, "faint_controls.arrow"), compression="uncompressed")
print(len(C), "controls")
