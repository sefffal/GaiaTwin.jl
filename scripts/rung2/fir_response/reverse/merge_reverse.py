#!/usr/bin/env python3
"""Add the reverse response columns (reverse_sweep.jl) to the base table: c_frac_rev and p_mp_transit_rev on the
table's full grid, multilinear in (G, dG, |rho_al|, |rho_ac|) between the subgrid's nodes (every subgrid node is a
node of the table's axes).

Per (G, dG) plane of the subgrid, before interpolation:
  - a cell where every transit lost the fainter star's window (n_kept = 0) has no conditional value; it takes the
    value of the nearest cell with kept transits (in (rho_al, rho_ac)), so that interpolation next to the loss region
    does not pull towards 0 (GaiaTempest applies the loss itself, through its conflict box);
  - the rho_al = 0 row takes the rho_al = 20 mas row's fraction (the shift c * rho_al is 0 there whatever c is; the
    photocentre convention 1/(1+f) of the sweep would make the interpolated shift up to 10 mas at rho_al < 20 mas
    where the fainter star is resolved across scan).
After interpolation both columns are 0 where the fainter star is fainter than G 21.5 (never windowed, as g_frac_rev).

Check: the sweep's own g_frac_rev, interpolated the same way, against the base table's full-grid g_frac_rev. At the
subgrid's nodes the two differ by Monte Carlo noise alone (independent seeds); off the nodes by noise plus the
interpolation error, which is reported as sqrt(rms_off^2 - rms_on^2) and written into the metadata.

Usage: merge_reverse.py <base table.arrow> <reverse piece dir> <out.arrow>"""
import sys, glob, json, numpy as np, pyarrow as pa, pyarrow.ipc as ipc
from scipy.spatial import cKDTree
from scipy.interpolate import RegularGridInterpolator

base_p, rev_d, out_p = sys.argv[1:4]
G_REV_MAX = 21.5
t = ipc.open_file(base_p).read_all()
meta = {k.decode(): v.decode() for k, v in t.schema.metadata.items()}
G_AX = np.unique(t["G"].to_numpy()); DG_AX = np.unique(t["dG"].to_numpy())
RAL = np.unique(t["rho_al"].to_numpy().astype(float)); RAC = np.unique(t["rho_ac"].to_numpy().astype(float))
sh = (len(G_AX), len(DG_AX), len(RAL), len(RAC))

files = sorted(glob.glob(rev_d + "/rev_G??_c??.arrow"))
if not files: sys.exit("no reverse pieces")
ps = [ipc.open_file(f).read_all() for f in files]
m0 = {k.decode(): v.decode() for k, v in ps[0].schema.metadata.items()}
for f, p in zip(files, ps):
    m = {k.decode(): v.decode() for k, v in p.schema.metadata.items()}
    for k in ("params", "export_commit", "axes", "ntransit_per_fov", "sed_source"):
        if m[k] != m0[k]: sys.exit(f"{f}: metadata {k} differs from {files[0]}")
ax = json.loads(m0["axes"]); SG, SD, SA, SC = (np.array(ax[k], float) for k in ("G", "dG", "rho_al", "rho_ac"))
for a, b, nm in ((SG, G_AX, "G"), (SD, DG_AX, "dG"), (SA, RAL, "rho_al"), (SC, RAC, "rho_ac")):
    if not np.all(np.isin(a, b)): sys.exit(f"subgrid {nm} nodes are not all table nodes")
    # (G may stop at G 21.5: every cell of a brighter star fainter than that is 0)
    if a[0] != b[0] or (a[-1] != b[-1] and not (nm == "G" and a[-1] >= G_REV_MAX)):
        sys.exit(f"subgrid {nm} does not span the table's axis")
ssh = (len(SG), len(SD), len(SA), len(SC))
S = {c: np.full(ssh, np.nan) for c in ("c_frac_rev", "p_mp_rev", "n_kept", "g_frac_rev")}
for p in ps:
    G = p["G"].to_numpy(); dG = p["dG"].to_numpy(); ra = p["rho_al"].to_numpy(); rc = p["rho_ac"].to_numpy()
    idx = (np.searchsorted(SG, G), np.searchsorted(SD, dG), np.searchsorted(SA, ra), np.searchsorted(SC, rc))
    for c in S:
        if np.any(np.isfinite(S[c][idx])): sys.exit(f"a subgrid cell appears twice ({c})")
        S[c][idx] = p[c].to_numpy()
if any(np.isnan(v).any() for v in S.values()):
    sys.exit(f"{int(np.isnan(S['c_frac_rev']).sum())} subgrid cells missing")
nt = 2 * int(m0["ntransit_per_fov"])
lost_all = S["n_kept"] == 0
print(f"subgrid {ssh}: {lost_all.mean():.3f} of the cells lost every transit; "
      f"{np.mean((S['n_kept'] > 0) & (S['n_kept'] < nt / 4)):.3f} kept fewer than a quarter")
# nearest kept cell per (G, dG) plane
AA, CC = np.meshgrid(SA, SC, indexing="ij")
pts = np.column_stack([AA.ravel(), CC.ravel()])
for i in range(ssh[0]):
    for j in range(ssh[1]):
        L = lost_all[i, j].ravel()
        if L.all():
            for c in ("c_frac_rev", "p_mp_rev", "g_frac_rev"): S[c][i, j] = 0.0
            continue
        if not L.any(): continue
        _, k = cKDTree(pts[~L]).query(pts[L])
        for c in ("c_frac_rev", "p_mp_rev", "g_frac_rev"):
            v = S[c][i, j].ravel(); v[L] = v[~L][k]; S[c][i, j] = v.reshape(len(SA), len(SC))
S["c_frac_rev"][:, :, 0, :] = S["c_frac_rev"][:, :, 1, :]

def onfull(V):
    f = RegularGridInterpolator((SG, SD, SA, SC), V, method="linear")
    Gg, Dg, Ag, Cg = np.meshgrid(G_AX, DG_AX, RAL, RAC, indexing="ij")
    out = f(np.column_stack([np.minimum(Gg.ravel(), SG[-1]), Dg.ravel(), Ag.ravel(), Cg.ravel()])).reshape(sh)
    out[(Gg + Dg) > G_REV_MAX] = 0.0
    return out

cr = onfull(S["c_frac_rev"]); pr = np.clip(onfull(S["p_mp_rev"]), 0.0, 1.0); gr = onfull(S["g_frac_rev"])
# the interpolation check on g_frac_rev
gb = t["g_frac_rev"].to_numpy().astype(float).reshape(sh)
onG = np.isin(G_AX, SG)[:, None, None, None]; onD = np.isin(DG_AX, SD)[None, :, None, None]
onA = np.isin(RAL, SA)[None, None, :, None]; onC = np.isin(RAC, SC)[None, None, None, :]
on = np.broadcast_to(onG & onD & onA & onC, sh)
# cells the full grid kept (g_frac_rev != 0: some transit not lost) with physical values in both (|g| <= 1; both runs
# have outliers up to ~1e3 at saturated G 2-6, a few thousand cells, which would dominate a mean square)
Gg4 = np.broadcast_to(G_AX[:, None, None, None], sh); Dg4 = np.broadcast_to(DG_AX[None, :, None, None], sh)
use = (gb != 0) & (np.abs(gb) <= 1) & (np.abs(gr) <= 1) & (Gg4 + Dg4 <= G_REV_MAX)
d = gr - gb
def st(k):
    x = np.abs(d[k]); return np.sqrt(np.mean(x ** 2)), np.median(x), np.percentile(x, 90)
r_on, m_on, p_on = st(on & use); r_off, m_off, p_off = st(~on & use)
interp_err = np.sqrt(max(r_off ** 2 - r_on ** 2, 0.0))
lines = [f"g_frac_rev, subgrid interpolated vs full grid (cells with kept transits, |g| <= 1): rms / median / 90% of "
         f"|difference| at subgrid nodes {r_on:.4f} / {m_on:.4f} / {p_on:.4f} (Monte Carlo alone), off nodes {r_off:.4f} / "
         f"{m_off:.4f} / {p_off:.4f}; interpolation error (rms) {interp_err:.4f}; median |g_frac_rev| {np.median(np.abs(gb[use])):.4f}"]
for lo, hi in ((2, 6), (6, 13), (13, 22)):
    k = (Gg4 >= lo) & (Gg4 < hi)
    a_ = st(on & use & k); b_ = st(~on & use & k)
    lines.append(f"  G {lo}-{hi}: on nodes rms {a_[0]:.4f} median {a_[1]:.4f}; off nodes rms {b_[0]:.4f} median {b_[1]:.4f}; "
                 f"median |g| {np.median(np.abs(gb[use & k])):.4f}")
print("\n".join(lines))
cols = {c: t[c] for c in t.schema.names}
cols["c_frac_rev"] = pa.array(cr.ravel().astype(np.float32)); cols["p_mp_transit_rev"] = pa.array(pr.ravel().astype(np.float32))
out = pa.table(cols)
meta.update({
    "reverse_model": "c_frac_rev: the fainter star's own-window IPD centroid offset towards the brighter star / rho_al (noise-cancelled), "
                     "p_mp_transit_rev: its window's per-transit multi-peak probability, both over the transits on which the fainter "
                     "star's window is not lost to the brighter's (window priority); G the BRIGHTER star (the table's primary), base colour "
                     "5800 K / 5800 K; 0 for a fainter star beyond G 21.5",
    "reverse_subgrid": json.dumps({"G": SG.tolist(), "dG": SD.tolist(), "rho_al": SA.tolist(), "rho_ac": SC.tolist()}),
    "reverse_ntransit_per_fov": m0["ntransit_per_fov"], "reverse_export_commit": m0["export_commit"],
    "reverse_approximations": "coarse subgrid (scripts/rung2/fir_response/reverse/) interpolated multilinearly onto the table's grid; "
                              "cells with every transit lost take the nearest kept cell's value; the rho_al = 0 row the 20 mas row's fraction; "
                              "pooled over the fields of view; base colour only. " + lines[0],
    "table_version": meta["table_version"] + "/rev1"})
out = out.replace_schema_metadata(meta)
with ipc.new_file(out_p, out.schema, options=ipc.IpcWriteOptions(compression="zstd")) as w:
    w.write_table(out)
print(f"wrote {out_p}: {out.num_rows} rows, version {meta['table_version']}")
