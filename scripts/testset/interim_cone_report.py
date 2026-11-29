#!/usr/bin/env python3
"""Interim coverage and cone statistics of a test set, against an earlier one.

    python3 -I interim_cone_report.py <test-set dir> [<v2 reinterim stage-A csv> <v2 reinterim stage-B csv>]

Coverage: the truth parallax (truth/hosts.arrow `plx`, the system's) inside plx_interim ± k σ_int for k = 1, 2, 3,
against the Gaussian fractions (the interim is a deliberately widened sampling interim, so it should over-cover), split
by which term sets σ_int = max(min(10 σ̂ √max(χ²_red, 1), 0.5 ϖ̂), 3 σ̂, 0.1 mas); and the raw five-parameter fit's
pulls. Cones: radius, catalogue entries and field sources per cone, with the v2.1 cones of the same stars (the
reinterim reports' stored R and n_cat: stage-A stars from the stage-A report unless re-simulated in stage B)."""
import sys, csv
import numpy as np, pyarrow.feather as f

d = sys.argv[1]
S = f.read_table(f"{d}/products-v2.1/stars.arrow", columns=["star_id", "plx_5p", "plx_err_5p", "chi2red_5p", "plx_interim",
    "plx_interim_sigma", "cone_radius_mas", "rho_max_mas", "n_cat", "G"]).to_pydict()
H = f.read_table(f"{d}/truth/hosts.arrow", columns=["star_id", "plx", "host_class", "n_field_in_cone"]).to_pydict()
hp = dict(zip(H["star_id"], H["plx"])); hc = dict(zip(H["star_id"], H["host_class"])); nf = dict(zip(H["star_id"], H["n_field_in_cone"]))
ids = np.array(S["star_id"]); mu = np.array(S["plx_interim"]); sig = np.array(S["plx_interim_sigma"])
p5 = np.array(S["plx_5p"]); e5 = np.array(S["plx_err_5p"]); c2 = np.array(S["chi2red_5p"])
tru = np.array([hp[s] for s in ids])
z = (tru - mu) / sig
main = 10 * e5 * np.sqrt(np.maximum(c2, 1))
term = np.where(sig == np.minimum(main, 0.5 * p5), np.where(main <= 0.5 * p5, "10σ̂√χ²", "cap 0.5ϖ̂"), "")
term = np.where((term == "") & np.isclose(sig, 3 * e5), "floor 3σ̂", term)
term = np.where((term == "") & np.isclose(sig, 0.1), "floor 0.1 mas", term)
term = np.where(term == "", "other", term)
gauss = {1: 0.6827, 2: 0.9545, 3: 0.9973}
print(f"Interim coverage: truth parallax within plx_interim ± k σ_int ({len(ids)} stars)")
print(f"{'subset':24s} {'n':>5s}   k=1 (0.683)   k=2 (0.954)   k=3 (0.997)   outside 3σ")
def row(label, m):
    n = int(m.sum())
    if n == 0:
        return
    fr = [np.mean(np.abs(z[m]) <= k) for k in (1, 2, 3)]
    print(f"{label:24s} {n:5d}   {fr[0]:11.3f}   {fr[1]:11.3f}   {fr[2]:11.3f}   {int((np.abs(z[m]) > 3).sum()):5d}")
row("all", np.ones(len(ids), bool))
for t in ["10σ̂√χ²", "cap 0.5ϖ̂", "floor 3σ̂", "floor 0.1 mas", "other"]:
    row("σ_int = " + t, term == t)
row("χ²_red ≤ 2", c2 <= 2); row("χ²_red > 2", c2 > 2)
for cl in ["MS", "WD", "UCD", "giant"]:
    row("host " + cl, np.array([hc[s] == cl for s in ids]))
zz = (tru - p5) / e5
print(f"\nraw five-parameter fit (no inflation): |ϖ_true − ϖ̂|/σ̂ ≤ 1/2/3: {np.mean(np.abs(zz) <= 1):.3f} / "
      f"{np.mean(np.abs(zz) <= 2):.3f} / {np.mean(np.abs(zz) <= 3):.3f}; with √max(χ²_red,1): "
      f"{np.mean(np.abs(zz / np.sqrt(np.maximum(c2, 1))) <= 1):.3f} / {np.mean(np.abs(zz / np.sqrt(np.maximum(c2, 1))) <= 2):.3f} / "
      f"{np.mean(np.abs(zz / np.sqrt(np.maximum(c2, 1))) <= 3):.3f}")
print(f"σ_int / σ̂ median {np.median(sig / e5):.2f}, p10 {np.percentile(sig / e5, 10):.2f}, p90 {np.percentile(sig / e5, 90):.2f}")
worst = np.argsort(-np.abs(z))[:8]
print("largest |z|: " + ", ".join(f"{ids[i]} ({z[i]:+.2f}, {term[i]}, χ²_red {c2[i]:.3g})" for i in worst))

R = np.array(S["cone_radius_mas"]) / 1000; ncat = np.array(S["n_cat"]); nfc = np.array([nf[s] for s in ids])
pc = lambda x: " / ".join(f"{v:.4g}" for v in np.percentile(x, [50, 90, 99, 100]))
print(f"\nCones ({len(ids)} stars), median / p90 / p99 / max:")
print(f"  radius [arcsec]       {pc(R)}")
print(f"  catalogue entries     {pc(ncat)}   (total {ncat.sum():,})")
print(f"  field sources in cone {pc(nfc)}   (total {nfc.sum():,})")
print(f"  σ_int [mas]           {pc(sig)}")
if len(sys.argv) >= 4:
    old = {}
    for path in sys.argv[2:4]:                       # stage A first, then stage B overrides
        for r in csv.DictReader(open(path)):
            old[int(r["star_id"])] = (float(r["R_old_arcsec"]), float(r["n_cat_old"]), float(r["sigma_old"]))
    m = np.array([s in old for s in ids])
    Ro = np.array([old[s][0] for s in ids[m]]); no = np.array([old[s][1] for s in ids[m]]); so = np.array([old[s][2] for s in ids[m]])
    print(f"\nv2.1 cones of the same {m.sum()} stars (stored R and n_cat, products-v2.1 + stage B):")
    print(f"  radius [arcsec]       {pc(Ro)}")
    print(f"  catalogue entries     {pc(no)}   (total {no.sum():,.0f})")
    print(f"  σ_int [mas]           {pc(so)}")
    r = R[m] / Ro
    print(f"  v3/v2.1 radius ratio: median {np.median(r):.3f}, p10 {np.percentile(r, 10):.3f}, p90 {np.percentile(r, 90):.3f}; "
          f"larger in v3: {(r > 1.0001).sum()}, smaller: {(r < 0.9999).sum()}, equal: {((r >= 0.9999) & (r <= 1.0001)).sum()}")
