#!/usr/bin/env python3
"""Pilot validation of the v2 fidelity upgrades: v1 against v2 products for the same stars.

    python -I pilot_compare.py <v1 test-set dir> <v2 merged pilot dir>

Per star: host catalogue solution, UWE, IPD flags (v1 one random window, v2 DR4 any-window rule), image neighbours,
RVS fates and RV offsets from the true systemic+orbital velocity, catalogue entries (companions, field; 5p/2p) and,
for field entries present in both, the parallax pull against the DR3 truth.
"""
import sys
import numpy as np, pandas as pd, pyarrow.feather as feather

v1, v2 = sys.argv[1], sys.argv[2]
rd = lambda p: feather.read_table(p).to_pandas()
s2 = rd(f"{v2}/products/stars.arrow"); ids = list(s2.star_id)
s1 = rd(f"{v1}/products/stars.arrow"); s1 = s1[s1.star_id.isin(ids)].set_index("star_id")
s2 = s2.set_index("star_id")
h1 = rd(f"{v1}/truth/hosts.arrow").set_index("star_id"); h2 = rd(f"{v2}/truth/hosts.arrow").set_index("star_id")
c1 = rd(f"{v1}/products/catalogue.arrow"); c1 = c1[c1.star_id.isin(ids)]
c2 = rd(f"{v2}/products/catalogue.arrow"); t2 = rd(f"{v2}/truth/catalogue.arrow")
c2 = c2.merge(t2, on=["star_id", "cand_source_id"], how="left")
f2 = rd(f"{v2}/truth/field.arrow")
F = rd(f"{v1}/inputs/field.arrow")[["star_id", "source_id", "parallax", "parallax_error", "phot_g_mean_mag"]]

rows = []
for sid in ids:
    a, b = s1.loc[sid], s2.loc[sid]
    fate = lambda v: {k: int(sum(1 for x in v if x == k)) for k in ("rv", "rv_deblended", "double", "deblend_failed", "contaminated")}
    fa, fb = fate(a.rvs_fate), fate(b.rvs_fate)
    rows.append(dict(star=sid, G1=round(a.G, 3), G2=round(b.G, 3), plx1=round(a.plx_cat, 3), plx2=round(b.plx_cat, 3),
        dplx_sig=round((b.plx_cat - a.plx_cat) / np.sqrt(a.cov_cat[0]), 2), uwe1=round(a.uwe, 2), uwe2=round(b.uwe, 2),
        img1=int(a.n_img_neighbours) + int(a.n_img_dropped), img1_used=int(a.n_img_neighbours), img2=int(h2.loc[sid].n_img_neighbours),
        ipd1=int(np.sum(np.asarray(a.ipd) == 1)), ipd2=int(np.sum(np.asarray(b.ipd) == 1)), nccdmp=int(np.sum(np.asarray(b.n_ccd_multipeak) > 0)),
        rv1=fa["rv"] + fa["rv_deblended"], rv2=fb["rv"] + fb["rv_deblended"], dbl1=fa["double"], dbl2=fb["double"],
        cont1=fa["contaminated"] + fa["deblend_failed"], cont2=fb["contaminated"] + fb["deblend_failed"],
        grvs1=round(a.grvs, 2), grvs2=round(b.grvs, 2),
        R1=round(a.cone_radius_mas / 1e3, 1), R2=round(b.cone_radius_mas / 1e3, 1),
        cat1=int((c1.star_id == sid).sum()), cat2=int((c2.star_id == sid).sum()),
        comp1=int(((c1.star_id == sid) & (c1.origin == "companion")).sum()), comp2=int(((c2.star_id == sid) & (c2.origin == "companion")).sum()),
        t2=round(b.t_total_s, 0)))
df = pd.DataFrame(rows).set_index("star")
pd.set_option("display.width", 250)
print(df.to_string())
print()
# field entries: v2 detection/solution outcome by G; parallax pulls of v2 field entries against the DR3 truth (5p, not borrowed)
f2["Gbin"] = pd.cut(f2.G, [0, 13, 17, 19, 20, 20.5, 21, 23])
print("v2 field sources (inside the cones) by G: n, in catalogue, 5p")
print(f2.groupby("Gbin", observed=True).agg(n=("source_id", "size"), cat=("in_catalogue", "sum"), five=("five_param", "sum"),
                                           img=("n_img", lambda v: int((v > 0).sum()))).to_string())
m = c2[(c2.origin == "field") & np.isfinite(c2.plx) & ~c2.borrowed.astype(bool)].copy()
m["sig"] = [np.sqrt(np.asarray(c)[12]) for c in m["cov"]]       # (α*, δ, ϖ, μα*, μδ): index 2,2
m["pull"] = (m.plx - m.true_plx) / m.sig
print(f"\nv2 field 5p entries (truth not borrowed): {len(m)}; parallax pull mean {m.pull.mean():.3f}, sd {m.pull.std():.3f}, "
      f"robust sd {1.4826 * np.median(np.abs(m.pull - m.pull.median())):.3f}")
m1 = c1[(c1.origin == "field") & np.isfinite(c1.plx)].merge(F, left_on=["star_id", "cand_source_id"], right_on=["star_id", "source_id"])
m1["pull"] = (m1.plx - m1.parallax) / [np.sqrt(np.asarray(c)[12]) for c in m1["cov"]]
print(f"v1 field 5p entries (DR3 + DR4-sized noise): {len(m1)}; parallax pull mean {m1.pull.mean():.3f}, sd {m1.pull.std():.3f}")
sig1 = m1.groupby(pd.cut(m1.phot_g_mean_mag, [0, 17, 19, 20, 21, 23]), observed=True).apply(lambda d: np.median([np.sqrt(np.asarray(c)[12]) for c in d["cov"]]))
m["Gt"] = m.G
sig2 = m.groupby(pd.cut(m.Gt, [0, 17, 19, 20, 21, 23]), observed=True).sig.median()
print("median parallax error of field 5p entries by G, v1 (scaled DR3) / v2 (simulated):")
print(pd.concat([sig1.rename("v1"), sig2.rename("v2")], axis=1).to_string())
