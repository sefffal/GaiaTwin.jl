#!/usr/bin/env python3
"""Summary statistics of the realised test set (README "Realised mix").

    python -I summary.py <test-set dir>      -> prints Markdown tables and writes <dir>/summary.json

Indicative signal-to-noise (not a selection; GaiaTempest has none): per body, the host's photocentre semi-major axis
a_phot = a_rel ϖ |q/(1+q) − f/(1+f)| (f the G flux ratio for an unresolved luminous body, 0 if dark or resolved),
reduced by (T/P)² for P > T = 5.5 yr (only curvature survives the 5-parameter fit), times √(N_used/2) / σ_transit.
"""
import sys, json
import numpy as np, pandas as pd, pyarrow.feather as feather

d = sys.argv[1]
h = feather.read_table(f"{d}/truth/hosts.arrow").to_pandas()
c = feather.read_table(f"{d}/truth/companions.arrow").to_pandas()
s = feather.read_table(f"{d}/products/stars.arrow", columns=None).to_pandas()
cat = feather.read_table(f"{d}/products/catalogue.arrow").to_pandas()
ctru = feather.read_table(f"{d}/truth/catalogue.arrow").to_pandas()          # v2: origin/body/true_rho_mas live in truth/
cat = cat.merge(ctru[["star_id", "cand_source_id", "origin"]], on=["star_id", "cand_source_id"], how="left")
fld = feather.read_table(f"{d}/truth/field.arrow").to_pandas()
out = {}
def md(df):
    return df.to_markdown() if hasattr(df, "to_markdown") else df.to_string()

print(f"## Hosts ({len(h)})\n")
print(md(h.host_class.value_counts().rename("hosts").to_frame()))
print()
mb = pd.cut(h.mass, [0, 0.1, 0.2, 0.4, 0.6, 0.8, 1.04, 1.4, 2.1, 10])
gb = pd.cut(s.G, [-5, 6, 8, 10, 12, 13, 14, 16, 18, 19, 20, 22])
print(md(pd.concat([mb.value_counts().sort_index().rename("hosts by mass (Msun)")], axis=1)))
print()
print(md(gb.value_counts().sort_index().rename("hosts by catalogue G").to_frame()))
print()
nrv = (s.rvs_rv.apply(len) >= 2).sum()
print(f"hosts with an RV block (>= 2 single-lined RVS transits): {nrv}; with >= 1 double-lined transit: "
      f"{(s.rvs_fate.apply(lambda v: sum(1 for x in v if x == 'double')) > 0).sum()}\n")
print(f"companions per host: {h.n_comps.value_counts().sort_index().to_dict()}\n")
bodies = c[c.kind != "binary"].copy()
print("## Companions by kind\n")
print(md(bodies.kind.value_counts().rename("bodies").to_frame()))
print()
c2 = bodies.copy()
c2["logq"] = np.log10(c2.q); c2["logP_yr"] = np.log10(c2.P_days / 365.25)
print("## Companions: log q (rows) x log P [yr] (columns)\n")
print(md(pd.crosstab(pd.cut(c2.logq, [-6, -4, -3, -2, -1.5, -1, 0, 2]), pd.cut(c2.logP_yr, [-3, -1, 0, 0.74, 1, 2, 3, 5]))))
print()
print("## Separation (mean a ϖ, arcsec) and resolution\n")
# separation from the host: a sub-binary component takes its slot's outer orbit
outer = c[c["sub"] == 0].set_index(["star_id", "slot"]).sep_mas_mean
c2["sep_arcsec"] = [outer.loc[(r.star_id, r.slot)] / 1000 for _, r in c2.iterrows()]
lumc = c2[c2.luminous]
print(md(pd.crosstab(pd.cut(lumc.sep_arcsec, [0, 0.01, 0.1, 0.3, 1, 3, 10, 100, 1e4]), lumc.resolved)))
print()
print(f"luminous bodies {len(lumc)}, resolved (catalogue sources, CPM candidates) {int(lumc.resolved.sum())}, "
      f"in the host's windows {int(lumc.in_host_image.sum())}\n")
# indicative S/N
st = s.set_index("star_id")
T = 5.5
rows = []
for _, r in c2.iterrows():
    if r["sub"] > 0:
        continue
    hh = h[h.star_id == r.star_id].iloc[0]
    f = 0.0 if (not r.luminous or r.resolved) else 10 ** (-0.4 * (r.dG if np.isfinite(r.dG) else 99))
    q = r.mass / hh.mass
    aph = r.sep_mas_mean * abs(q / (1 + q) - f / (1 + f))
    Pyr = r.P_days / 365.25
    if Pyr > T:
        aph *= (T / Pyr) ** 2
    x = st.loc[r.star_id]
    nused = int(np.sum(np.asarray(x.n_ccd_used) > 0))
    sig = np.median(np.asarray(x.centroid_pos_error_al))
    rows.append(dict(star_id=r.star_id, body=r.body, kind=r.kind, snr=aph * np.sqrt(nused / 2) / sig))
sn = pd.DataFrame(rows)
best = sn.groupby("star_id").snr.max().reindex(h.star_id).fillna(0)
for thr in (3, 10, 30):
    out[f"frac_hosts_snr_gt_{thr}"] = float((best > thr).mean())
# RUWE-like: UWE over the median UWE of companion-free hosts in 1-mag G bins (DR3's normalisation is per G and colour;
# the unnormalised UWE of bright stars is several, as in DR3)
nc = h.set_index("star_id").n_comps.reindex(s.star_id).values
gbin = np.clip(np.floor(s.G.values), 3, 20)
ref = {g: np.median(s.uwe.values[(gbin == g) & (nc == 0)]) for g in np.unique(gbin) if ((gbin == g) & (nc == 0)).sum() >= 3}
norm = np.array([ref.get(g, np.nan) for g in gbin])
uwe = s.uwe.values / np.where(np.isfinite(norm), norm, 1.0)
out["frac_hosts_uwe_gt_1.4"] = float((uwe > 1.4).mean())
print("## Signals\n")
print(f"hosts with a body of indicative astrometric S/N > 3, 10, 30: {out['frac_hosts_snr_gt_3']:.3f}, "
      f"{out['frac_hosts_snr_gt_10']:.3f}, {out['frac_hosts_snr_gt_30']:.3f}; hosts with simulated RUWE-like UWE > 1.4: "
      f"{out['frac_hosts_uwe_gt_1.4']:.3f}\n")
print(md(sn.groupby("kind").snr.apply(lambda v: pd.Series({"n": len(v), "S/N>3": int((v > 3).sum()), "S/N>10": int((v > 10).sum())})).unstack()))
print()
ncand = cat.groupby("star_id").size().reindex(h.star_id).fillna(0)
out["catalogue_entries_per_star"] = {k: float(v) for k, v in zip(["p50", "p90", "p99", "max"], np.percentile(ncand, [50, 90, 99, 100]))}
print(f"catalogue entries per star (cone): median {np.median(ncand):.0f}, p90 {np.percentile(ncand, 90):.0f}, "
      f"p99 {np.percentile(ncand, 99):.0f}, max {ncand.max():.0f}; simulated resolved companions {int((cat.origin == 'companion').sum())}\n")
nfc = fld.groupby("star_id").size()
print(f"field sources in the cones (simulated as targets): {len(fld)}; in the catalogue {int(fld.in_catalogue.sum())} "
      f"({int(fld.five_param.sum())} 5p, {int((fld.in_catalogue & ~fld.five_param).sum())} 2p); kinematics borrowed (DR3 2p) "
      f"{int(fld.borrowed.sum())}; with neighbours in their windows {int((fld.n_img > 0).sum())} of the catalogued\n")
out["field"] = {"n": int(len(fld)), "in_catalogue": int(fld.in_catalogue.sum()), "five_param": int(fld.five_param.sum()),
                "borrowed": int(fld.borrowed.sum())}
out["host_image_neighbours"] = h.n_img_neighbours.value_counts().sort_index().to_dict()
print(f"host image: neighbours imaged per host {out['host_image_neighbours']}\n")
out["n_hosts"] = int(len(h)); out["n_bodies"] = int(len(bodies)); out["bodies_by_kind"] = bodies.kind.value_counts().to_dict()
out["timing_s"] = {"median": float(s.t_total_s.median()), "p90": float(s.t_total_s.quantile(0.9)), "sum_wall_h": float(s.t_total_s.sum() / 3600)}
json.dump(out, open(f"{d}/summary.json", "w"), indent=1, default=int)
