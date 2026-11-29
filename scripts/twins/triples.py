#!/usr/bin/env python3
"""Twins (F3) hierarchical-triple split.

Is the DR3 UEVA excess of ORB6 near-equal pairs astrophysical (unseen inner
companions in hierarchical triples) rather than instrumental? Each pair is
flagged by:
  (1) dynamical vs photometric mass: M_dyn = (a/plx)^3 / P^2 from the ORB6 orbit
      and the parallax, against the MIST mass of the two visible components at
      their dG; flagged when ln(M_dyn/M_phot) > max(2 sigma, ln 1.25), sigma from
      the parallax error and an ORB6-grade orbit error;
  (2) known inner subsystems: SB9 (by HIP), Gaia DR3 non_single_star > 0,
      and Tokovinin's MSC when reachable (--msc <csv with HIP column>);
  (3) DR3 RV evidence: rv_chisq_pvalue < 0.01 (weaker).
Prediction: astrophysical -> the excess drops in the clean set and rises in
the flagged one; instrumental -> the same in both. The model (rung2_ref) excess
per star comes from scripts/twins/dump_twins.jl.

Usage: python3 triples.py <GaiaTempest fwdmodel dir> <GAIATWIN_DATA dir> <repo> [--msc file]
"""
import os
import io, os, sys, time
import numpy as np, pandas as pd, requests

FW, D, REPO = sys.argv[1:4]
MSC = sys.argv[sys.argv.index("--msc") + 1] if "--msc" in sys.argv else None
rng = np.random.default_rng(1)

tw = pd.read_csv(os.path.join(D, "twins_model_excess.csv"))
o = pd.read_parquet(os.path.join(FW, "data", "orb6_sample.parquet"))
o["rho"] = o.rho2016_mas / 1e3
# one ORB6 row per source: the one whose 2016 separation the sample used
tw = tw.merge(o, on="gaia_source_id", suffixes=("", "_o"))
tw = tw.loc[(tw.rho - tw.rho_o).abs() < 1e-6].drop_duplicates("gaia_source_id")

# ---- parallax errors (DR3), read-only archive query
cache = os.path.join(D, "twins_parallax_error.csv")
if os.path.exists(cache):
    pe = pd.read_csv(cache)
else:
    ids = ",".join(str(int(i)) for i in tw.gaia_source_id)
    q = f"SELECT source_id, parallax_error FROM gaiadr3.gaia_source WHERE source_id IN ({ids})"
    for k in range(8):
        r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync",
                          data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=300)
        if r.ok and r.text.startswith("source_id"):
            break
        time.sleep(15 * (k + 1))
    pe = pd.read_csv(io.StringIO(r.text)).rename(columns={"source_id": "gaia_source_id"})
    pe.to_csv(cache, index=False)
tw = tw.merge(pe, on="gaia_source_id", how="left")

# ---- (1) dynamical vs photometric mass
ms = pd.read_csv(os.path.join(REPO, "data", "scene", "mist_ms_feh0.csv"))
lm_of_MG = lambda mg: np.interp(mg, ms.MG.values[::-1], ms.log_mass.values[::-1], left=np.nan, right=np.nan)
f = 10 ** (-0.4 * tw.dG_mist)
G1 = np.where(tw.dr3_resolved.fillna(False).astype(bool), tw.G, tw.G + 2.5 * np.log10(1 + f))
mu = -5 * np.log10(tw.parallax / 100)
m1, m2 = 10 ** lm_of_MG(G1 - mu), 10 ** lm_of_MG(G1 + tw.dG_mist - mu)
tw["M_phot"] = m1 + m2
tw["M_dyn"] = (tw.a_arcsec / (tw.parallax / 1e3)) ** 3 / tw.P_yr ** 2
grade_sig = {1: 0.05, 2: 0.10, 3: 0.20, 4: 0.35, 5: 0.50, 8: 0.5, 9: 0.5}     # ln M_dyn from the orbit
tw["sig_lnM"] = np.sqrt((3 * tw.parallax_error / tw.parallax) ** 2 + tw.grade.map(grade_sig).fillna(0.5) ** 2)
tw["lnratio"] = np.log(tw.M_dyn / tw.M_phot)
tw["F_mass"] = tw.lnratio > np.maximum(2 * tw.sig_lnM, np.log(1.25))
tw["F_mass_deficit"] = tw.lnratio < -np.maximum(2 * tw.sig_lnM, np.log(1.25))   # bad orbit or parallax

# ---- (2) catalogues
sb9 = pd.read_csv(os.path.join(os.environ["GAIATWIN_PROJECT"], "gaia/hip-jun26/external-catalogs/sb9/sb9_main.csv"), usecols=["HIP"])
tw["F_sb9"] = tw.hip.isin(set(sb9.HIP.dropna().astype(int)))
nss = pd.read_parquet(os.path.join(FW, "data", "hip_dr3_ipd.parquet"), columns=["source_id", "non_single_star"])
tw["F_nss"] = tw.gaia_source_id.isin(set(nss.loc[nss.non_single_star.fillna(0) > 0, "source_id"].astype("int64")))
if MSC:
    msc = pd.read_csv(MSC)
    tw["F_msc"] = tw.hip.isin(set(msc.HIP.dropna().astype(int)))
else:
    tw["F_msc"] = False

# ---- (3) DR3 RV evidence
import pyarrow.feather as feather
rv = feather.read_table(os.path.join(D, "rv_dr3.arrow")).to_pandas()[["gaia_source_id", "rv_chisq_pvalue", "rv_amplitude_robust"]]
tw = tw.merge(rv, on="gaia_source_id", how="left")
tw["F_rv"] = tw.rv_chisq_pvalue < 0.01

# ---- v27 equal-flux failures
bf = pd.read_parquet(os.path.join(os.environ["GAIATWIN_PROJECT"], "gaia/hip-jun26/badfits/badfits_table_v27.parquet"),
                     columns=["gaia_id", "bad", "cause2"])
bf = bf.rename(columns={"gaia_id": "gaia_source_id"}); bf["gaia_source_id"] = bf.gaia_source_id.astype("int64")
tw = tw.merge(bf, on="gaia_source_id", how="left")
tw["v27_bad"] = tw.bad.astype("boolean").fillna(False).astype(bool)

flags = ["F_mass", "F_sb9", "F_nss", "F_msc", "F_rv"]
tw["F_any"] = tw[flags].any(axis=1)
tw["F_strong"] = tw[["F_mass", "F_sb9", "F_nss", "F_msc"]].any(axis=1)
lg = lambda x: np.log10(np.clip(x, 1e-6, None))
tw["lobs"], tw["lmod"] = lg(tw.obs_excess), lg(tw.model_excess)


def med_ci(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    if len(v) < 3: return np.nan, np.nan, len(v)
    b = [np.median(rng.choice(v, len(v))) for _ in range(2000)]
    return np.median(v), np.std(b), len(v)


rows = []
for rlab, rsel in (("rho<0.1", tw.rho < 0.1), ("0.1<=rho<0.5", (tw.rho >= 0.1) & (tw.rho < 0.5))):
    for dlab, dsel in (("dG<0.75", tw.dG_orb6 < 0.75), ("dG<1", tw.dG_orb6 < 1.0)):
        base = tw[rsel & dsel]
        for fl in ["F_any", "F_strong"] + flags:
            for val in (False, True):
                s = base[base[fl] == val]
                mo, eo, n = med_ci(s.lobs); mm, em, _ = med_ci(s.lmod)
                rows.append(dict(rho=rlab, dG=dlab, flag=fl, flagged=val, n=n, obs_med=mo, obs_err=eo,
                                 model_med=mm, model_err=em, v27_bad_frac=s.v27_bad.mean() if len(s) else np.nan))
res = pd.DataFrame(rows)
os.makedirs(os.path.join(REPO, "test", "regression", "out"), exist_ok=True)
res.to_csv(os.path.join(REPO, "test", "regression", "out", "twins_triples.csv"), index=False, float_format="%.3f")
tw[["gaia_source_id", "hip", "rho", "dG_orb6", "G", "grade", "M_dyn", "M_phot", "lnratio", "sig_lnM", *flags,
    "F_mass_deficit", "v27_bad", "lobs", "lmod"]].to_csv(os.path.join(D, "twins_flags.csv"), index=False, float_format="%.4g")
pd.set_option("display.width", 220)
b = tw[(tw.rho < 0.1) & (tw.dG_orb6 < 0.75)]
print(f"twins rho<0.1, dG<0.75: n={len(b)}; flagged fractions:",
      {f: round(b[f].mean(), 3) for f in flags + ["F_any", "F_strong", "F_mass_deficit"]})
print(res[(res.flag.isin(["F_any", "F_strong", "F_mass", "F_rv"]))].round(2).to_string())
