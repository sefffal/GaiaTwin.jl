#!/usr/bin/env python3
"""Prepare the DR3 regression suite: data files (not committed) and targets (committed).

Usage:
  python3 prepare.py <GaiaTempest fwdmodel dir> <out data dir>

Reads thread B's calibration products (GaiaTempest fwdmodel/{data,calib}) and the
Paper II contrast-curve sidecar, and writes
  <out>/scanlaw_dr3.arrow     per-transit DR3-window scan law (source_id, jd, psi, parallax_factor_al)
  <out>/ipd_sample.arrow      ORB6 + DR3-pair + isolated sample with DR3 ipd_frac_multi_peak
  <out>/ueva_sample.arrow     ORB6 + DR3-pair sample with the observed DR3 UEVA and mu_single
  <out>/orb6_resolved_sample.arrow  ORB6 pairs with the DR3 resolved-as-separate flag
  <out>/iso_sample.arrow      isolated controls (AGIS exclusion base rate)
All samples carry dG_mist / q_mist (mist_dg.py; E1).
and, in this directory's targets/ (committed, small):
  ipd_frac_dr3.csv            binned DR3 ipd_frac_multi_peak and the v1 Python model
  ueva_dr3.csv                binned median log10 UEVA excess: DR3 observed and v1 Python model
  paper2_sep50.csv            Paper II sep50 and the v1 Python held-out prediction
  paper2_primaries.csv        the primaries of each Paper II bin (as predict_contrast.py picks them)
"""
import os, sys
import numpy as np, pandas as pd
import pyarrow as pa, pyarrow.feather as feather

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mist_dg import add_mist_dg  # noqa: E402

FW, OUT = sys.argv[1], sys.argv[2]
TG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "targets")
MIST = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data", "scene", "mist_ms_feh0.csv")
SIDE = os.path.join(os.environ["GAIATWIN_PROJECT"], "gaia/hip-jun26/sidecars/contrast_sensitivity")
os.makedirs(OUT, exist_ok=True); os.makedirs(TG, exist_ok=True)

GB = [(-0.1, 1.0), (1.0, 2.5), (2.5, 4.0), (4.0, 7.0)]
ORBIT = ["P_yr", "a_arcsec", "ecc", "inc_deg", "Omega_deg", "omega_deg", "T_yr"]


def write_arrow(df, path):
    feather.write_feather(pa.Table.from_pandas(df.reset_index(drop=True), preserve_index=False), path,
                          compression="uncompressed")


def common_cols(d):
    d = d.copy()
    d["rho"] = np.where(d.kind == "orb6", d.rho2016_mas / 1e3, d.separation_arcsec)
    for c in ORBIT + ["dE_mas", "dN_mas"]:
        d[c] = d[c].astype(float) if c in d else np.nan
    d["G"] = d.phot_g_mean_mag_dr3.astype(float)
    d["dG"] = d.dG.astype(float)
    d["gaia_source_id"] = d.gaia_source_id.astype("int64")
    d["dmag"] = d.dmag.astype(float) if "dmag" in d else d.dG
    d["dmag"] = d.dmag.fillna(d.dG)
    d["dr3_resolved"] = d.dr3_resolved.astype("boolean").fillna(False).astype(bool) if "dr3_resolved" in d else False
    return add_mist_dg(d, MIST)       # dG_mist, q_mist, dG_mist_ok (E1)


# ---- DR3 photometry of the primaries (C*, BP-RP) from the archive pull (R6, X2)
HIPDR3 = pd.read_parquet(os.path.join(FW, "data", "hip_dr3_ipd.parquet"),
                         columns=["source_id", "phot_bp_rp_excess_factor", "bp_rp", "phot_g_mean_mag"])
HIPDR3 = HIPDR3.rename(columns={"source_id": "gaia_source_id", "phot_bp_rp_excess_factor": "excess_dr3",
                                "bp_rp": "bp_rp_arch"}).drop_duplicates("gaia_source_id")

# ---- scan law
sl = feather.read_table(os.path.join(FW, "data", "hip_epochs_dr3.feather"),
                        columns=["source_id", "jd", "psi", "parallax_factor_al"])
feather.write_feather(sl, os.path.join(OUT, "scanlaw_dr3.arrow"), compression="uncompressed")

# ---- ipd_frac sample (the fit sample of fit_ipd.py, with its v1 predictions)
d = common_cols(pd.read_parquet(os.path.join(FW, "calib", "ipd_fit_pred.parquet")))
MIST_COLS = ["dG_mist", "q_mist", "dG_mist_ok"]
d = d.merge(HIPDR3[["gaia_source_id", "excess_dr3", "bp_rp_arch"]], on="gaia_source_id", how="left")
d["parallax"] = d.parallax.astype(float)
cols = ["kind", "gaia_source_id", "G", "dG", "rho", "dE_mas", "dN_mas", *ORBIT,
        "astrometric_n_obs_al", "ipd_frac_multi_peak", "mp_pct", *MIST_COLS, "parallax", "excess_dr3", "bp_rp_arch"]
write_arrow(d[cols], os.path.join(OUT, "ipd_sample.arrow"))
edges = np.geomspace(0.02, 3.0, 22)
rows = []
for g0, g1 in GB:
    for kind in ("orb6", "pair"):
        t = d[(d.kind == kind) & (d.dG > g0) & (d.dG <= g1)]
        idx = np.digitize(t.rho.values, edges) - 1
        for i in range(len(edges) - 1):
            s = t[idx == i]
            if len(s) < 4:
                continue
            rows.append(dict(dG_lo=g0, dG_hi=g1, kind=kind, rho_lo=edges[i], rho_hi=edges[i + 1], n=len(s),
                             dr3_mean=s.ipd_frac_multi_peak.mean(),
                             dr3_sem=s.ipd_frac_multi_peak.std() / np.sqrt(len(s)),
                             v1py_mean=s.mp_pct.mean()))
iso = d[d.kind == "isolated"]
rows.append(dict(dG_lo=np.nan, dG_hi=np.nan, kind="isolated", rho_lo=np.nan, rho_hi=np.nan, n=len(iso),
                 dr3_mean=iso.ipd_frac_multi_peak.mean(), dr3_sem=iso.ipd_frac_multi_peak.std() / np.sqrt(len(iso)),
                 v1py_mean=0.0))
pd.DataFrame(rows).to_csv(os.path.join(TG, "ipd_frac_dr3.csv"), index=False, float_format="%.6g")

# ---- UEVA sample (validate_ueva.py)
u = common_cols(pd.read_parquet(os.path.join(FW, "calib", "ueva_pred.parquet")))
cols = ["kind", "gaia_source_id", "G", "dG", "rho", "dE_mas", "dN_mas", *ORBIT,
        "astrometric_n_good_obs_al_dr3", "astrometric_matched_transits_dr3",
        "ueva_obs", "mu_single", "ex_blend", "ex_photo", *MIST_COLS,
        "astrometric_n_obs_al", "sig_AL", "sig_att_radec", "sig_cal"]
write_arrow(u[cols], os.path.join(OUT, "ueva_sample.arrow"))
u["obs_ex"] = u.ueva_obs - u.mu_single
edges = np.geomspace(0.02, 3.0, 18)
rows = []
for g0, g1 in GB:
    t = u[(u.dG > g0) & (u.dG <= g1)]
    idx = np.digitize(t.rho.values, edges) - 1
    for i in range(len(edges) - 1):
        s = t[idx == i]
        if len(s) < 4:
            continue
        lg = lambda c: float(np.nanmedian(np.log10(np.clip(s[c].values, 1e-6, None))))
        rows.append(dict(dG_lo=g0, dG_hi=g1, rho_lo=edges[i], rho_hi=edges[i + 1], n=len(s),
                         dr3_med_log=lg("obs_ex"), v1py_med_log=lg("ex_blend"), photo_med_log=lg("ex_photo")))
pd.DataFrame(rows).to_csv(os.path.join(TG, "ueva_dr3.csv"), index=False, float_format="%.6g")

# ---- isolated controls (no neighbour within 10"): AGIS exclusion base rate (R4, E2)
iso = pd.read_parquet(os.path.join(FW, "data", "dr3pair_sample.parquet"))
iso = iso[iso.kind == "isolated"].copy()
iso["G"] = iso.phot_g_mean_mag_dr3.astype(float); iso["gaia_source_id"] = iso.gaia_source_id.astype("int64")
write_arrow(iso[["gaia_source_id", "G", "astrometric_n_obs_al", "astrometric_n_good_obs_al_dr3",
                 "astrometric_matched_transits_dr3", "sig_AL", "sig_att_radec", "sig_cal"]],
            os.path.join(OUT, "iso_sample.arrow"))

# ---- ORB6 resolved-as-separate sample (fit_sm.py: rho_2016 0.05-6")
o = pd.read_parquet(os.path.join(FW, "data", "orb6_sample.parquet")); o["kind"] = "orb6"; o["dG"] = o.dmag; o["separation_arcsec"] = np.nan
o = common_cols(o)
o = o[(o.rho >= 0.05) & (o.rho <= 6.0)]
write_arrow(o[["kind", "gaia_source_id", "G", "dG", "rho", *ORBIT, "dr3_resolved", *MIST_COLS]],
            os.path.join(OUT, "orb6_resolved_sample.arrow"))

# ---- Paper II contrast curves
rows = []
pred = pd.read_csv(os.path.join(FW, "calib", "contrast_pred_thresholds.csv"))
for b in ("bright", "mid", "faint"):
    ref = pd.read_csv(os.path.join(SIDE, f"contrast_sensitivity_{b}_model_thresholds.csv"))
    pb = pred[pred.bin == b].set_index("dmag")
    for _, r in ref.iterrows():
        if r.dmag in pb.index:
            rows.append(dict(bin=b, dG=r.dmag, paper2_sep50=r.sep_50pct, v1py_sep50=pb.loc[r.dmag, "sep_50pct"]))
pd.DataFrame(rows).to_csv(os.path.join(TG, "paper2_sep50.csv"), index=False, float_format="%.6g")

cat = pd.read_parquet(os.path.join(FW, "data", "g23h_hip_dr3.parquet"))
rng = np.random.default_rng(5)       # predict_contrast.py's selection
have = set(sl.column("source_id").to_numpy())
rows = []
for b, (g0, g1) in dict(bright=(0, 6), mid=(6, 9), faint=(9, 12)).items():
    tg = cat[(cat.phot_g_mean_mag_dr3 >= g0) & (cat.phot_g_mean_mag_dr3 < g1)]
    tg = tg.iloc[rng.permutation(len(tg))[:120]]
    tg = tg[tg.gaia_source_id.astype("int64").isin(have)].head(60)
    for G, s in zip(tg.phot_g_mean_mag_dr3, tg.gaia_source_id.astype("int64")):
        rows.append(dict(bin=b, G=float(G), gaia_source_id=int(s)))
pd.DataFrame(rows).to_csv(os.path.join(TG, "paper2_primaries.csv"), index=False)
print("wrote", OUT, "and", TG)
