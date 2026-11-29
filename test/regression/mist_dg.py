"""ΔV → ΔG and q for ORB6 calibration pairs from the MIST main sequence.

The ORB6 magnitudes are (mostly) V. Red companions are brighter in G than ΔV
implies, and rung 1 was fitted at ΔG = ΔV. Here both components are placed on
the solar-metallicity MIST main sequence (data/scene/mist_ms_feh0.csv) so that
  * M_V2 − M_V1 = ΔV, and
  * the DR3 G of the primary source matches: the blend of both components when
    DR3 did not resolve the pair, the primary alone when it did,
then ΔG = M_G2 − M_G1 and q = m2/m1. Pairs with no main-sequence solution
(giants, extreme ΔV, secondary below 0.1 M☉) keep ΔG = ΔV and are flagged.
Extinction is neglected (median distance ~70 pc).
"""
import numpy as np, pandas as pd


class MistMS:
    def __init__(self, path):
        t = pd.read_csv(path)
        self.lm = t.log_mass.values
        self.MV, self.MG = t.MV.values, t.MG.values

    def lm_of_MV(self, mv):
        # MV decreases with mass; np.interp needs increasing x
        return np.interp(mv, self.MV[::-1], self.lm[::-1], left=np.nan, right=np.nan)

    def MG_of_lm(self, lm):
        return np.interp(lm, self.lm, self.MG, left=np.nan, right=np.nan)


def solve_pair(ms, MG_obs, dV, resolved):
    """Returns (dG, q, ok)."""
    lm1 = ms.lm
    mv2 = np.interp(lm1, ms.lm, ms.MV) + dV
    lm2 = ms.lm_of_MV(mv2)
    mg1 = ms.MG
    mg2 = ms.MG_of_lm(lm2)
    if resolved:
        f = mg1
    else:
        f = -2.5 * np.log10(10 ** (-0.4 * mg1) + np.where(np.isfinite(mg2), 10 ** (-0.4 * np.nan_to_num(mg2, nan=99)), 0.0))
    # f decreases with lm1; find the crossing f = MG_obs
    ok = np.isfinite(f)
    if not ok.any() or MG_obs < f[ok].min() or MG_obs > f[ok].max():
        return dV, np.nan, False
    x = np.interp(MG_obs, f[ok][::-1], lm1[ok][::-1])
    l2 = np.interp(x, lm1, lm2) if np.isfinite(np.interp(x, lm1, lm2)) else np.nan
    if not np.isfinite(l2):
        return dV, np.nan, False
    return float(ms.MG_of_lm(l2) - ms.MG_of_lm(x)), float(10 ** (l2 - x)), True


def add_mist_dg(d, mist_path):
    """Adds dG_mist, q_mist, dG_mist_ok. Non-ORB6 rows keep their measured ΔG."""
    ms = MistMS(mist_path)
    dg, q, ok = d.dG.values.astype(float).copy(), np.full(len(d), np.nan), np.zeros(len(d), bool)
    for i, r in enumerate(d.itertuples()):
        if r.kind != "orb6" or not (r.parallax > 0):
            continue
        MG_obs = r.G + 5 * np.log10(r.parallax / 100.0)
        resolved = bool(getattr(r, "dr3_resolved", False))
        dg[i], q[i], ok[i] = solve_pair(ms, MG_obs, float(r.dmag), resolved)
    d = d.copy()
    d["dG_mist"], d["q_mist"], d["dG_mist_ok"] = dg, q, ok
    return d
