#!/usr/bin/env python3
"""N14 control: matched transits of field stars 15-30" from Hipparcos primaries.

They share the primary's scan law but are too far away for its halo, so their
matched_transits(field)/matched_transits(primary) is the faint-end detection and
matching efficiency as a function of the field star's own G. N14 divides the
secondary survival by this baseline at the secondary's G.

Usage: python3 query_control.py <n14 dir> [per_bin]
"""
import os
import io, os, sys, time
import numpy as np, pandas as pd, requests

OUT = sys.argv[1]
PER = int(sys.argv[2]) if len(sys.argv) > 2 else 500
SIDE = os.path.join(os.environ["GAIATWIN_PROJECT"], "gaia/hip-jun26/sidecars/contrast_sensitivity")
nb = pd.concat([pd.read_csv(os.path.join(SIDE, f"gaia_neighbors_{b}.csv"),
                            usecols=["target_hip", "target_gaia_id", "neighbor_source_id", "neighbor_gmag", "separation_arcsec"],
                            dtype={"neighbor_source_id": str, "target_gaia_id": str}) for b in ("bright", "mid", "faint")])
nb = nb[(nb.separation_arcsec > 15) & (nb.separation_arcsec < 30)].drop_duplicates("neighbor_source_id")
nb["gbin"] = pd.cut(nb.neighbor_gmag, [12, 14, 16, 17, 18, 19, 20, 20.5, 21])
rng = np.random.default_rng(14)
pick = nb.groupby("gbin", observed=True, group_keys=False).apply(lambda g: g.iloc[rng.permutation(len(g))[:PER]])
ids = list(pick.neighbor_source_id) + list(pick.target_gaia_id.unique())


def run(chunk):
    q = ("SELECT source_id, phot_g_mean_mag, astrometric_matched_transits, astrometric_params_solved "
         f"FROM gaiadr3.gaia_source WHERE source_id IN ({','.join(chunk)})")
    for _ in range(6):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync",
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=300)
            r.raise_for_status()
            return pd.read_csv(io.StringIO(r.text), dtype={"source_id": str})
        except Exception:  # noqa: BLE001
            time.sleep(10)
    return None


res = [run(ids[i:i + 500]) for i in range(0, len(ids), 500)]
q = pd.concat([r for r in res if r is not None])
print(len(ids), "ids;", len(q), "rows;", sum(r is None for r in res), "failed chunks")
mt = dict(zip(q.source_id, q.astrometric_matched_transits))
pick = pick.assign(mt_field=pick.neighbor_source_id.map(mt), mt_prim=pick.target_gaia_id.map(mt))
pick["s"] = pick.mt_field / pick.mt_prim
pick[["target_hip", "neighbor_source_id", "neighbor_gmag", "separation_arcsec", "mt_field", "mt_prim", "s"]].to_csv(
    os.path.join(OUT, "control_field.csv"), index=False)
print(pick.groupby("gbin", observed=True).s.agg(["size", "median", "mean"]).round(3).to_string())
