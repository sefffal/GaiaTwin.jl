#!/usr/bin/env python3
"""N14: DR3 columns of the resolved neighbours in the DR3-pair sample.

Usage: python3 query_neighbours.py <GaiaTempest fwdmodel dir> <out dir>
Read-only sync TAP queries to the Gaia archive, 500 ids each, sequential (the archive returns 503 to larger parallel requests). Writes
<out>/neighbours_dr3.parquet.
"""
import os
import io, os, sys, time
import pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor

FW, OUT = sys.argv[1], sys.argv[2]
# Exact neighbour ids from the contrast-sensitivity sidecar, read as TEXT: the
# float64 `neighbor_source_id` in dr3pair_sample.parquet has lost its low bits
# (19-digit ids > 2^53), so querying it matches only ~1/3 of the neighbours.
SIDE = os.path.join(os.environ["GAIATWIN_PROJECT"], "gaia/hip-jun26/sidecars/contrast_sensitivity")
d = pd.read_parquet(os.path.join(FW, "data", "dr3pair_sample.parquet"))
hips = set(d.loc[d.kind == "pair", "hip"].astype(int))
nb = pd.concat([pd.read_csv(os.path.join(SIDE, f"gaia_neighbors_{b}.csv"), dtype={"neighbor_source_id": str, "target_gaia_id": str},
                            usecols=["target_hip", "target_gaia_id", "neighbor_source_id", "separation_arcsec"])
                for b in ("bright", "mid", "faint")]).drop_duplicates(["target_hip", "neighbor_source_id"])
nb = nb[(nb.neighbor_source_id != nb.target_gaia_id) & (nb.separation_arcsec < 4.0) & nb.target_hip.isin(hips)]
nb = nb[nb.groupby("target_hip").neighbor_source_id.transform("size") == 1]
nb[["target_hip", "neighbor_source_id", "separation_arcsec"]].to_csv(os.path.join(OUT, "pair_ids.csv"), index=False)
ids = sorted(nb.neighbor_source_id.unique())
cols = """source_id, phot_g_mean_mag, bp_rp, astrometric_matched_transits, astrometric_n_obs_al,
 astrometric_n_good_obs_al, visibility_periods_used, astrometric_params_solved, phot_g_n_obs,
 ipd_frac_odd_win, ipd_frac_multi_peak, duplicated_source, ruwe, phot_bp_n_obs, phot_rp_n_obs"""


def run(chunk):
    q = f"SELECT {cols} FROM gaiadr3.gaia_source WHERE source_id IN ({','.join(chunk)})"
    err = None
    for _ in range(5):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync",
                              data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=300)
            r.raise_for_status()
            return pd.read_csv(io.StringIO(r.text))
        except Exception as e:  # noqa: BLE001
            err = e
            time.sleep(10)
    print("FAIL", err, file=sys.stderr)
    return None


chunks = [ids[i:i + 500] for i in range(0, len(ids), 500)]
with ThreadPoolExecutor(1) as ex:
    out = list(ex.map(run, chunks))
n = pd.concat([o for o in out if o is not None])
print(len(ids), "ids;", len(n), "rows;", sum(o is None for o in out), "failed chunks")
n["source_id"] = n.source_id.astype("int64")
n.to_parquet(os.path.join(OUT, "neighbours_dr3.parquet"))
