"""Real DR3 sources in the other field of view of every host transit (test set v3), from the Heidelberg ARI TAP
mirror by uploading the mapped directions (scanlaw_v3.jl: ofov_ra, ofov_dec). Two circles per transit: R_AF (all
magnitudes; AF and XP windows plus the other-FoV drift) and R_RVS at G < G_RVS_LIM (RVS: a neighbour's dispersed
spectrum reaches the window from ~66 arcsec along scan).

    python3 fetch_ofov.py SCANLAW_V3.arrow OUTDIR [--stars ids.txt] [--workers 4]
Writes OUTDIR/ofov_NNNN.parquet (pid = row of the scan-law table, source columns) and OUTDIR/done.
"""
import sys, os, time, argparse
import numpy as np, pyarrow as pa, pyarrow.ipc as ipc, pyarrow.parquet as pq
import pyvo
from astropy.table import Table
from concurrent.futures import ThreadPoolExecutor

R_AF, R_RVS, G_RVS_LIM, BATCH = 20.0, 80.0, 18.0, 1500
ap = argparse.ArgumentParser()
ap.add_argument("scanlaw"); ap.add_argument("out"); ap.add_argument("--stars"); ap.add_argument("--workers", type=int, default=4)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
try:
    t = ipc.open_file(a.scanlaw).read_all()
except Exception:
    t = ipc.open_stream(a.scanlaw).read_all()
sid = np.asarray(t.column("star_id")); ra = np.asarray(t.column("ofov_ra")); dec = np.asarray(t.column("ofov_dec"))
rows = np.arange(len(sid))
if a.stars:
    keep = set(int(x) for x in open(a.stars).read().split())
    rows = rows[np.isin(sid, list(keep))]
svc = pyvo.dal.TAPService("https://gaia.ari.uni-heidelberg.de/tap")
Q = """SELECT p.pid, g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.parallax, g.phot_g_mean_mag, g.phot_rp_mean_mag, g.bp_rp
FROM gaiadr3.gaia_source AS g JOIN TAP_UPLOAD.pts AS p
ON 1 = CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', p.ra, p.dec, p.r)) WHERE g.phot_g_mean_mag < p.gmax"""

def fetch(k):
    f = os.path.join(a.out, f"ofov_{k:04d}.parquet")
    if os.path.exists(f):
        return 0
    r = rows[k * BATCH:(k + 1) * BATCH]
    up = Table({"pid": np.concatenate([r, r]).astype(np.int64), "ra": np.concatenate([ra[r], ra[r]]),
                "dec": np.concatenate([dec[r], dec[r]]),
                "r": np.concatenate([np.full(len(r), R_AF / 3600), np.full(len(r), R_RVS / 3600)]),
                "gmax": np.concatenate([np.full(len(r), 30.0), np.full(len(r), G_RVS_LIM)])})
    for attempt in range(6):
        try:
            res = svc.run_sync(Q, uploads={"pts": up}, maxrec=5_000_000).to_table()
            break
        except Exception as e:
            print(k, "retry", attempt, str(e)[:200], flush=True); time.sleep(30 * (attempt + 1))
    else:
        raise RuntimeError(f"batch {k} failed")
    df = res.to_pandas().drop_duplicates(["pid", "source_id"])
    pq.write_table(pa.Table.from_pandas(df, preserve_index=False), f + ".tmp"); os.replace(f + ".tmp", f)
    print(k, len(r), "transits", len(df), "rows", flush=True)
    return len(df)

nb = (len(rows) + BATCH - 1) // BATCH
with ThreadPoolExecutor(a.workers) as ex:
    n = sum(ex.map(fetch, range(nb)))
open(os.path.join(a.out, "done"), "w").write(f"{len(rows)} transits, {nb} batches\n")
print("done", len(rows), "transits")
