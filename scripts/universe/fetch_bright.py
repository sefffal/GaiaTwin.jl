"""Full-sky Gaia DR3 sources with G < 13 from the Heidelberg ARI TAP mirror (the ESA archive is offline).

Used by GaiaTwin's other-source physics for gating (a bright star anywhere on the same CCD at the same TDI time
gates every window it overlaps, from either field of view) and for bright halos. Fetched in 64 slices of the
source_id range (HEALPix level-12 index in the high bits) so each synchronous query stays small.

    python3 fetch_bright.py OUTDIR
"""
import sys, os, time
import pyvo
import pyarrow as pa, pyarrow.parquet as pq

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
svc = pyvo.dal.TAPService("https://gaia.ari.uni-heidelberg.de/tap")
NSL = 64
step = (12 * 4**12) * 2**35 // NSL + 1          # source_id = healpix12 * 2^35 + ...
cols = ("source_id, ra, dec, parallax, pmra, pmdec, ref_epoch, phot_g_mean_mag, bp_rp, "
        "phot_bp_mean_mag, phot_rp_mean_mag")
def fetch(k):
    f = os.path.join(out, f"bright_{k:02d}.parquet")
    if os.path.exists(f):
        return
    lo, hi = k * step, (k + 1) * step
    q = (f"SELECT {cols} FROM gaiadr3.gaia_source WHERE phot_g_mean_mag < 13 "
         f"AND source_id >= {lo} AND source_id < {hi}")
    for attempt in range(5):
        try:
            t = svc.run_sync(q, maxrec=2_000_000).to_table()
            break
        except Exception as e:
            print(k, "retry", attempt, e, flush=True); time.sleep(30)
    else:
        raise RuntimeError(f"slice {k} failed")
    pq.write_table(pa.Table.from_pandas(t.to_pandas(), preserve_index=False), f + ".tmp")
    os.replace(f + ".tmp", f)
    print(k, len(t), flush=True)

from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(4) as ex:
    list(ex.map(fetch, range(NSL)))
print("done")
