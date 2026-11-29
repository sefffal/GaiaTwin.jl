"""Gaia DR3 counts per HEALPix-6 pixel and 0.5-mag G bin in 64 synchronous slices of the source_id range (a slice is a
sky region, so its aggregate is complete; pixels cut by a slice edge are summed by GaiaCounts); the fallback when the asynchronous aggregate (fetch_counts.py) waits in the
queue. Writes OUTDIR/counts_NN.parquet.
    python3 fetch_counts_sliced.py OUTDIR [workers]"""
import sys, os, time
import pyvo, pyarrow as pa, pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
out = sys.argv[1]; nw = int(sys.argv[2]) if len(sys.argv) > 2 else 2
os.makedirs(out, exist_ok=True)
svc = pyvo.dal.TAPService("https://gaia.ari.uni-heidelberg.de/tap")
NSL = 64
step = (12 * 4**12) * 2**35 // NSL + 1
def fetch(k, lo=None, hi=None, tag=None):
    """Slice k ([lo, hi) of source_id); a slice that times out (the dense Galactic plane) is split in 8."""
    lo = k * step if lo is None else lo; hi = (k + 1) * step if hi is None else hi; tag = f"{k:02d}" if tag is None else tag
    f = os.path.join(out, f"counts_{tag}.parquet")
    if os.path.exists(f) or os.path.exists(f + ".split"):
        if os.path.exists(f + ".split"):
            split(k, lo, hi, tag)
        return
    # ADQL groups by columns, not expressions: aggregate a subquery's aliases
    q = f"""SELECT s.hp6, s.g05, COUNT(*) AS n FROM (SELECT FLOOR(source_id / 140737488355328) AS hp6,
FLOOR(phot_g_mean_mag * 2) / 2.0 AS g05 FROM gaiadr3.gaia_source WHERE phot_g_mean_mag IS NOT NULL
AND source_id >= {lo} AND source_id < {hi}) AS s GROUP BY s.hp6, s.g05"""
    for attempt in range(3):
        try:
            t = svc.run_sync(q, maxrec=2_000_000).to_table(); break
        except Exception as e:
            print(tag, "retry", attempt, str(e)[:200], flush=True)
            if "Time out" in str(e):
                open(f + ".split", "w").close(); split(k, lo, hi, tag); return
            time.sleep(60)
    else:
        raise RuntimeError(f"slice {tag}")
    pq.write_table(pa.Table.from_pandas(t.to_pandas(), preserve_index=False), f + ".tmp"); os.replace(f + ".tmp", f)
    print(tag, len(t), int(t["n"].sum()), flush=True)
def split(k, lo, hi, tag):
    sub = (hi - lo) // 8 + 1
    for j in range(8):
        fetch(k, lo + j * sub, min(hi, lo + (j + 1) * sub), f"{tag}_{j}")
with ThreadPoolExecutor(nw) as ex:
    list(ex.map(fetch, range(NSL)))
print("done")
