"""Gaia DR3 source counts per HEALPix level-6 pixel (nested) and 0.5-mag G bin, for synthetic universes seeded with
Gaia's local density and luminosity function. One asynchronous aggregate over gaiadr3.gaia_source at Heidelberg.

    python3 fetch_counts.py OUT.parquet
"""
import sys, time
import pyvo

out = sys.argv[1]
svc = pyvo.dal.TAPService("https://gaia.ari.uni-heidelberg.de/tap")
q = """SELECT s.hp6, s.g05, COUNT(*) AS n FROM (SELECT FLOOR(source_id / 140737488355328) AS hp6,
FLOOR(phot_g_mean_mag * 2) / 2.0 AS g05 FROM gaiadr3.gaia_source WHERE phot_g_mean_mag IS NOT NULL) AS s
GROUP BY s.hp6, s.g05"""
job = svc.submit_job(q, maxrec=5_000_000)
job.run()
print("job", job.url, flush=True)
while job.phase not in ("COMPLETED", "ERROR", "ABORTED"):
    time.sleep(60)
    print(time.strftime("%H:%M:%S"), job.phase, flush=True)
if job.phase != "COMPLETED":
    raise SystemExit(f"job {job.phase}: {job.url}")
t = job.fetch_result().to_table()
t.to_pandas().to_parquet(out)
print("rows", len(t), "sources", int(t["n"].sum()))
