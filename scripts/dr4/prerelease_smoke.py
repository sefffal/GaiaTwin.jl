#!/usr/bin/env python3
"""G for the 12 DR4-prerelease epoch-astrometry stars (input to prerelease_smoke.jl).

Usage: python3 prerelease_smoke.py <prerelease epoch-astrometry feather> <out.csv>
"""
import sys
import numpy as np, pyarrow.feather as feather, pyvo
from astropy.table import Table

t = feather.read_table(sys.argv[1], columns=["source_id"]).to_pandas()
ids = np.array(sorted(set(int(i) for i in t.source_id)), dtype=np.int64)
svc = pyvo.dal.TAPService("https://gea.esac.esa.int/tap-server/tap")
job = svc.submit_job("SELECT g.source_id, g.phot_g_mean_mag, g.ruwe FROM gaiadr3.gaia_source AS g "
                     "JOIN TAP_UPLOAD.ids AS u ON g.source_id = u.sid", uploads={"ids": Table({"sid": ids})})
job.run(); job.wait(timeout=600)
q = job.fetch_result().to_table().to_pandas()
q.to_csv(sys.argv[2], index=False)
print(q.to_string())
