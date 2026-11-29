"""Convert a Gaia `commanded_scan_law` table (CSV or parquet, archive column names) to the .npy GaiaTwin reads.

Output: float64 array (N, 7), time-sorted, duplicates removed, columns
    jd_time (TCB at Gaia, days since JD 2455197.5), ra_fov1, dec_fov1, ra_fov2, dec_fov2, scan_angle_fov1, scan_angle_fov2
(degrees). The DR3 table (34 months, 2014-07-25 .. 2017-05-28) is the one the `scanninglaw` package downloads
(`~/scanninglaw/cog/CommandedScanLaw_001.csv`); the DR4 table (66 months) is released with DR4.

    python3 convert_scanlaw.py IN.csv OUT.npy
"""
import sys
import numpy as np, pandas as pd

src, out = sys.argv[1], sys.argv[2]
cols = ["jd_time", "ra_fov1", "dec_fov1", "ra_fov2", "dec_fov2", "scan_angle_fov1", "scan_angle_fov2"]
d = pd.read_parquet(src, columns=cols) if src.endswith(".parquet") else pd.read_csv(src, usecols=cols)
d = d[cols].sort_values("jd_time").drop_duplicates("jd_time")
a = np.ascontiguousarray(d.to_numpy(dtype=np.float64))
dt = np.diff(a[:, 0]) * 86400
print(f"{len(a)} rows, jd_time {a[0,0]:.4f} .. {a[-1,0]:.4f}; step median {np.median(dt):.3f} s, max {dt.max():.1f} s")
np.save(out, a)
