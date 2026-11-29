#!/usr/bin/env python3
"""Map every host to the DR4 scan law (transit times, scan angles, parallax factors, fields of view) of a source in the
Epochalypse null set (fir: /scratch/$USER/epochalypse/feather/0_companion; 5.72 M DR3 sources, its id list from
dump_ids.jl): the host itself where it is in the set, else its nearest neighbour on the sky among the set's sources
(positions from the G23H joint catalogue). Nearby sources share the scan law (same scans; at < 0.1 deg the transit
times differ by seconds and the parallax factors by < 0.002, while a transit near the field edge can be gained or
lost).

    python -I scanlaw_match.py <hosts_dr3.parquet> <epochalypse_ids.arrow> <G23H catalogue .arrow> <out.csv>
"""
import sys
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.ipc as ipc, pyarrow.feather as feather, pyarrow.compute as pc
from scipy.spatial import cKDTree

h = pd.read_parquet(sys.argv[1]); e = feather.read_table(sys.argv[2]).to_pandas()
cat = ipc.open_file(pa.memory_map(sys.argv[3], "r")).read_all().select(["gaia_source_id", "ra", "dec"])
cat = cat.filter(pc.is_in(cat["gaia_source_id"], value_set=pa.array(e.source_id.to_numpy()))).to_pandas()
cat = cat.drop_duplicates("gaia_source_id").merge(e, left_on="gaia_source_id", right_on="source_id")
def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]
tree = cKDTree(unit(cat.ra.values, cat.dec.values))
dist, idx = tree.query(unit(h.ra.values, h.dec.values))
own = h.source_id.isin(e.source_id).values
emap = dict(zip(e.source_id, zip(e.n_transits, e.file)))
rows = []
for k in range(len(h)):
    if own[k]:
        sid = int(h.source_id[k]); sep = 0.0
    else:
        sid = int(cat.gaia_source_id.values[idx[k]]); sep = np.degrees(2 * np.arcsin(dist[k] / 2)) * 3600
    n, f = emap[sid]
    rows.append(dict(star_id=int(h.star_id[k]), host_source_id=int(h.source_id[k]), scan_source_id=sid,
                     scan_sep_arcsec=sep, own=bool(own[k]), n_transits=int(n), file=int(f)))
out = pd.DataFrame(rows)
out.to_csv(sys.argv[4], index=False)
print(out.own.sum(), "own;", (~out.own).sum(), "neighbours, separation percentiles (arcsec) 50/90/max",
      np.percentile(out.scan_sep_arcsec[~out.own], [50, 90, 100]).round(1))
