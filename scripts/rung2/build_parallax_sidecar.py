#!/usr/bin/env python3
"""Parallax of every regression-sample source, from the G23H joint catalogue, so the DR3 targets can
give each component its MIST temperature and gravity (PairScene(...; parallax)).
Usage: build_parallax_sidecar.py <regression data dir> <catalogue.arrow>  ->  <dir>/component_parallax.csv"""
import sys, numpy as np, pyarrow as pa, pyarrow.ipc as ipc
D, CAT = sys.argv[1], sys.argv[2]
ids = set()
for f in ("ipd_sample", "ueva_sample", "orb6_resolved_sample"):
    ids |= set(ipc.open_file(f"{D}/{f}.arrow").read_all().column("gaia_source_id").to_pylist())
want = np.array(sorted(ids), dtype=np.int64)
src = pa.memory_map(CAT)
try:
    rd = ipc.open_file(src); batches = (rd.get_batch(i) for i in range(rd.num_record_batches))
except Exception:
    rd = ipc.open_stream(pa.memory_map(CAT)); batches = iter(rd)
out = {}
for b in batches:
    sid = b.column(b.schema.get_field_index("gaia_source_id")).to_numpy(zero_copy_only=False)
    m = np.isin(sid, want)
    if m.any():
        plx = b.column(b.schema.get_field_index("parallax")).to_numpy(zero_copy_only=False)
        for s, p in zip(sid[m], plx[m]):
            out[int(s)] = float(p)
with open(f"{D}/component_parallax.csv", "w") as f:
    f.write("gaia_source_id,parallax\n")
    for s in sorted(out):
        if np.isfinite(out[s]):
            f.write(f"{s},{out[s]:.6f}\n")
print(len(out), "of", len(want), "sources matched")
