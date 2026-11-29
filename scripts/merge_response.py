#!/usr/bin/env python3
"""Merge rung2_ref response-table pieces (export_response.jl) into one rectilinear table.

Usage: python3 merge_response.py <out.arrow> <piece.arrow> [<piece.arrow> ...]
Later pieces do not override earlier ones: a duplicate (G, dG, rho_al, rho_ac) cell is an
error. The union of each axis must be fully populated. Rows are written in the
response-table order (G, dG, rho_al, rho_ac; rho_ac fastest) and the metadata "axes" is
rebuilt from the data.
"""
import json, sys
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.ipc as ipc

out, pieces = sys.argv[1], sys.argv[2:]
frames, meta = [], None
for p in pieces:
    t = ipc.open_file(pa.memory_map(p, "r")).read_all()
    meta = meta or dict(t.schema.metadata or {})
    frames.append(t.to_pandas())
d = pd.concat(frames, ignore_index=True)
key = ["G", "dG", "rho_al", "rho_ac"]
dup = d.duplicated(key).sum()
if dup:
    sys.exit(f"{dup} duplicate cells")
ax = {k: sorted(d[k].unique().tolist()) for k in key}
n = np.prod([len(v) for v in ax.values()])
if n != len(d):
    sys.exit(f"not rectilinear: {len(d)} rows, axes give {n} ({ {k: len(v) for k, v in ax.items()} })")
d = d.sort_values(key).reset_index(drop=True)
meta[b"axes"] = json.dumps(ax).encode()
meta[b"order"] = b"G, dG, rho_al, rho_ac (rho_ac fastest)"
meta[b"G_convention"] = b"G is the PRIMARY's magnitude (PairScene / ccd_observations); the secondary is dG fainter"
meta[b"pieces"] = json.dumps(pieces).encode()
base = pa.Table.from_pandas(d, preserve_index=False).schema
# non-nullable fields: the Julia reader then sees plain Float32/Float64 columns, as in the unmerged tables
schema = pa.schema([f.with_nullable(False) for f in base]).with_metadata(meta)
tbl = pa.Table.from_pandas(d, schema=schema, preserve_index=False)
with pa.OSFile(out, "wb") as f, ipc.new_file(f, tbl.schema, options=ipc.IpcWriteOptions(compression="zstd")) as w:
    w.write_table(tbl)
print("wrote", out, len(d), "rows;", {k: len(v) for k, v in ax.items()})
